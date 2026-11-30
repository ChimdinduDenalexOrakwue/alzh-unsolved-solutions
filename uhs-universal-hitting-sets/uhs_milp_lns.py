#!/usr/bin/env python3
"""
Exact Bridge-Contracted MILP Large Neighborhood Search (MILP-LNS) Polisher for UHS.

Given a valid UHS U on B(sigma, k) (even for |V| = 1024 or 4096!):
  1. Select an active free window F subseteq V of size ~40-120 (e.g., localized ball
     around high-UHS density clusters, longest-walk bottlenecks, or necklace neighborhoods).
  2. Contract the entire fixed residual DAG R_fix = {v not in F : v not in U} EXACTLY
     into:
       - L_v = max walk length in R_fix entering v
       - O_v = max walk length in R_fix leaving v (U_v = w - 2 - O_v)
       - bridge[u][v] = max intermediate R_fix vertices on any path u -> ... -> v
     (Theorem 3: 100% exact equivalence to global UHS feasibility on B(sigma, k)!)
  3. Solve the compact |F|-variable MILP with HiGHS (plus direct 2-vertex forbidden pair
     & short cycle inequalities in the contracted graph!).
  4. If optimum < |U cap F|, accept the exact strict improvement and verify globally!
"""
from __future__ import annotations

import argparse
import json
import os
import random
import time
from collections import deque
from typing import Dict, List, Sequence, Set, Tuple

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from uhs_exact import DeBruijnGraph, kmer_to_idx


def compute_exact_bridge_contraction(
    g: DeBruijnGraph,
    uhs_mask: Sequence[int],
    free_list: Sequence[int],
    w: int,
) -> Tuple[List[int], List[int], List[int], Dict[Tuple[int, int], int], Set[int]]:
    """
    Exact contraction of R_fix = {v not in F : uhs_mask[v] == 0}.
    Returns:
      active_F  : subset of free_list not forced to 1
      L_arr     : L_v for v in active_F
      U_arr     : U_v = w - 2 - O_v for v in active_F
      bridges   : dict (i, j) -> d = b + 1 >= 1 for active indices i != j
      forced_1  : subset of free_list forced to x_v = 1
    """
    n = g.n
    in_F = [False] * n
    for v in free_list:
        in_F[v] = True

    in_Rfix = [False] * n
    indeg = [0] * n
    for u in range(n):
        if not in_F[u] and not uhs_mask[u]:
            in_Rfix[u] = True

    # Topological order of R_fix (guaranteed DAG since uhs_mask is valid!)
    for u in range(n):
        if in_Rfix[u]:
            for v in g.out_adj[u]:
                if in_Rfix[v]:
                    indeg[v] += 1
    q = deque(u for u in range(n) if in_Rfix[u] and indeg[u] == 0)
    topo: List[int] = []
    fwd = [0] * n
    bwd = [0] * n
    for u in range(n):
        if in_Rfix[u]:
            fwd[u] = 1
            bwd[u] = 1
    while q:
        u = q.popleft()
        topo.append(u)
        du1 = fwd[u] + 1
        for v in g.out_adj[u]:
            if in_Rfix[v]:
                if du1 > fwd[v]:
                    fwd[v] = du1
                indeg[v] -= 1
                if indeg[v] == 0:
                    q.append(v)

    for u in reversed(topo):
        best = 1
        for v in g.out_adj[u]:
            if in_Rfix[v] and bwd[v] + 1 > best:
                best = bwd[v] + 1
        bwd[u] = best

    # L_v and O_v for each v in free_list
    L_map: Dict[int, int] = {}
    O_map: Dict[int, int] = {}
    forced_1: Set[int] = set()
    for v in free_list:
        if v in g.self_loops:
            forced_1.add(v)
            continue
        lv = 0
        for p in g.in_adj[v]:
            if in_Rfix[p] and fwd[p] > lv:
                lv = fwd[p]
        ov = 0
        for nxt in g.out_adj[v]:
            if in_Rfix[nxt] and bwd[nxt] > ov:
                ov = bwd[nxt]
        L_map[v] = lv
        O_map[v] = ov
        if lv + 1 + ov >= w:
            forced_1.add(v)

    # Exact max-length bridges from each u in free_list \ forced_1 through R_fix to v in free_list \ forced_1
    cand_F = [v for v in free_list if v not in forced_1]
    idx_in_cand = {v: i for i, v in enumerate(cand_F)}
    raw_bridges: Dict[Tuple[int, int], int] = {}

    # Precompute R_fix out-neighbors inside R_fix and inside cand_F for fast DAG DP
    rfix_to_rfix = {u: [v for v in g.out_adj[u] if in_Rfix[v]] for u in topo}
    rfix_to_F = {u: [v for v in g.out_adj[u] if v in idx_in_cand] for u in topo}

    # For each u in cand_F, run longest-path DP on R_fix starting from out_adj[u] cap R_fix
    NEG = -10**9
    for u in cand_F:
        # Direct edges u -> v in cand_F (b = 0 -> d = 1)
        for v in g.out_adj[u]:
            if v in idx_in_cand:
                if v == u:
                    forced_1.add(u)
                else:
                    raw_bridges[(u, v)] = max(raw_bridges.get((u, v), 0), 1)
        # Paths through R_fix
        starts = [r for r in g.out_adj[u] if in_Rfix[r]]
        if not starts:
            continue
        dist: Dict[int, int] = {}
        # BFS/reachability inside R_fix, then DP in topo order restricted to reachable
        reach_set: Set[int] = set(starts)
        bq = deque(starts)
        while bq:
            cur = bq.popleft()
            for nxt in rfix_to_rfix[cur]:
                if nxt not in reach_set:
                    reach_set.add(nxt)
                    bq.append(nxt)
        for r in starts:
            dist[r] = 1
        for r in topo:
            if r not in reach_set:
                continue
            dr = dist.get(r, NEG)
            if dr < 0:
                continue
            dr1 = dr + 1
            for nxt in rfix_to_rfix[r]:
                if dr1 > dist.get(nxt, NEG):
                    dist[nxt] = dr1
            for v in rfix_to_F[r]:
                d_val = dr + 1  # b = dr intermediate vertices, so d = b + 1
                if v == u:
                    forced_1.add(u)
                else:
                    if d_val > raw_bridges.get((u, v), 0):
                        raw_bridges[(u, v)] = d_val

    active_F = [v for v in free_list if v not in forced_1]
    pos = {v: i for i, v in enumerate(active_F)}
    L_arr = [L_map[v] for v in active_F]
    U_arr = [w - 2 - O_map[v] for v in active_F]
    bridges: Dict[Tuple[int, int], int] = {}
    for (u, v), d in raw_bridges.items():
        if u in pos and v in pos and u != v:
            bridges[(pos[u], pos[v])] = d

    return active_F, L_arr, U_arr, bridges, forced_1


def solve_lns_subproblem(
    g: DeBruijnGraph,
    uhs_mask: List[int],
    free_list: Sequence[int],
    w: int,
    time_limit: float = 4.0,
) -> Tuple[bool, List[int], int]:
    """
    Solve exact MILP on free_list keeping all other vertices fixed to uhs_mask.
    Returns (improved, new_mask, delta).
    """
    old_in_F = sum(uhs_mask[v] for v in free_list)
    active_F, L_arr, U_arr, bridges, forced_1 = compute_exact_bridge_contraction(g, uhs_mask, free_list, w)
    m = len(active_F)
    fixed_forced = len(forced_1)
    if fixed_forced >= old_in_F or m == 0:
        return False, uhs_mask, 0

    # Variables: x_0..x_{m-1} in {0,1}, p_0..p_{m-1} in [L_i, U_i]
    nvars = 2 * m
    c_obj = np.zeros(nvars, dtype=np.float64)
    c_obj[:m] = 1.0
    integrality = np.zeros(nvars, dtype=int)
    integrality[:m] = 1
    lb = np.zeros(nvars, dtype=np.float64)
    ub = np.ones(nvars, dtype=np.float64)
    for i in range(m):
        lb[m + i] = float(L_arr[i])
        ub[m + i] = float(U_arr[i])

    rows, cols, data, b_l, b_u = [], [], [], [], []
    r = 0

    def add_row(cs: Sequence[int], vs: Sequence[float], lo: float, hi: float) -> None:
        nonlocal r
        for ci, vi in zip(cs, vs):
            rows.append(r)
            cols.append(ci)
            data.append(vi)
        b_l.append(lo)
        b_u.append(hi)
        r += 1

    # Objective cutoff: only care if strictly better (sum x <= old_in_F - fixed_forced - 1)!
    # Wait: actually allow <= old_in_F - fixed_forced - 1? Setting an upper bound makes UNSAT super fast
    # when no strict improvement exists!
    target_max = old_in_F - fixed_forced - 1
    if target_max < 0:
        return False, uhs_mask, 0
    add_row(list(range(m)), [1.0] * m, -np.inf, float(target_max))

    # Bridge constraints + direct 2-vertex clique/pair cuts!
    pair_cuts: Set[Tuple[int, int]] = set()
    adj_m: List[List[int]] = [[] for _ in range(m)]
    for (i, j), d in bridges.items():
        adj_m[i].append(j)
        # Check if (i, j) alone creates walk >= w: L_i + d > U_j
        if L_arr[i] + d > U_arr[j]:
            a, b = (i, j) if i < j else (j, i)
            if (a, b) not in pair_cuts:
                pair_cuts.add((a, b))
                add_row([a, b], [1.0, 1.0], 1.0, np.inf)
            continue
        # Check mutual 2-cycle (i -> j and j -> i)
        if (j, i) in bridges:
            a, b = (i, j) if i < j else (j, i)
            if (a, b) not in pair_cuts:
                pair_cuts.add((a, b))
                add_row([a, b], [1.0, 1.0], 1.0, np.inf)
        # Exact potential inequality: p_j - p_i + M*(x_i + x_j) >= d, M = U_i - L_j + d
        M = float(U_arr[i] - L_arr[j] + d)
        if M > 0:
            add_row([m + j, m + i, i, j], [1.0, -1.0, M, M], float(d), np.inf)

    # Add all elementary 3-cycles and 4-cycles in contracted graph for tight LP!
    seen_cyc: Set[frozenset] = set()
    for s in range(m):
        for v1 in adj_m[s]:
            if v1 <= s:
                continue
            for v2 in adj_m[v1]:
                if v2 <= s or v2 == v1:
                    continue
                if s in adj_m[v2]:
                    key = frozenset([s, v1, v2])
                    if key not in seen_cyc:
                        seen_cyc.add(key)
                        add_row([s, v1, v2], [1.0, 1.0, 1.0], 1.0, np.inf)
                else:
                    for v3 in adj_m[v2]:
                        if v3 > s and v3 != v1 and v3 != v2 and s in adj_m[v3]:
                            key = frozenset([s, v1, v2, v3])
                            if key not in seen_cyc:
                                seen_cyc.add(key)
                                add_row([s, v1, v2, v3], [1.0, 1.0, 1.0, 1.0], 1.0, np.inf)

    # Add necklace cuts fully contained inside active_F
    pos_map = {v: i for i, v in enumerate(active_F)}
    for cyc in g.necklaces:
        # Check if no vertex of cyc is fixed to 1 outside active_F
        already_hit = any((u in forced_1) or (u not in pos_map and uhs_mask[u]) for u in cyc)
        if not already_hit and all(u in pos_map for u in cyc):
            idxs = [pos_map[u] for u in cyc]
            key = frozenset(idxs)
            if key not in seen_cyc and len(idxs) >= 2:
                seen_cyc.add(key)
                add_row(idxs, [1.0] * len(idxs), 1.0, np.inf)

    A = sparse.csc_matrix((data, (rows, cols)), shape=(r, nvars))
    res = milp(
        c=c_obj,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A, np.array(b_l), np.array(b_u)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0, "disp": False},
    )
    if res.x is None:
        return False, uhs_mask, 0

    new_mask = list(uhs_mask)
    for v in forced_1:
        new_mask[v] = 1
    for i, v in enumerate(active_F):
        new_mask[v] = int(round(res.x[i]))

    new_total = sum(new_mask)
    old_total = sum(uhs_mask)
    if new_total < old_total:
        ok, mw, _, _ = g.check_uhs(new_mask, w)
        if ok:
            return True, new_mask, old_total - new_total
        else:
            raise RuntimeError(f"MILP-LNS produced invalid mask! max_walk={mw}")
    return False, uhs_mask, 0


def polish_with_milp_lns(
    in_path: str,
    out_path: str,
    time_limit: float = 60.0,
    window_sizes: Sequence[int] = (45, 60, 75, 90),
    sub_time: float = 3.0,
    seed: int = 42,
) -> dict:
    data = json.load(open(in_path, "r", encoding="utf-8"))
    sigma, k, w = int(data["sigma"]), int(data["k"]), int(data["w"])
    g = DeBruijnGraph(sigma, k)
    mask = [0] * g.n
    for km in data["kmers"]:
        mask[kmer_to_idx(km.upper(), sigma, g.alph)] = 1
    ok, mw, _, _ = g.check_uhs(mask, w)
    assert ok, f"Input witness {in_path} is not valid!"
    start_sz = sum(mask)
    print(f"=== MILP-LNS Polish ({sigma},{k},{w}) |V|={g.n} start |U|={start_sz} (mw={mw}/{w-1}) time={time_limit:.1f}s ===")

    rng = random.Random(seed)
    t0 = time.time()
    iters = 0
    solved_windows = 0
    improvements = 0

    # Precompute necklace membership and necklace adjacency graph
    neck_of = [0] * g.n
    for nid, cyc in enumerate(g.necklaces):
        for u in cyc:
            neck_of[u] = nid
    neck_adj: List[Set[int]] = [set() for _ in range(len(g.necklaces))]
    for u in range(g.n):
        nu = neck_of[u]
        for v in g.out_adj[u]:
            nv = neck_of[v]
            if nv != nu:
                neck_adj[nu].add(nv)
                neck_adj[nv].add(nu)
    neck_adj_list = [sorted(s) for s in neck_adj]

    while time.time() - t0 < time_limit:
        iters += 1
        wsz = window_sizes[iters % len(window_sizes)]
        # Build F as a connected UNION OF WHOLE NECKLACES so necklaces can freely rotate!
        # Seed from a necklace with >= 2 UHS vertices (70%) or any non-loop necklace (30%)
        neck_cnt = [sum(mask[u] for u in cyc) for cyc in g.necklaces]
        heavy = [nid for nid, cyc in enumerate(g.necklaces) if len(cyc) >= 2 and neck_cnt[nid] >= 2]
        nonloop = [nid for nid, cyc in enumerate(g.necklaces) if len(cyc) >= 2]
        seed_nid = rng.choice(heavy) if (heavy and rng.random() < 0.75) else rng.choice(nonloop)

        chosen_necks = {seed_nid}
        F_set: Set[int] = set(g.necklaces[seed_nid])
        q = deque([seed_nid])
        while q and len(F_set) < wsz:
            nid = q.popleft()
            nbrs = list(neck_adj_list[nid])
            rng.shuffle(nbrs)
            # Prefer adjacent necklaces that carry extra UHS vertices (>= 2 hits)
            nbrs.sort(key=lambda nb: (-neck_cnt[nb], rng.random()))
            for nb in nbrs:
                if nb not in chosen_necks and len(g.necklaces[nb]) >= 2:
                    if len(F_set) + len(g.necklaces[nb]) <= wsz + g.k:
                        chosen_necks.add(nb)
                        F_set.update(g.necklaces[nb])
                        q.append(nb)
                        if len(F_set) >= wsz:
                            break

        rem_t = min(sub_time, max(0.3, time_limit - (time.time() - t0)))
        solved_windows += 1
        improved, new_mask, delta = solve_lns_subproblem(g, mask, sorted(F_set), w, time_limit=rem_t)
        if improved:
            mask = new_mask
            improvements += 1
            cur_sz = sum(mask)
            wit = g.to_witness_json(mask, w)
            tmp = out_path + ".tmp"
            with open(tmp, "w", encoding="utf-8") as f:
                json.dump(wit, f, indent=2)
            os.replace(tmp, out_path)
            print(f"  [{time.time()-t0:6.2f}s] MILP-LNS IMPROVED ({sigma},{k},{w}): |U| = {cur_sz} (-{delta}, |F|={len(F_set)}, necks={len(chosen_necks)})", flush=True)

    final_sz = sum(mask)
    if final_sz == start_sz and out_path != in_path:
        wit = g.to_witness_json(mask, w)
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(wit, f, indent=2)
    print(f"FINAL MILP-LNS ({sigma},{k},{w}): {start_sz} -> {final_sz} ({solved_windows} whole-necklace windows, {improvements} improvements)")
    return {"start": start_sz, "final": final_sz, "iters": iters, "improvements": improvements}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--in", dest="in_path", required=True)
    p.add_argument("--out", dest="out_path", required=True)
    p.add_argument("--time", type=float, default=45.0)
    p.add_argument("--sub-time", type=float, default=3.0)
    p.add_argument("--windows", type=str, default="40,55,70,85")
    p.add_argument("--seed", type=int, default=42)
    args = p.parse_args()
    ws = [int(x) for x in args.windows.split(",")]
    polish_with_milp_lns(args.in_path, args.out_path, time_limit=args.time, window_sizes=ws, sub_time=args.sub_time, seed=args.seed)


if __name__ == "__main__":
    main()
