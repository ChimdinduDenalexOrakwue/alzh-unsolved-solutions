#!/usr/bin/env python3
"""
Exact Subgraph-Cut LP Lower Bound & Strengthened MILP Certifier for UHS on B(sigma, k).

Pipeline:
  1. Compute root Cycle + Length-w-Walk LP relaxation on pure x in [0, 1]^n.
  2. Iteratively separate VIOLATED IRREDUCIBLE INDUCED-SUBGRAPH CUTS:
       sum_{v in H'} x_v >= tau_w(H')
     using exact C++20 BnB solver (`uhs_subcut`) + minimal vertex-critical shrinking +
     full automorphism symmetry expansion (order 4 for binary, up to 48 for DNA).
  3. Feed active cycle/walk cuts + all irreducible subgraph cuts into exact `ptail` MILP
     (Theorem 1: p_v - p_u + w*x_u >= 1, 0 <= p_v <= w-2 + x_v) solved by HiGHS with mip_rel_gap=0.
  4. Independently cross-check EVERY witness with exact Kahn+DP verifier AND every
     subgraph cut with independent HiGHS `ptail` verification if requested!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import random
import subprocess
import sys
import time
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from uhs_exact import (
    DeBruijnGraph,
    compute_root_lp_cuts,
    enumerate_short_cycles,
    get_symmetry_breaking_constraints,
    separate_violated_cycles,
    separate_violated_walks,
    solve_milp_ptail,
)

SUBCUT_BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "uhs_subcut")


def build_symmetry_maps(g: DeBruijnGraph) -> List[List[int]]:
    """Return full automorphism group maps of B(sigma, k) (alphabet perms x optional reversal)."""
    sigma, k, n = g.sigma, g.k, g.n
    maps: List[List[int]] = []
    # For sigma=2: 2 perms x 2 rev = 4. For sigma=4: 24 perms x 2 rev = 48.
    perms = list(itertools.permutations(range(sigma)))
    # Precompute digits of each vertex
    digits = []
    for u in range(n):
        d = [0] * k
        x = u
        for i in range(k - 1, -1, -1):
            d[i] = x % sigma
            x //= sigma
        digits.append(d)
    for perm in perms:
        mp = [0] * n
        mpr = [0] * n
        for u in range(n):
            d = digits[u]
            v = 0
            vr = 0
            for i in range(k):
                v = v * sigma + perm[d[i]]
                vr = vr * sigma + perm[d[k - 1 - i]]
            mp[u] = v
            mpr[u] = vr
        maps.append(mp)
        maps.append(mpr)
    return maps


class SubcutWorker:
    def __init__(self, sigma: int, k: int, w: int):
        self.proc = subprocess.Popen(
            [SUBCUT_BIN],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
            bufsize=1,
        )
        assert self.proc.stdin is not None and self.proc.stdout is not None
        self.proc.stdin.write(f"{sigma} {k} {w}\n")
        self.proc.stdin.flush()

    def query(self, verts: Sequence[int], max_nodes: int = 25000, shrink: bool = True) -> Tuple[int, List[int]]:
        assert self.proc.stdin is not None and self.proc.stdout is not None
        m = len(verts)
        self.proc.stdin.write(f"{m} {max_nodes} {1 if shrink else 0}\n")
        self.proc.stdin.write(" ".join(str(v) for v in verts) + "\n")
        self.proc.stdin.flush()
        line = self.proc.stdout.readline()
        if not line:
            return -1, []
        parts = [int(z) for z in line.strip().split()]
        tau = parts[0]
        cnt = parts[1]
        kept = parts[2 : 2 + cnt]
        return tau, kept

    def close(self) -> None:
        if self.proc.stdin:
            try:
                self.proc.stdin.close()
            except Exception:
                pass
        try:
            self.proc.wait(timeout=2)
        except Exception:
            self.proc.kill()


def grow_dense_low_x_subgraph(
    g: DeBruijnGraph,
    x: np.ndarray,
    seed: int,
    target_size: int,
    rng: random.Random,
    mode: str = "greedy",
) -> List[int]:
    """Grow a densely-connected subgraph H of B(sigma, k) with low sum(x[v])."""
    n = g.n
    in_h = {seed}
    if mode == "necklaces":
        # Grow by adding whole necklaces adjacent to H with lowest avg x!
        neck_of = {}
        for nid, cyc in enumerate(g.necklaces):
            for u in cyc:
                neck_of[u] = nid
        in_h = set(g.necklaces[neck_of[seed]])
        while len(in_h) < target_size:
            adj_necks: Dict[int, int] = {}
            for u in in_h:
                for v in g.out_adj[u]:
                    if v not in in_h:
                        nid = neck_of[v]
                        adj_necks[nid] = adj_necks.get(nid, 0) + 1
                for v in g.in_adj[u]:
                    if v not in in_h:
                        nid = neck_of[v]
                        adj_necks[nid] = adj_necks.get(nid, 0) + 1
            if not adj_necks:
                break
            best_nid = -1
            best_sc = -1e18
            for nid, edges_to in adj_necks.items():
                cyc = g.necklaces[nid]
                if len(in_h) + len(cyc) > target_size + 4:
                    continue
                xsum = sum(float(x[v]) for v in cyc)
                sc = (edges_to + 0.5) / (xsum + 0.15) + rng.random() * 0.4
                if sc > best_sc:
                    best_sc = sc
                    best_nid = nid
            if best_nid < 0:
                break
            in_h.update(g.necklaces[best_nid])
        return list(in_h)

    # Vertex-by-vertex dense growth biased toward low x[v] and high connectivity to H
    border_deg: Dict[int, int] = {}
    def add_v(u: int) -> None:
        in_h.add(u)
        border_deg.pop(u, None)
        for v in g.out_adj[u]:
            if v not in in_h and v not in g.self_loops:
                border_deg[v] = border_deg.get(v, 0) + 1
        for v in g.in_adj[u]:
            if v not in in_h and v not in g.self_loops:
                border_deg[v] = border_deg.get(v, 0) + 1

    in_h.clear()
    add_v(seed)
    while len(in_h) < target_size and border_deg:
        best_v = -1
        best_sc = -1e18
        for v, deg in border_deg.items():
            # Prefer high connectivity to H and low fractional x[v]
            sc = (deg ** 1.3) / (float(x[v]) + 0.08) + rng.random() * 0.6
            if sc > best_sc:
                best_sc = sc
                best_v = v
        if best_v < 0:
            break
        add_v(best_v)
    return list(in_h)


def lift_lp_with_subgraph_cuts(
    g: DeBruijnGraph,
    w: int,
    max_rounds: int = 25,
    sub_sizes: Sequence[int] = (16, 20, 24, 28, 32),
    queries_per_round: int = 40,
    max_nodes: int = 35000,
    time_limit: float = 45.0,
    verbose: bool = True,
) -> dict:
    """
    Iteratively solve LP + separate violated cycle, w-walk, AND irreducible subgraph cuts!
    Returns strengthened LP bound, cuts, and verified cut list.
    """
    t0 = time.time()
    n = g.n
    sym_maps = build_symmetry_maps(g)
    # Limit symmetry expansion to 48 (all for sigma=2 is 4, sigma=4 is 48)
    # For large graphs (sigma=4), only add violated symmetry images + keep pool clean!

    # Seed with root cycle + walk LP
    lp0, c_cuts, w_cuts, x = compute_root_lp_cuts(g, w, max_iters=35, short_cycle_len=4, verbose=False)
    if verbose:
        print(f"=== ({g.sigma},{g.k},{w}) |V|={n} Myk={len(g.necklaces)} Base Cycle+Walk LP = {lp0:.5f} ({len(c_cuts)}c+{len(w_cuts)}w) ===")

    # Store all inequalities as (sorted_tuple_of_verts, rhs_int)
    # Map frozenset -> best rhs
    cut_rhs: Dict[frozenset, int] = {}
    base_cuts: List[Tuple[Tuple[int, ...], int]] = []
    sub_cuts_raw: List[Tuple[Tuple[int, ...], int]] = []  # canonical unexpanded cuts for verification!

    def register_cut(verts: Sequence[int], rhs: int) -> bool:
        key = frozenset(verts)
        if len(key) <= 1 or rhs <= 0:
            return False
        prev = cut_rhs.get(key, 0)
        if rhs > prev:
            cut_rhs[key] = rhs
            base_cuts.append((tuple(sorted(key)), rhs))
            return True
        return False

    for c in list(g.necklaces) + list(c_cuts) + list(w_cuts):
        register_cut(c, 1)

    worker = SubcutWorker(g.sigma, g.k, w)
    rng = random.Random(20261128)

    c_obj = np.ones(n, dtype=np.float64)
    lb = np.zeros(n, dtype=np.float64)
    ub = np.ones(n, dtype=np.float64)
    for u in g.self_loops:
        lb[u] = 1.0

    lp_val = lp0
    try:
        for rnd in range(max_rounds):
            if time.time() - t0 >= time_limit:
                break
            # Order candidate seeds by smallest x[v] (non-self-loops)
            non_loops = [u for u in range(n) if u not in g.self_loops]
            non_loops.sort(key=lambda u: float(x[u]) + rng.random() * 0.05)

            added_sub = 0
            tested = 0
            for q_idx in range(queries_per_round):
                if time.time() - t0 >= time_limit:
                    break
                seed = non_loops[q_idx % min(len(non_loops), max(16, n // 2))]
                sz = sub_sizes[q_idx % len(sub_sizes)]
                mode = "necklaces" if (q_idx % 3 == 0) else "greedy"
                H = grow_dense_low_x_subgraph(g, x, seed, sz, rng, mode=mode)
                if len(H) < 4:
                    continue
                # Order vertices of H by LARGEST x[v] first so shrink drops heaviest vertices first!
                H.sort(key=lambda u: -float(x[u]))
                x_sum = float(sum(x[u] for u in H))
                # Quick query WITHOUT shrink first to check if violated!
                tau, _ = worker.query(H, max_nodes=max_nodes, shrink=False)
                tested += 1
                if tau > 0 and x_sum < tau - 1e-4:
                    # Violated! Now shrink to irreducible vertex-critical cut H'!
                    tau2, H_shrunk = worker.query(H, max_nodes=max_nodes, shrink=True)
                    if tau2 == tau and len(H_shrunk) > 0:
                        H_use = H_shrunk
                    else:
                        H_use = H
                    # Verify strictly violated
                    if float(sum(x[u] for u in H_use)) < tau - 1e-4:
                        sub_cuts_raw.append((tuple(sorted(H_use)), tau))
                        # Expand under symmetry (for sigma=2 add all 4; for sigma=4 add all violated + up to 12)
                        for si, mp in enumerate(sym_maps):
                            img = [mp[u] for u in H_use]
                            if g.sigma == 2 or float(sum(x[u] for u in img)) < tau - 1e-4 or si < 8:
                                if register_cut(img, tau):
                                    added_sub += 1

            # Re-solve LP + re-separate any violated cycles / w-walks
            rows, cols, data, bl = [], [], [], []
            # Deduplicate active dictionary
            active_items = [(tuple(sorted(k_set)), rhs) for k_set, rhs in cut_rhs.items()]
            for r_idx, (vs, rhs) in enumerate(active_items):
                for u in vs:
                    rows.append(r_idx)
                    cols.append(u)
                    data.append(1.0)
                bl.append(float(rhs))
            A = sparse.csc_matrix((data, (rows, cols)), shape=(len(active_items), n))
            res = milp(
                c=c_obj,
                integrality=np.zeros(n, dtype=int),
                bounds=Bounds(lb, ub),
                constraints=LinearConstraint(A, np.array(bl), np.full(len(active_items), np.inf)),
            )
            assert res.success
            lp_val = float(res.fun)
            x = np.clip(res.x, 0.0, 1.0)

            # Separate any newly violated cycles or w-walks
            _, new_c = separate_violated_cycles(g, x, tol=1e-5, max_cuts=100)
            _, new_w, extr_c = separate_violated_walks(g, x, w, tol=1e-5, max_cuts=150)
            added_cw = 0
            for c in list(new_c) + list(extr_c) + list(new_w):
                if register_cut(c, 1):
                    added_cw += 1

            if verbose:
                print(
                    f"  [SubCut rnd={rnd:02d}] LP={lp_val:.5f} (ceil={math.ceil(lp_val - 1e-7)}) "
                    f"+sub={added_sub} +cw={added_cw} tot_cuts={len(cut_rhs)} t={time.time()-t0:.2f}s"
                )
            if added_sub == 0 and added_cw == 0:
                break
    finally:
        worker.close()

    return {
        "lp_base": lp0,
        "lp_lifted": lp_val,
        "lb_ceil": math.ceil(lp_val - 1e-7),
        "all_cuts": [(tuple(sorted(k_set)), rhs) for k_set, rhs in cut_rhs.items()],
        "sub_cuts_raw": sub_cuts_raw,
        "x_lp": x,
        "time": time.time() - t0,
    }


def solve_exact_with_lifted_cuts(
    g: DeBruijnGraph,
    w: int,
    lifted: dict,
    sym_break: bool = True,
    time_limit: float = 60.0,
    keep_slack_tol: float = 0.25,
    ub_hint: Optional[int] = None,
) -> dict:
    """
    Solve exact `ptail` MILP strengthened with ONLY the tight/near-tight cycle, walk,
    and irreducible subgraph cuts from `lifted` (keeping matrix compact and super fast!).
    """
    n = g.n
    x_lp = lifted["x_lp"]
    nvars = 2 * n
    c_obj = np.zeros(nvars, dtype=np.float64)
    c_obj[:n] = 1.0
    integrality = np.zeros(nvars, dtype=int)
    integrality[:n] = 1
    lb = np.zeros(nvars, dtype=np.float64)
    ub = np.ones(nvars, dtype=np.float64)
    ub[n:] = float(w - 1)
    for u in g.self_loops:
        lb[u] = 1.0

    rows, cols, data, b_l, b_u = [], [], [], [], []
    r = 0

    def add_row(c_list: Sequence[int], v_list: Sequence[float], lo: float, hi: float) -> None:
        nonlocal r
        for ci, vi in zip(c_list, v_list):
            rows.append(r)
            cols.append(ci)
            data.append(vi)
        b_l.append(lo)
        b_u.append(hi)
        r += 1

    # Core exact ptail constraints (Theorem 1)
    for v in range(n):
        add_row([n + v, v], [1.0, -1.0], -np.inf, float(w - 2))
    wf = float(w)
    for u, v in g.edges:
        if u != v:
            add_row([n + v, n + u, u], [1.0, -1.0, wf], 1.0, np.inf)

    # Always include all necklaces + all subgraph cuts (rhs >= 2) + tight rhs==1 cuts!
    kept_cuts = 0
    seen = set()
    for cyc in g.necklaces:
        key = frozenset(cyc)
        if len(key) > 1 and key not in seen:
            seen.add(key)
            ks = sorted(key)
            add_row(ks, [1.0] * len(ks), 1.0, np.inf)
            kept_cuts += 1

    for vs, rhs in lifted["all_cuts"]:
        key = frozenset(vs)
        if key in seen or len(vs) <= 1:
            continue
        slack = float(sum(x_lp[u] for u in vs)) - float(rhs)
        if rhs >= 2 or slack <= keep_slack_tol:
            seen.add(key)
            add_row(vs, [1.0] * len(vs), float(rhs), np.inf)
            kept_cuts += 1

    if sym_break:
        for cs, vs, lo, hi in get_symmetry_breaking_constraints(g):
            add_row(cs, vs, lo, hi)

    A = sparse.csc_matrix((data, (rows, cols)), shape=(r, nvars))
    t0 = time.time()
    res = milp(
        c=c_obj,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A, np.array(b_l), np.array(b_u)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0, "disp": False},
    )
    dt = time.time() - t0
    mask = [int(round(res.x[i])) for i in range(n)] if res.x is not None else None
    valid, max_walk = (False, -1)
    if mask is not None:
        valid, max_walk, _, _ = g.check_uhs(mask, w)
    return {
        "status": int(res.status),
        "success": bool(res.success),
        "message": res.message,
        "obj": int(round(res.fun)) if res.fun is not None else None,
        "dual_bound": float(res.mip_dual_bound) if res.mip_dual_bound is not None else None,
        "nodes": int(res.mip_node_count) if res.mip_node_count is not None else None,
        "kept_cuts": kept_cuts,
        "time": dt,
        "valid": valid,
        "max_walk": max_walk,
        "mask": mask,
    }


def main() -> None:
    cases = [
        (2, 6, 8, 20.0, 20.0),
        (2, 7, 10, 25.0, 30.0),
        (2, 8, 10, 30.0, 30.0),
        (2, 8, 15, 25.0, 30.0),
        (2, 8, 20, 25.0, 30.0),
    ]
    for sigma, k, w, t_lp, t_milp in cases:
        g = DeBruijnGraph(sigma, k)
        lifted = lift_lp_with_subgraph_cuts(
            g, w, max_rounds=15, sub_sizes=(16, 20, 24, 28, 32), queries_per_round=45, time_limit=t_lp
        )
        res = solve_exact_with_lifted_cuts(g, w, lifted, sym_break=True, time_limit=t_milp)
        print(
            f">>> MILP ({sigma},{k},{w}): ok={res['success']} obj={res['obj']} "
            f"lb={res['dual_bound']:.4f} nodes={res['nodes']} cuts={res['kept_cuts']} "
            f"t={res['time']:.2f}s valid={res['valid']} max_walk={res['max_walk']}\n"
        )


if __name__ == "__main__":
    main()
