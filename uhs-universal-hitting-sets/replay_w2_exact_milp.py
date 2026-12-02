#!/usr/bin/env python3
r"""
Standalone Exact Odd-Cycle Cutting-Plane + HiGHS MILP Replay Driver for:
  - DNA (4, 4, 2):  |V|=256, Mykkeltveit M=70, exact global optimum |U*(4,4,2)| = 159
  - Binary (2, 9, 2): |V|=512, Mykkeltveit M=60, exact global optimum |U*(2,9,2)| = 286

Depends ONLY on Python 3 stdlib + numpy + scipy (HiGHS).
Zero symmetry breaking is assumed: HiGHS proves global optimality directly over
all sigma^k vertices after fixing x_{a^k} = 1 on the sigma mandatory self-loops.

Formulation (Theorem 4(3)):
  Let L_loop = {a^k : a in Sigma_sigma} be the sigma self-loop vertices and
  V^o = V \ L_loop the sigma^k - sigma non-looped vertices. A set U containing
  L_loop is a valid (sigma, k, 2)-UHS iff U \ L_loop is a vertex cover of the
  simple undirected graph G_undir^o(sigma, k) induced on V^o.
  Every odd cycle C of length 2r+1 in G_undir^o(sigma, k) yields the valid
  inequality sum_{v in C} x_v >= r + 1, separated in polynomial time via
  shortest odd closed walks in the bipartite double with edge weights
  w_e = max(0, x_u + x_v - 1) < 1 (Gerards-Schrijver / Barahona-Mahjoub).

Usage:
  python3 replay_w2_exact_milp.py
  python3 replay_w2_exact_milp.py --instances 4,4 --rounds-442 60
  python3 replay_w2_exact_milp.py --instances 2,9 --rounds-292 50
"""
from __future__ import annotations

import argparse
import heapq
import json
import math
import os
import time
from fractions import Fraction
from typing import Dict, List, Sequence, Set, Tuple

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def build_debruijn(sigma: int, k: int) -> Tuple[int, List[Tuple[int, int]], Set[int]]:
    n = sigma ** k
    mod = n // sigma
    edges: List[Tuple[int, int]] = []
    self_loops: Set[int] = set()
    for u in range(n):
        base = (u % mod) * sigma
        for c in range(sigma):
            v = base + c
            edges.append((u, v))
            if u == v:
                self_loops.add(u)
    return n, edges, self_loops


def verify_uhs_mask(sigma: int, k: int, w: int, mask: Sequence[int]) -> Tuple[bool, int]:
    """Exact standalone Kahn topological sort + longest-walk DP verifier."""
    n = sigma ** k
    mod = n // sigma
    rem = [u for u in range(n) if mask[u] == 0]
    rem_set = set(rem)
    adj: Dict[int, List[int]] = {u: [] for u in rem}
    indeg: Dict[int, int] = {u: 0 for u in rem}
    for u in rem:
        base = (u % mod) * sigma
        for c in range(sigma):
            v = base + c
            if v in rem_set:
                if u == v:
                    return False, w
                adj[u].append(v)
                indeg[v] += 1
    q = [u for u in rem if indeg[u] == 0]
    dp = {u: 1 for u in rem}
    vis = 0
    max_walk = 0
    while q:
        u = q.pop()
        vis += 1
        if dp[u] > max_walk:
            max_walk = dp[u]
        for v in adj[u]:
            if dp[u] + 1 > dp[v]:
                dp[v] = dp[u] + 1
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    return (vis == len(rem) and max_walk < w), max_walk


def decode_kmer(u: int, sigma: int, k: int) -> str:
    alph = "ACGT" if sigma == 4 else "".join(str(i) for i in range(sigma))
    chars = []
    for _ in range(k):
        chars.append(alph[u % sigma])
        u //= sigma
    return "".join(reversed(chars))


def extract_rational_farkas_dual(
    n: int,
    self_loops: Set[int],
    cuts: List[Tuple[Tuple[int, ...], int]],
    max_denom: int = 1200,
) -> dict:
    """
    Solve the final LP over all collected cuts + mandatory self-loops and round
    active dual multipliers to exact fractions.Fraction via Theorem 6 (Farkas).
    """
    all_cuts: List[Tuple[Tuple[int, ...], int]] = [((u,), 1) for u in sorted(self_loops)] + list(cuts)
    m = len(all_cuts)
    rows, cols, vals, b_l = [], [], [], []
    for r_idx, (vs, rhs) in enumerate(all_cuts):
        for u in vs:
            rows.append(r_idx)
            cols.append(u)
            vals.append(1.0)
        b_l.append(float(rhs))
    A_ub = sparse.csc_matrix((-np.array(vals), (rows, cols)), shape=(m, n))
    b_ub = -np.array(b_l)
    res = linprog(c=np.ones(n, dtype=np.float64), A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
    if not res.success:
        raise RuntimeError(f"Final LP failed: {res.message}")

    # scipy highs: A_ub x <= b_ub => marginals <= 0, so nonnegative duals are y = -marginals
    y_raw = np.maximum(0.0, -np.asarray(res.ineqlin.marginals, dtype=np.float64))
    best_lb = Fraction(-1)
    best_support = []
    for den in (40, 100, 200, 600, max_denom):
        load = [Fraction(0)] * n
        dual_sum = Fraction(0)
        supp = []
        for idx, lam_f in enumerate(y_raw):
            if lam_f <= 1e-10:
                continue
            lam_q = Fraction(float(lam_f)).limit_denominator(den)
            if lam_q <= 0:
                continue
            vs, rhs = all_cuts[idx]
            for u in vs:
                load[u] += lam_q
            dual_sum += lam_q * rhs
            supp.append({"verts": list(vs), "rhs": int(rhs), "weight": f"{lam_q.numerator}/{lam_q.denominator}"})
        excess = sum(max(Fraction(0), ld - Fraction(1)) for ld in load)
        lb_q = dual_sum - excess
        if lb_q > best_lb:
            best_lb = lb_q
            best_support = supp

    return {
        "lp_float": float(res.fun),
        "exact_rational_lb_str": f"{best_lb.numerator}/{best_lb.denominator}",
        "exact_rational_lb_float": float(best_lb),
        "exact_int_lb": math.ceil(best_lb),
        "support_size": len(best_support),
        "support": best_support,
    }


def replay_w2_instance(
    sigma: int,
    k: int,
    max_sep_rounds: int,
    time_limit: float = 120.0,
) -> dict:
    """
    Replay the exact two-stage solve for (sigma, k, w=2):
      Stage 1: Iterative exact polynomial-time odd-cycle LP cutting-plane separation
               on the induced non-looped undirected graph G_undir^o(sigma, k),
               capped at max_sep_rounds (terminating early if no violated odd cycle exists).
      Stage 2: Exact HiGHS branch-and-cut MILP (zero symmetry breaking, mip_rel_gap=0.0)
               closing the integer optimality gap to exact |U*(sigma, k, 2)|.
    """
    t0 = time.time()
    n, directed_edges, self_loops = build_debruijn(sigma, k)
    non_loops = [u for u in range(n) if u not in self_loops]

    # Induced simple undirected graph G_undir^o(sigma, k) on V^o = V \ L_loop
    adj: List[Set[int]] = [set() for _ in range(n)]
    edges: List[Tuple[int, int]] = []
    for u, v in directed_edges:
        if u == v or u in self_loops or v in self_loops:
            continue
        a, b = (u, v) if u < v else (v, u)
        if b not in adj[a]:
            adj[a].add(b)
            adj[b].add(a)
            edges.append((a, b))

    cuts: List[Tuple[Tuple[int, ...], int]] = []
    seen_cuts: Set[Tuple[Tuple[int, ...], int]] = set()

    def add_cut(vs: Sequence[int], rhs: int) -> bool:
        key = (tuple(sorted(set(vs))), int(rhs))
        if key in seen_cuts or len(key[0]) < 2:
            return False
        seen_cuts.add(key)
        cuts.append(key)
        return True

    # Seed with all edges x_u + x_v >= 1 and all triangles x_u + x_v + x_w >= 2 on V^o
    for a, b in edges:
        add_cut((a, b), 1)
    for u in non_loops:
        for v in adj[u]:
            if v > u:
                for w_node in adj[u].intersection(adj[v]):
                    if w_node > v:
                        add_cut((u, v, w_node), 2)

    print(
        f"\n=== REPLAY ({sigma},{k},2): |V|={n}, |V^o|={len(non_loops)}, "
        f"|E(G_undir^o)|={len(edges)}, init_cuts={len(cuts)}, max_sep_rounds={max_sep_rounds} ===",
        flush=True,
    )

    c_obj = np.ones(n, dtype=np.float64)
    lb = np.zeros(n, dtype=np.float64)
    ub = np.ones(n, dtype=np.float64)
    for u in self_loops:
        lb[u] = 1.0

    trajectory: List[Tuple[int, float, int]] = []
    truncated = False
    lp_val = 0.0
    for rd in range(1, max_sep_rounds + 1):
        rows, cols, vals, b_l = [], [], [], []
        for r_idx, (vs, rhs) in enumerate(cuts):
            for u in vs:
                rows.append(r_idx)
                cols.append(u)
                vals.append(1.0)
            b_l.append(float(rhs))
        A_ub = sparse.csc_matrix((-np.array(vals), (rows, cols)), shape=(len(cuts), n))
        b_ub = -np.array(b_l)
        res_lp = linprog(c=c_obj, A_ub=A_ub, b_ub=b_ub, bounds=list(zip(lb, ub)), method="highs")
        if not res_lp.success:
            raise RuntimeError(f"LP failed at round {rd}: {res_lp.message}")
        x = res_lp.x
        lp_val = float(res_lp.fun)

        # Exact polynomial-time odd-cycle separation via bipartite Dijkstra
        new_added = 0
        for s in non_loops:
            dist = [1.0] * (2 * n)
            parent = [-1] * (2 * n)
            start = 2 * s
            target = 2 * s + 1
            dist[start] = 0.0
            pq = [(0.0, start)]
            while pq:
                d, cur = heapq.heappop(pq)
                if d > dist[cur] + 1e-12:
                    continue
                if d >= 0.995:
                    break
                if cur == target:
                    walk = []
                    node = target
                    while node != -1:
                        walk.append(node // 2)
                        node = parent[node]
                    walk.reverse()
                    cyc = walk[:-1]
                    if len(cyc) % 2 == 1 and len(cyc) == len(set(cyc)):
                        rhs = (len(cyc) + 1) // 2
                        if sum(x[v] for v in cyc) < rhs - 1e-4:
                            if add_cut(cyc, rhs):
                                new_added += 1
                    break
                u = cur // 2
                npar = 1 - (cur & 1)
                xu = x[u]
                for v in adj[u]:
                    w_e = xu + x[v] - 1.0
                    if w_e < 0.0:
                        w_e = 0.0
                    nd = d + w_e
                    nxt = 2 * v + npar
                    if nd < dist[nxt] - 1e-12 and nd < 0.995:
                        dist[nxt] = nd
                        parent[nxt] = cur
                        heapq.heappush(pq, (nd, nxt))

        trajectory.append((rd, lp_val, new_added))
        if rd == 1 or rd % 10 == 0 or new_added == 0 or rd == max_sep_rounds:
            print(
                f"  [sep rd {rd:2d}] LP={lp_val:.6f} new_odd_cycles={new_added:3d} "
                f"total_cuts={len(cuts)} ({time.time()-t0:.2f}s)",
                flush=True,
            )
        if new_added == 0:
            break
    else:
        truncated = True

    t_sep = time.time() - t0
    dc = extract_rational_farkas_dual(n, self_loops, cuts)
    print(
        f"  [Stage 1 Complete] rounds={len(trajectory)} truncated={truncated} "
        f"last_sep_LP={lp_val:.6f} post_cut_LP={dc['lp_float']:.6f} "
        f"Farkas={dc['exact_rational_lb_str']} (ceil={dc['exact_int_lb']}, supp={dc['support_size']})",
        flush=True,
    )

    # Stage 2: Exact integer MILP solve with HiGHS (ZERO symmetry breaking!)
    t_milp0 = time.time()
    rows, cols, vals, b_l = [], [], [], []
    for r_idx, (vs, rhs) in enumerate(cuts):
        for u in vs:
            rows.append(r_idx)
            cols.append(u)
            vals.append(1.0)
        b_l.append(float(rhs))
    A_csc = sparse.csc_matrix((vals, (rows, cols)), shape=(len(cuts), n))
    res_mip = milp(
        c=c_obj,
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A_csc, np.array(b_l), np.full(len(cuts), np.inf)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0, "disp": False},
    )
    t_milp = time.time() - t_milp0

    if not (res_mip.status == 0 and res_mip.x is not None):
        raise RuntimeError(f"HiGHS MILP did not prove optimality: status={res_mip.status}")
    obj = int(round(float(res_mip.fun)))
    db = float(getattr(res_mip, "mip_dual_bound", 0.0) or 0.0)
    if db < obj - 1e-6:
        raise RuntimeError(f"MILP dual bound {db} < obj {obj}")
    mask = [int(round(v)) for v in res_mip.x]
    if sum(mask) != obj:
        raise RuntimeError(f"MILP solution cardinality {sum(mask)} != obj {obj}")
    valid, max_walk = verify_uhs_mask(sigma, k, 2, mask)
    if not valid:
        raise RuntimeError(f"MILP witness failed independent Kahn/DP UHS check (max_walk={max_walk})!")

    print(
        f"  [Stage 2 MILP EXACT] |U*({sigma},{k},2)| = {obj} (dual_bound={db:.6f}, sym_break=False, "
        f"milp_time={t_milp:.2f}s, total_time={time.time()-t0:.2f}s, max_walk={max_walk}/1) [VERIFIED]",
        flush=True,
    )
    return {
        "sigma": sigma,
        "k": k,
        "w": 2,
        "n": n,
        "sep_rounds": len(trajectory),
        "sep_truncated": truncated,
        "last_sep_lp": lp_val,
        "post_cut_lp": dc["lp_float"],
        "farkas_rational_lb": dc["exact_rational_lb_str"],
        "farkas_int_lb": dc["exact_int_lb"],
        "exact_optimal": True,
        "exact_opt_size": obj,
        "milp_dual_bound": db,
        "sym_break": False,
        "sep_time_sec": round(t_sep, 3),
        "milp_time_sec": round(t_milp, 3),
        "total_time_sec": round(time.time() - t0, 3),
        "trajectory": [[rd, round(val, 6)] for rd, val, _ in trajectory],
        "kmers": [decode_kmer(u, sigma, k) for u in range(n) if mask[u] == 1],
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Exact replay driver for UHS w=2 odd-cycle + HiGHS MILP proofs.")
    ap.add_argument("--instances", nargs="+", default=["4,4", "2,9"],
                    help="Pairs sigma,k to replay (default: 4,4 2,9)")
    ap.add_argument("--rounds-442", type=int, default=60,
                    help="Max odd-cycle separation rounds for (4,4,2) (default: 60)")
    ap.add_argument("--rounds-292", type=int, default=50,
                    help="Max odd-cycle separation rounds for (2,9,2) (default: 50)")
    ap.add_argument("--time-limit", type=float, default=300.0,
                    help="HiGHS MILP time limit in seconds (default: 300)")
    ap.add_argument("--save-json", default="",
                    help="Optional path to save replay transcript JSON")
    args = ap.parse_args()

    results = {}
    expected = {(4, 4): 159, (2, 9): 286}
    for spec in args.instances:
        sigma, k = (int(x) for x in spec.split(","))
        mr = args.rounds_442 if (sigma, k) == (4, 4) else (args.rounds_292 if (sigma, k) == (2, 9) else 50)
        res = replay_w2_instance(sigma, k, max_sep_rounds=mr, time_limit=args.time_limit)
        if (sigma, k) in expected and res["exact_opt_size"] != expected[(sigma, k)]:
            raise RuntimeError(
                f"Expected |U*({sigma},{k},2)|={expected[(sigma, k)]}, got {res['exact_opt_size']}"
            )
        results[f"({sigma},{k},2)"] = res

    if args.save_json:
        with open(args.save_json, "w", encoding="utf-8") as fh:
            json.dump(results, fh, indent=2)
        print(f"\nSaved replay results to {args.save_json}")

    print("\nALL W=2 EXACT MILP REPLAYS PASSED!")


if __name__ == "__main__":
    main()
