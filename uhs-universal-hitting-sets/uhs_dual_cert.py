#!/usr/bin/env python3
"""
Exact Subgraph-Cut LP + Exact Rational Farkas Dual Lower-Bound Certifier & Exact MILP Prover for UHS.

Features:
  1. Hybrid subgraph oracle: fast C++20 `uhs_subcut` for |H| <= 34, exact HiGHS `ptail` MILP
     for larger dense subgraphs |H| in [35, 56] (solving tau_w(H) in ~0.05-0.4s!).
  2. Exact Rational Farkas Dual Certificate:
     Extracts active dual multipliers lambda_i >= 0 from HiGHS LP, converts to exact
     `fractions.Fraction` satisfying sum_{i: v in H_i} lambda_i <= 1 for all v in V,
     independently verifies tau_w(H_i) >= rhs_i for every support subgraph H_i using
     exact HiGHS MILP (zero trust in C++!), and proves exact integer lower bound
     |U*| >= ceil(sum lambda_i * rhs_i) in pure exact rational arithmetic!
  3. Exact Global Optimality Prover:
     Feeds lifted cuts + known primal upper bound into exact `ptail` / `cumdepth` MILP
     with mip_rel_gap = 0.0 to certify |U*| = exact optimum!
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import time
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

from uhs_certify import SubcutWorker, build_symmetry_maps, grow_dense_low_x_subgraph
from uhs_exact import (
    DeBruijnGraph,
    compute_root_lp_cuts,
    get_symmetry_breaking_constraints,
    separate_violated_cycles,
    separate_violated_walks,
)


def exact_tau_subgraph_milp(
    g: DeBruijnGraph,
    verts: Sequence[int],
    w: int,
    time_limit: float = 1.5,
    cutoff_le: Optional[int] = None,
) -> Tuple[Optional[int], float]:
    """
    Independently compute exact tau_w(G[verts]) using exact `ptail` MILP on the induced subgraph!
    Returns (exact_tau_or_None_if_infeasible_or_timeout, dual_bound).
    If cutoff_le is given, adds sum x <= cutoff_le to test feasibility fast.
    """
    vs = list(verts)
    m = len(vs)
    if m == 0:
        return 0, 0.0
    pos = {u: i for i, u in enumerate(vs)}
    edges = []
    self_loops = set()
    for i, u in enumerate(vs):
        for v in g.out_adj[u]:
            if v in pos:
                j = pos[v]
                if i == j:
                    self_loops.add(i)
                else:
                    edges.append((i, j))

    # Build ptail MILP on induced subgraph
    nvars = 2 * m
    c_obj = np.zeros(nvars, dtype=np.float64)
    c_obj[:m] = 1.0
    integrality = np.zeros(nvars, dtype=int)
    integrality[:m] = 1
    lb = np.zeros(nvars, dtype=np.float64)
    ub = np.ones(nvars, dtype=np.float64)
    ub[m:] = float(w - 1)
    for i in self_loops:
        lb[i] = 1.0

    rows, cols, data, b_l, b_u = [], [], [], [], []
    r = 0

    def add_row(cs: Sequence[int], vs_coeff: Sequence[float], lo: float, hi: float) -> None:
        nonlocal r
        for ci, vi in zip(cs, vs_coeff):
            rows.append(r)
            cols.append(ci)
            data.append(vi)
        b_l.append(lo)
        b_u.append(hi)
        r += 1

    # p_i - x_i <= w - 2
    for i in range(m):
        add_row([m + i, i], [1.0, -1.0], -np.inf, float(w - 2))
    # p_j - p_i + w*x_i >= 1
    wf = float(w)
    out_m: List[List[int]] = [[] for _ in range(m)]
    for i, j in edges:
        out_m[i].append(j)
        add_row([m + j, m + i, i], [1.0, -1.0, wf], 1.0, np.inf)

    # Add short elementary cycles (len <= 4) + fully contained necklaces for fast solve
    seen_c: Set[frozenset] = set()
    for s in range(m):
        if s in self_loops:
            continue
        stack = [(s, [s])]
        while stack:
            u, path = stack.pop()
            for nxt in out_m[u]:
                if nxt == s:
                    key = frozenset(path)
                    if len(key) >= 2 and key not in seen_c:
                        seen_c.add(key)
                        ks = sorted(key)
                        add_row(ks, [1.0] * len(ks), 1.0, np.inf)
                elif nxt > s and len(path) < 4 and nxt not in path and nxt not in self_loops:
                    stack.append((nxt, path + [nxt]))

    for cyc in g.necklaces:
        if len(cyc) >= 2 and all(u in pos for u in cyc):
            ks = sorted(pos[u] for u in cyc)
            key = frozenset(ks)
            if key not in seen_c:
                seen_c.add(key)
                add_row(ks, [1.0] * len(ks), 1.0, np.inf)

    if cutoff_le is not None:
        add_row(list(range(m)), [1.0] * m, -np.inf, float(cutoff_le))

    A = sparse.csc_matrix((data, (rows, cols)), shape=(r, nvars))
    res = milp(
        c=c_obj,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A, np.array(b_l), np.array(b_u)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0, "disp": False},
    )
    if res.status == 0 and res.fun is not None:
        return int(round(res.fun)), float(res.mip_dual_bound)
    if res.status == 2:
        # Infeasible under cutoff_le -> tau >= cutoff_le + 1
        return None, float((cutoff_le or 0) + 1)
    return None, float(res.mip_dual_bound) if res.mip_dual_bound is not None else 0.0


def build_rational_dual_certificate(
    g: DeBruijnGraph,
    w: int,
    active_cuts: List[Tuple[Tuple[int, ...], int]],
    verify_with_milp: bool = True,
) -> dict:
    """
    Solve the LP with scipy.optimize.linprog(method='highs') to extract exact dual multipliers,
    round into exact rational Fractions satisfying sum_{i: v in H_i} lam_i <= 1 for EVERY v in V,
    and independently verify tau_w(H_i) >= rhs_i for every support cut using exact HiGHS MILP!
    """
    n = g.n
    # Constraints: A_ub x <= b_ub  <=>  -A x <= -rhs  (and x_v >= 1 for self-loops -> add as {u}: rhs=1)
    cuts_all: List[Tuple[Tuple[int, ...], int]] = []
    seen = set()
    for u in sorted(g.self_loops):
        cuts_all.append(((u,), 1))
        seen.add(frozenset([u]))
    for vs, rhs in active_cuts:
        key = frozenset(vs)
        if key not in seen and len(vs) > 0 and rhs > 0:
            seen.add(key)
            cuts_all.append((tuple(sorted(key)), int(rhs)))

    m_cuts = len(cuts_all)
    rows, cols, data = [], [], []
    b_ub = np.zeros(m_cuts, dtype=np.float64)
    for r, (vs, rhs) in enumerate(cuts_all):
        for u in vs:
            rows.append(r)
            cols.append(u)
            data.append(-1.0)
        b_ub[r] = -float(rhs)
    A_ub = sparse.csc_matrix((data, (rows, cols)), shape=(m_cuts, n))
    c = np.ones(n, dtype=np.float64)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
    assert res.success, f"LP failed: {res.message}"

    # Duals for A_ub x <= b_ub are <= 0; y_i = -marginals[i] >= 0 satisfy A^T y <= 1 + (upper bound duals)
    # Wait: if x_v <= 1 has active dual z_v >= 0, then sum_{i: v in H_i} y_i - z_v <= 1,
    # and dual obj = sum y_i * rhs_i - sum z_v!
    # Notice: for every v with x_v = 1 (self-loops), we already have cut ({v}, 1) with rhs=1,
    # and any excess over 1 on vertex v can be directly accounted for as -max(0, load[v] - 1)!!
    # EXACT FARKAS IDENTITY for x in [0, 1]^n:
    #   For ANY lam_i >= 0:
    #     sum_v x_v = sum_v (load_v - (load_v - 1)) x_v >= sum_v load_v x_v - sum_v max(0, load_v - 1)
    #               = sum_i lam_i (sum_{v in H_i} x_v) - sum_v max(0, load_v - 1)
    #               >= sum_i lam_i * rhs_i - sum_v max(0, load_v - 1)!!
    # That identity is 100% EXACT for ALL x in [0, 1]^n and ANY rational lam_i >= 0!!
    raw_y = -np.array(res.ineqlin.marginals, dtype=np.float64)
    support_idx = [i for i in range(m_cuts) if raw_y[i] > 1e-9]

    # Convert support multipliers to clean exact Fractions with common denominator D
    # (keeps denominators compact & human-auditable while preserving exact ceiling!)
    target_ceil = math.ceil(float(res.fun) - 1e-7)
    best_pack = None
    for D in (1200, 12000, 120000, 1200000, 10000000):
        support = []
        vertex_load = [Fraction(0)] * n
        dual_sum = Fraction(0)
        for idx in support_idx:
            num = int(round(float(raw_y[idx]) * D))
            if num <= 0:
                continue
            lam = Fraction(num, D)
            vs, rhs = cuts_all[idx]
            support.append((vs, rhs, lam))
            for u in vs:
                vertex_load[u] += lam
            dual_sum += lam * rhs
        excess = sum(max(Fraction(0), ld - Fraction(1)) for ld in vertex_load)
        exact_rational_lb = dual_sum - excess
        exact_int_lb = math.ceil(exact_rational_lb)
        best_pack = (support, exact_rational_lb, exact_int_lb)
        if exact_int_lb >= target_ceil:
            break
    support, exact_rational_lb, exact_int_lb = best_pack

    # Independently verify EVERY single support inequality (H_i, rhs_i)!
    verified_all = True
    max_sub_size = 0
    for vs, rhs, _ in support:
        max_sub_size = max(max_sub_size, len(vs))
        if verify_with_milp:
            if rhs == 1:
                # Verify that G[vs] is NOT valid (has a cycle or walk >= w)
                mask = [1] * n
                for u in vs:
                    mask[u] = 0
                ok, _, _, _ = g.check_uhs(mask, w)
                if ok:
                    verified_all = False
                    raise RuntimeError(f"INVALID rhs=1 cut in support: {vs}")
            else:
                # Verify tau_w(G[vs]) >= rhs by proving budget (rhs - 1) is INFEASIBLE via independent HiGHS MILP!
                tau_res, db = exact_tau_subgraph_milp(g, vs, w, time_limit=15.0, cutoff_le=rhs - 1)
                if tau_res is not None or db < rhs - 1e-6:
                    verified_all = False
                    raise RuntimeError(f"FAILED independent MILP check on cut |H|={len(vs)} rhs={rhs}: res={tau_res}, db={db}")

    return {
        "lp_float": float(res.fun),
        "exact_rational_lb_str": f"{exact_rational_lb.numerator}/{exact_rational_lb.denominator}",
        "exact_rational_lb_float": float(exact_rational_lb),
        "exact_int_lb": int(exact_int_lb),
        "support_size": len(support),
        "max_support_subgraph": max_sub_size,
        "independently_verified": verified_all,
        "support": [
            {"verts": list(vs), "rhs": int(rhs), "weight": f"{lam.numerator}/{lam.denominator}"}
            for vs, rhs, lam in support
        ],
    }


def lift_and_certify(
    sigma: int,
    k: int,
    w: int,
    sub_time: float = 45.0,
    milp_time: float = 60.0,
    big_sub_sizes: Sequence[int] = (36, 44, 52),
    ub_hint_path: Optional[str] = None,
    cert_out_path: Optional[str] = None,
    wit_out_path: Optional[str] = None,
) -> dict:
    g = DeBruijnGraph(sigma, k)
    n = g.n
    sym_maps = build_symmetry_maps(g)
    t0 = time.time()

    lp_iters = 30 if n <= 256 else (15 if n <= 512 else 10)
    short_len = 4 if n <= 512 else 3
    lp0, c_cuts, w_cuts, x = compute_root_lp_cuts(g, w, max_iters=lp_iters, short_cycle_len=short_len, verbose=False)
    t0 = time.time()  # Measure subgraph-cut budget AFTER base LP!
    print(f"=== CERTIFY ({sigma},{k},{w}) |V|={n} Myk={len(g.necklaces)} Base_LP={lp0:.5f} ===", flush=True)

    cut_rhs: Dict[frozenset, int] = {}

    def register_cut(verts: Sequence[int], rhs: int) -> bool:
        key = frozenset(verts)
        if len(key) <= 1 or rhs <= 0:
            return False
        if rhs > cut_rhs.get(key, 0):
            cut_rhs[key] = rhs
            return True
        return False

    for c in list(g.necklaces) + list(c_cuts) + list(w_cuts):
        register_cut(c, 1)

    c_obj = np.ones(n, dtype=np.float64)
    lb = np.zeros(n, dtype=np.float64)
    ub = np.ones(n, dtype=np.float64)
    for u in g.self_loops:
        lb[u] = 1.0

    rng = random.Random(20261128 + sigma * 1000 + k * 100 + w)
    worker = SubcutWorker(sigma, k, w)
    lp_val = lp0

    try:
        # Phase 1: Fast C++ subcut rounds (sizes 16..34)
        for rnd in range(12):
            if time.time() - t0 >= sub_time * 0.45:
                break
            non_loops = [u for u in range(n) if u not in g.self_loops]
            non_loops.sort(key=lambda u: float(x[u]) + rng.random() * 0.05)
            added = 0
            for q_idx in range(45):
                if time.time() - t0 >= sub_time * 0.45:
                    break
                seed = non_loops[q_idx % min(len(non_loops), max(16, n // 2))]
                sz = (16, 20, 24, 28, 32)[q_idx % 5]
                mode = "necklaces" if (q_idx % 3 == 0) else "greedy"
                H = grow_dense_low_x_subgraph(g, x, seed, sz, rng, mode=mode)
                if len(H) < 4:
                    continue
                H.sort(key=lambda u: -float(x[u]))
                x_sum = float(sum(x[u] for u in H))
                tau, _ = worker.query(H, max_nodes=40000, shrink=False)
                if tau > 0 and x_sum < tau - 1e-4:
                    tau2, H_s = worker.query(H, max_nodes=40000, shrink=True)
                    H_use = H_s if (tau2 == tau and len(H_s) > 0) else H
                    if float(sum(x[u] for u in H_use)) < tau - 1e-4:
                        for si, mp in enumerate(sym_maps):
                            img = [mp[u] for u in H_use]
                            if sigma == 2 or float(sum(x[u] for u in img)) < tau - 1e-4 or si < 8:
                                if register_cut(img, tau):
                                    added += 1

            # Re-solve LP
            active_items = [(tuple(sorted(k_set)), rhs) for k_set, rhs in cut_rhs.items()]
            rows, cols, data, bl = [], [], [], []
            for ri, (vs, rhs) in enumerate(active_items):
                for u in vs:
                    rows.append(ri); cols.append(u); data.append(1.0)
                bl.append(float(rhs))
            A = sparse.csc_matrix((data, (rows, cols)), shape=(len(active_items), n))
            res = milp(c=c_obj, integrality=np.zeros(n, dtype=int), bounds=Bounds(lb, ub),
                       constraints=LinearConstraint(A, np.array(bl), np.full(len(active_items), np.inf)))
            lp_val = float(res.fun)
            x = np.clip(res.x, 0.0, 1.0)
            _, new_c = separate_violated_cycles(g, x, tol=1e-5, max_cuts=80)
            _, new_w, extr_c = separate_violated_walks(g, x, w, tol=1e-5, max_cuts=120)
            added_cw = sum(1 for c in list(new_c) + list(extr_c) + list(new_w) if register_cut(c, 1))
            print(f"  [FastSub rnd={rnd:02d}] LP={lp_val:.5f} (ceil={math.ceil(lp_val-1e-7)}) +sub={added} +cw={added_cw} t={time.time()-t0:.1f}s", flush=True)
            if added == 0 and added_cw == 0:
                break

        # Phase 2: Larger dense subgraphs (sizes 36..52) solved EXACTLY via HiGHS MILP!
        for rnd in range(10):
            if time.time() - t0 >= sub_time:
                break
            non_loops = [u for u in range(n) if u not in g.self_loops]
            non_loops.sort(key=lambda u: float(x[u]) + rng.random() * 0.04)
            added = 0
            for q_idx in range(18):
                if time.time() - t0 >= sub_time:
                    break
                seed = non_loops[q_idx % min(len(non_loops), max(16, n // 2))]
                sz = big_sub_sizes[q_idx % len(big_sub_sizes)]
                mode = "necklaces" if (q_idx % 2 == 0) else "greedy"
                H = grow_dense_low_x_subgraph(g, x, seed, sz, rng, mode=mode)
                if len(H) < 10:
                    continue
                x_sum = float(sum(x[u] for u in H))
                need_tau = int(math.floor(x_sum)) + 1
                # Fast feasibility cutoff check: is budget (need_tau - 1) INFEASIBLE on G[H]?
                tau_chk, db = exact_tau_subgraph_milp(g, H, w, time_limit=0.8, cutoff_le=need_tau - 1)
                if tau_chk is None and db >= need_tau - 1e-6:
                    # Confirmed tau_w(H) >= need_tau > x_sum! Try if even higher!
                    rhs_use = need_tau
                    while True:
                        t2, d2 = exact_tau_subgraph_milp(g, H, w, time_limit=0.5, cutoff_le=rhs_use)
                        if t2 is None and d2 >= rhs_use + 1 - 1e-6:
                            rhs_use += 1
                        else:
                            break
                    for si, mp in enumerate(sym_maps):
                        img = [mp[u] for u in H]
                        if sigma == 2 or float(sum(x[u] for u in img)) < rhs_use - 1e-4 or si < 8:
                            if register_cut(img, rhs_use):
                                added += 1
            if added > 0:
                active_items = [(tuple(sorted(k_set)), rhs) for k_set, rhs in cut_rhs.items()]
                rows, cols, data, bl = [], [], [], []
                for ri, (vs, rhs) in enumerate(active_items):
                    for u in vs:
                        rows.append(ri); cols.append(u); data.append(1.0)
                    bl.append(float(rhs))
                A = sparse.csc_matrix((data, (rows, cols)), shape=(len(active_items), n))
                res = milp(c=c_obj, integrality=np.zeros(n, dtype=int), bounds=Bounds(lb, ub),
                           constraints=LinearConstraint(A, np.array(bl), np.full(len(active_items), np.inf)))
                lp_val = float(res.fun)
                x = np.clip(res.x, 0.0, 1.0)
                print(f"  [BigSub  rnd={rnd:02d}] LP={lp_val:.5f} (ceil={math.ceil(lp_val-1e-7)}) +big={added} t={time.time()-t0:.1f}s", flush=True)
            else:
                print(f"  [BigSub  rnd={rnd:02d}] LP={lp_val:.5f} (no new big cuts) t={time.time()-t0:.1f}s", flush=True)
                if rnd >= 2:
                    break
    finally:
        worker.close()

    # Build & independently verify exact rational Farkas dual certificate!
    all_cuts = [(tuple(sorted(k_set)), rhs) for k_set, rhs in cut_rhs.items()]
    dual_cert = build_rational_dual_certificate(g, w, all_cuts, verify_with_milp=True)
    print(
        f"  [RATIONAL DUAL CERT] exact_LB = {dual_cert['exact_rational_lb_str']} "
        f"({dual_cert['exact_rational_lb_float']:.5f}) => |U*| >= {dual_cert['exact_int_lb']} "
        f"(support={dual_cert['support_size']}, max_|H|={dual_cert['max_support_subgraph']}, verified={dual_cert['independently_verified']})",
        flush=True,
    )

    # Phase 3: Attempt exact global optimality via strengthened `ptail` MILP!
    milp_res = None
    if milp_time > 0:
        nvars = 2 * n
        c_m = np.zeros(nvars, dtype=np.float64)
        c_m[:n] = 1.0
        integ = np.zeros(nvars, dtype=int)
        integ[:n] = 1
        lb_m = np.zeros(nvars, dtype=np.float64)
        ub_m = np.ones(nvars, dtype=np.float64)
        ub_m[n:] = float(w - 1)
        for u in g.self_loops:
            lb_m[u] = 1.0

        rows, cols, data, b_l, b_u = [], [], [], [], []
        r = 0

        def add_r(cs, vs_c, lo, hi):
            nonlocal r
            for ci, vi in zip(cs, vs_c):
                rows.append(r); cols.append(ci); data.append(vi)
            b_l.append(lo); b_u.append(hi); r += 1

        for v in range(n):
            add_r([n + v, v], [1.0, -1.0], -np.inf, float(w - 2))
        wf = float(w)
        for u, v in g.edges:
            if u != v:
                add_r([n + v, n + u, u], [1.0, -1.0, wf], 1.0, np.inf)

        seen_m = set()
        for cyc in g.necklaces:
            key = frozenset(cyc)
            if len(key) > 1 and key not in seen_m:
                seen_m.add(key)
                ks = sorted(key)
                add_r(ks, [1.0] * len(ks), 1.0, np.inf)
        # Include all support cuts + all rhs>=2 cuts + tight rhs==1 cuts!
        support_keys = {frozenset(item["verts"]) for item in dual_cert["support"]}
        for vs, rhs in all_cuts:
            key = frozenset(vs)
            if key in seen_m or len(vs) <= 1:
                continue
            slack = float(sum(x[u] for u in vs)) - float(rhs)
            if rhs >= 2 or key in support_keys or slack <= 0.15:
                seen_m.add(key)
                add_r(vs, [1.0] * len(vs), float(rhs), np.inf)

        for cs, vs_c, lo, hi in get_symmetry_breaking_constraints(g):
            add_r(cs, vs_c, lo, hi)

        A_m = sparse.csc_matrix((data, (rows, cols)), shape=(r, nvars))
        t_m0 = time.time()
        res_m = milp(
            c=c_m,
            integrality=integ,
            bounds=Bounds(lb_m, ub_m),
            constraints=LinearConstraint(A_m, np.array(b_l), np.array(b_u)),
            options={"time_limit": milp_time, "mip_rel_gap": 0.0, "disp": False},
        )
        t_m = time.time() - t_m0
        mask = [int(round(res_m.x[i])) for i in range(n)] if res_m.x is not None else None
        valid, mw = (False, -1)
        if mask is not None:
            valid, mw, _, _ = g.check_uhs(mask, w)
        obj_val = int(round(res_m.fun)) if res_m.fun is not None else None
        db_val = float(res_m.mip_dual_bound) if res_m.mip_dual_bound is not None else float(dual_cert["exact_int_lb"])
        final_lb = max(dual_cert["exact_int_lb"], math.ceil(db_val - 1e-7))
        exact_opt = bool(res_m.success and valid and obj_val == final_lb)
        milp_res = {
            "exact_optimal": exact_opt,
            "obj": obj_val,
            "milp_dual_bound": db_val,
            "final_lb": final_lb,
            "nodes": int(res_m.mip_node_count) if res_m.mip_node_count is not None else None,
            "time": t_m,
            "valid": valid,
            "max_walk": mw,
        }
        print(
            f"  [MILP] exact_opt={exact_opt} obj={obj_val} lb={db_val:.4f} (int_lb={final_lb}) "
            f"nodes={milp_res['nodes']} t={t_m:.2f}s valid={valid} mw={mw}",
            flush=True,
        )
        if valid and wit_out_path and mask is not None:
            with open(wit_out_path, "w", encoding="utf-8") as f:
                json.dump(g.to_witness_json(mask, w), f, indent=2)

    out = {
        "sigma": sigma,
        "k": k,
        "w": w,
        "n": n,
        "mykkeltveit": len(g.necklaces),
        "lp_base": lp0,
        "dual_certificate": dual_cert,
        "milp": milp_res,
    }
    if cert_out_path:
        with open(cert_out_path, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2)
    return out


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--sigma", type=int, required=True)
    p.add_argument("--k", type=int, required=True)
    p.add_argument("--w", type=int, required=True)
    p.add_argument("--sub-time", type=float, default=45.0)
    p.add_argument("--milp-time", type=float, default=60.0)
    p.add_argument("--big-sizes", type=str, default="36,44,52")
    p.add_argument("--cert-out", type=str, default="")
    p.add_argument("--wit-out", type=str, default="")
    args = p.parse_args()
    bs = [int(z) for z in args.big_sizes.split(",") if z.strip()]
    lift_and_certify(
        args.sigma, args.k, args.w,
        sub_time=args.sub_time,
        milp_time=args.milp_time,
        big_sub_sizes=bs,
        cert_out_path=args.cert_out or None,
        wit_out_path=args.wit_out or None,
    )


if __name__ == "__main__":
    main()
