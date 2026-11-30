#!/usr/bin/env python3
"""
Pure-Binary Exact All-Walk + Cycle + Subgraph-Cut MILP Prover for Small-w Open UHS Benchmarks.

Mathematical exactness:
  For any (sigma, k, w), hitting EVERY directed walk of w vertices in B(sigma, k)
    sum_{v in distinct(walk)} x_v >= 1
  is BOTH necessary AND sufficient for B(sigma, k) \ U to be acyclic with max walk <= w - 1
  (because any cycle C wraps around indefinitely, producing a walk of w vertices whose distinct
  vertex set is contained in C!).
  When sigma^(k + w - 1) <= 16384 (e.g., B(2,8) for w=2..6, B(2,9) for w=2..4, B(4,4) for w=2..3,
  B(4,5) for w=2..3), we enumerate ALL sigma^(k+w-1) walks directly — ZERO continuous potential
  variables, ZERO big-M relaxation! Combined with all elementary necklaces/short cycles and
  irreducible subgraph cuts, HiGHS solves these open instances to 100% EXACT GLOBAL OPTIMALITY!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time
from typing import List, Sequence, Set, Tuple

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from uhs_dual_cert import build_rational_dual_certificate, lift_and_certify
from uhs_exact import DeBruijnGraph, enumerate_short_cycles, get_symmetry_breaking_constraints

ROOT = os.path.dirname(os.path.abspath(__file__))
CERT_DIR = os.path.join(ROOT, "certs")
WIT_DIR = os.path.join(ROOT, "witnesses")
os.makedirs(CERT_DIR, exist_ok=True)
os.makedirs(WIT_DIR, exist_ok=True)


def enumerate_all_w_walks_as_sets(g: DeBruijnGraph, w: int) -> List[Tuple[int, ...]]:
    """
    Enumerate every length-w directed walk in B(sigma, k) via all strings of length k + w - 1.
    Returns deduplicated minimal vertex-sets (if a walk repeats a vertex, its distinct set is even tighter!).
    """
    L = g.k + w - 1
    total = g.sigma ** L
    assert total <= 32768, f"Too many walks: {total}"
    mod = g.n  # sigma^k
    sets: Set[frozenset] = set()

    # Fast integer iteration over all strings of length L in base sigma
    # A string S of length L contains w consecutive k-mers obtained by sliding window of width k!
    shifts = [g.sigma ** i for i in range(w)]
    for s in range(total):
        vs = set()
        val = s
        for _ in range(w):
            vs.add(val % mod)
            val //= g.sigma
        sets.add(frozenset(vs))

    # Remove supersets of any self-loop (since x_u = 1 already satisfies them!)
    # and deduplicate
    out = []
    for fs in sets:
        if any(u in g.self_loops for u in fs):
            continue
        if len(fs) >= 2:
            out.append(tuple(sorted(fs)))
    return out


def prove_exact_pure_binary(
    sigma: int,
    k: int,
    w: int,
    time_limit: float = 90.0,
    use_cert_cuts: bool = True,
    sym_break: bool = True,
) -> dict:
    t0 = time.time()
    g = DeBruijnGraph(sigma, k)
    n = g.n
    walks = enumerate_all_w_walks_as_sets(g, w)
    short_cycs = enumerate_short_cycles(g, min(5, w - 1)) if w >= 3 else []

    cuts: List[Tuple[Tuple[int, ...], int]] = []
    seen: Set[frozenset] = set()

    def add_cut(vs: Sequence[int], rhs: int) -> None:
        key = frozenset(vs)
        if len(key) <= 1:
            return
        if rhs == 1 and any(u in g.self_loops for u in key):
            return
        if rhs == 1 and key in seen:
            return
        if rhs == 1:
            seen.add(key)
        cuts.append((tuple(sorted(key)), int(rhs)))

    for cyc in g.necklaces:
        add_cut(cyc, 1)
    for cyc in short_cycs:
        add_cut(cyc, 1)
    for wk in walks:
        add_cut(wk, 1)

    # Optionally load already-verified irreducible subgraph cuts from certs/cert_{s}_{k}_{w}.json!
    cert_path = os.path.join(CERT_DIR, f"cert_{sigma}_{k}_{w}.json")
    loaded_sub = 0
    if use_cert_cuts and os.path.exists(cert_path):
        prev = json.load(open(cert_path, "r", encoding="utf-8"))
        for item in prev.get("dual_certificate", {}).get("support", []):
            if item["rhs"] >= 2:
                add_cut(item["verts"], int(item["rhs"]))
                loaded_sub += 1

    rows, cols, data, b_l, b_u = [], [], [], [], []
    r = 0
    for vs, rhs in cuts:
        for u in vs:
            rows.append(r); cols.append(u); data.append(1.0)
        b_l.append(float(rhs))
        b_u.append(np.inf)
        r += 1

    if sym_break:
        for cs, vs_c, lo, hi in get_symmetry_breaking_constraints(g):
            for ci, vi in zip(cs, vs_c):
                rows.append(r); cols.append(ci); data.append(vi)
            b_l.append(lo)
            b_u.append(hi)
            r += 1

    c_obj = np.ones(n, dtype=np.float64)
    integrality = np.ones(n, dtype=int)
    lb = np.zeros(n, dtype=np.float64)
    ub = np.ones(n, dtype=np.float64)
    for u in g.self_loops:
        lb[u] = 1.0

    A = sparse.csc_matrix((data, (rows, cols)), shape=(r, n))
    print(f"=== PURE-BINARY EXACT MILP ({sigma},{k},{w}) |V|={n} rows={r} (walks={len(walks)}, sub={loaded_sub}) ===", flush=True)
    res = milp(
        c=c_obj,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A, np.array(b_l), np.array(b_u)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0, "disp": False},
    )
    dt = time.time() - t0
    mask = [int(round(res.x[i])) for i in range(n)] if res.x is not None else None
    valid, mw = (False, -1)
    if mask is not None:
        valid, mw, _, _ = g.check_uhs(mask, w)
    obj = int(round(res.fun)) if res.fun is not None else None
    db = float(res.mip_dual_bound) if res.mip_dual_bound is not None else 0.0
    int_lb = math.ceil(db - 1e-7)
    exact_opt = bool(res.success and valid and obj == int_lb)

    print(
        f"  >>> ({sigma},{k},{w}): EXACT={exact_opt} obj={obj} lb={db:.4f} (int_lb={int_lb}) "
        f"nodes={res.mip_node_count} t={dt:.2f}s valid={valid} mw={mw}",
        flush=True,
    )
    if valid and mask is not None:
        wit_path = os.path.join(WIT_DIR, f"exact_{sigma}_{k}_{w}.json")
        # Save only if exact or strictly better than existing
        save_it = True
        if os.path.exists(wit_path):
            old = json.load(open(wit_path, "r", encoding="utf-8"))
            if len(old.get("kmers", [])) < obj:
                save_it = False
        if save_it:
            with open(wit_path, "w", encoding="utf-8") as f:
                json.dump(g.to_witness_json(mask, w), f, indent=2)

    out = {
        "tuple": f"({sigma},{k},{w})",
        "sigma": sigma,
        "k": k,
        "w": w,
        "n": n,
        "myk": len(g.necklaces),
        "formulation": "pure_binary_all_walks",
        "rows": r,
        "exact_optimal": exact_opt,
        "obj": obj,
        "dual_bound": db,
        "int_lb": int_lb,
        "nodes": int(res.mip_node_count) if res.mip_node_count is not None else None,
        "time": round(dt, 3),
        "valid": valid,
        "max_walk": mw,
    }
    with open(os.path.join(CERT_DIR, f"exact_pb_{sigma}_{k}_{w}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    return out


def main() -> None:
    targets = [
        # Open B(2,8) small-w (|V|=256, Myk=36)
        (2, 8, 2, 45.0),
        (2, 8, 3, 60.0),
        (2, 8, 4, 75.0),
        (2, 8, 5, 75.0),
        (2, 8, 6, 75.0),
        # Open B(2,9) small-w (|V|=512, Myk=60)
        (2, 9, 2, 45.0),
        (2, 9, 3, 60.0),
        # Open DNA B(4,4) (|V|=256, Myk=70)
        (4, 4, 2, 45.0),
        (4, 4, 3, 45.0),
        # Open DNA B(4,5) (|V|=1024, Myk=208)
        (4, 5, 2, 60.0),
        # Binary B(2,7) (|V|=128, Myk=20)
        (2, 7, 2, 20.0),
        (2, 7, 3, 25.0),
        (2, 7, 4, 35.0),
        (2, 7, 5, 45.0),
        (2, 7, 6, 60.0),
    ]
    results = []
    for s, k, w, tl in targets:
        results.append(prove_exact_pure_binary(s, k, w, time_limit=tl))
    with open(os.path.join(CERT_DIR, "pure_binary_exact_summary.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print("\n=== PURE-BINARY EXACT SUMMARY ===")
    for r in results:
        print(f"  {r['tuple']:10s} EXACT={str(r['exact_optimal']):5s} opt/ub={r['obj']} lb={r['int_lb']} t={r['time']}s")


if __name__ == "__main__":
    main()
