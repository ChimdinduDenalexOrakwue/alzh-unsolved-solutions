#!/usr/bin/env python3
"""
Standalone Certificate Verifier for:
  "Machine-Checkable Dual Bounds and Constructive Records for
   DNA Two-Deletion Codes and Universal Hitting Sets"

Depends ONLY on Python 3 standard library for:
  1. DNA two-deletion codebook verification (exact 2-deletion-ball disjointness)
  2. Universal Hitting Set (UHS) witness verification (exact Kahn acyclicity + DAG longest walk)
  3. Exact rational Farkas dual lower-bound verification in pure fractions.Fraction arithmetic,
     combined BY DEFAULT with independent HiGHS MILP infeasibility verification of every
     rhs >= 2 support subgraph (requires numpy + scipy). Passing --arithmetic-only skips
     rhs >= 2 MILP checks and explicitly reports ARITHMETIC_ONLY_PARTIAL (never valid=True
     or ALL CHECKS PASSED when any support cut is skipped).

Usage:
  python3 verify_preprint_certificates.py all [new_certificates_dir] [--cert-dir DIR] [--arithmetic-only]
  python3 verify_preprint_certificates.py deletion_code <witness.json>
  python3 verify_preprint_certificates.py uhs <witness.json>
  python3 verify_preprint_certificates.py farkas <dual_cert.json> [--arithmetic-only]
"""
from __future__ import annotations

import argparse
import glob
import itertools
import json
import math
import os
import sys
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Set, Tuple


EXPECTED_DNA_CERTIFICATES: Tuple[str, ...] = (
    "dna_witness_n5.json",
    "dna_witness_n6.json",
    "dna_witness_n7.json",
    "dna_witness_n8.json",
    "dna_witness_n9.json",
    "dna_witness_n10.json",
)

EXPECTED_UHS_CERTIFICATES: Tuple[str, ...] = (
    "exact_2_9_2.json",
    "exact_4_4_2.json",
    "exact_myk_2_10.json",
    "exact_myk_4_7.json",
    "uhs_4_5_10.json",
    "uhs_4_5_12.json",
    "uhs_4_6_12.json",
    "uhs_4_6_15.json",
    "uhs_4_6_20.json",
    "uhs_4_7_15.json",
)

EXPECTED_FARKAS_CERTIFICATES: Dict[str, Dict[str, object]] = {
    "farkas_2_9_2.json": {
        "support_size": 67,
        "rhs1": 11,
        "rhs_ge2": 56,
        "exact_rational_lb": "285/1",
        "exact_int_lb": 285,
    },
    "farkas_4_4_2.json": {
        "support_size": 177,
        "rhs1": 4,
        "rhs_ge2": 173,
        "exact_rational_lb": "6239/40",
        "exact_int_lb": 156,
    },
}

EXPECTED_TOTAL_SUPPORT_CUTS = 244  # 67 + 177 = 229 HiGHS MILPs + 15 exact graph checks


def verify_deletion_code(path: str) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    n = int(data["n"])
    t = int(data["t"])
    words = [str(w).upper() for w in data["codewords"]]
    if len(words) == 0:
        raise ValueError(f"Empty DNA codebook witness: {path}")
    if len(words) != len(set(words)):
        raise ValueError("Duplicate codewords present")
    alphabet = set("ACGT0123")
    for w in words:
        if len(w) != n or any(ch not in alphabet for ch in w):
            raise ValueError(f"Invalid codeword {w!r} for length n={n}")
    seen: Dict[str, str] = {}
    for w in words:
        for sub_tup in set(itertools.combinations(w, n - t)):
            sub = "".join(sub_tup)
            prev = seen.get(sub)
            if prev is not None and prev != w:
                raise ValueError(f"Collision between {prev} and {w} on subsequence {sub}")
            seen[sub] = w
    return {
        "valid": True,
        "n": n,
        "t": t,
        "codebook_size": len(words),
        "redundancy_quaternary": round(n - math.log(max(1, len(words)), 4), 4),
    }


def verify_uhs(path: str) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    sigma = int(data["sigma"])
    k = int(data["k"])
    w = int(data["w"])
    alphabet = [str(i) for i in range(sigma)] if sigma != 4 else ["A", "C", "G", "T"]
    raw_kmers = [str(x).upper() for x in data["kmers"]]
    if len(raw_kmers) == 0:
        raise ValueError(f"Empty UHS witness: {path}")
    if len(raw_kmers) != len(set(raw_kmers)):
        raise ValueError("Duplicate k-mers in UHS witness")
    if sigma == 4 and all(set(x) <= set("0123") for x in raw_kmers):
        alphabet = ["0", "1", "2", "3"]
    uhs = set(raw_kmers)
    all_kmers = ["".join(p) for p in itertools.product(alphabet, repeat=k)]
    if not uhs.issubset(set(all_kmers)):
        raise ValueError("UHS contains invalid k-mers for alphabet")

    rem = [u for u in all_kmers if u not in uhs]
    rem_set = set(rem)
    adj: Dict[str, List[str]] = {u: [] for u in rem}
    indeg: Dict[str, int] = {u: 0 for u in rem}
    for u in rem:
        suf = u[1:]
        for ch in alphabet:
            v = suf + ch
            if v in rem_set:
                adj[u].append(v)
                indeg[v] += 1

    queue = [u for u in rem if indeg[u] == 0]
    dp = {u: 1 for u in rem}
    visited = 0
    max_walk = 0
    while queue:
        u = queue.pop()
        visited += 1
        if dp[u] > max_walk:
            max_walk = dp[u]
        for v in adj[u]:
            if dp[u] + 1 > dp[v]:
                dp[v] = dp[u] + 1
            indeg[v] -= 1
            if indeg[v] == 0:
                queue.append(v)

    if visited != len(rem):
        raise ValueError("Invalid UHS: complement graph contains a directed cycle")
    if max_walk >= w:
        raise ValueError(f"Invalid UHS: uncovered walk of {max_walk} >= {w} vertices exists")

    return {
        "valid": True,
        "sigma": sigma,
        "k": k,
        "w": w,
        "uhs_size": len(uhs),
        "density_fraction": f"{len(uhs)}/{len(all_kmers)}",
        "max_uncovered_walk": max_walk,
    }


def _check_induced_has_cycle_or_w_walk(sigma: int, k: int, w: int, verts: Sequence[int]) -> bool:
    """Return True iff B(sigma, k)[verts] contains a directed cycle or directed walk of >= w vertices."""
    n = sigma ** k
    mod = n // sigma
    vset = set(verts)
    adj: Dict[int, List[int]] = {u: [] for u in vset}
    indeg: Dict[int, int] = {u: 0 for u in vset}
    for u in vset:
        base = (u % mod) * sigma
        for c in range(sigma):
            v = base + c
            if v in vset:
                if u == v:
                    return True
                adj[u].append(v)
                indeg[v] += 1
    q = [u for u in vset if indeg[u] == 0]
    dp = {u: 1 for u in vset}
    vis = 0
    best = 0
    while q:
        u = q.pop()
        vis += 1
        if dp[u] > best:
            best = dp[u]
        for v in adj[u]:
            if dp[u] + 1 > dp[v]:
                dp[v] = dp[u] + 1
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    return (vis != len(vset)) or (best >= w)


def _check_subgraph_tau_milp(sigma: int, k: int, w: int, verts: Sequence[int], rhs: int) -> bool:
    """Independent HiGHS MILP proof that tau_w(B(sigma, k)[verts]) >= rhs (infeasible at <= rhs - 1)."""
    try:
        import numpy as np
        from scipy import sparse
        from scipy.optimize import Bounds, LinearConstraint, milp
    except ImportError as exc:
        raise RuntimeError(
            "Full Farkas support-cut verification requires numpy and scipy (HiGHS MILP) to verify "
            "rhs >= 2 cuts. Install numpy and scipy, or explicitly pass --arithmetic-only to run a "
            "partial arithmetic-only check."
        ) from exc

    vs = list(verts)
    m = len(vs)
    pos = {u: i for i, u in enumerate(vs)}
    n = sigma ** k
    mod = n // sigma
    edges = []
    self_loops = set()
    for i, u in enumerate(vs):
        base = (u % mod) * sigma
        for c in range(sigma):
            v = base + c
            if v in pos:
                j = pos[v]
                if i == j:
                    self_loops.add(i)
                else:
                    edges.append((i, j))

    # Single-sided DAG-potential formulation (Theorem 3) + budget sum x <= rhs - 1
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

    rows, cols, vals, b_l, b_u = [], [], [], [], []
    r = 0
    for i in range(m):
        rows.extend([r, r]); cols.extend([m + i, i]); vals.extend([1.0, -1.0])
        b_l.append(-np.inf); b_u.append(float(w - 2)); r += 1
    wf = float(w)
    for i, j in edges:
        rows.extend([r, r, r]); cols.extend([m + j, m + i, i]); vals.extend([1.0, -1.0, wf])
        b_l.append(1.0); b_u.append(np.inf); r += 1
    # Budget cutoff sum x_i <= rhs - 1
    for i in range(m):
        rows.append(r); cols.append(i); vals.append(1.0)
    b_l.append(-np.inf); b_u.append(float(rhs - 1)); r += 1

    A = sparse.csc_matrix((vals, (rows, cols)), shape=(r, nvars))
    res = milp(
        c=c_obj,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A, np.array(b_l), np.array(b_u)),
        options={"time_limit": 20.0, "disp": False},
    )
    return int(res.status) == 2  # strict INFEASIBLE


def verify_farkas_dual(path: str, check_milp: bool = True) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    sigma = int(data["sigma"])
    k = int(data["k"])
    w = int(data["w"])
    n = sigma ** k
    dc = data["dual_certificate"]
    support = dc["support"]
    if not isinstance(support, list) or len(support) == 0:
        raise ValueError(f"Empty Farkas dual support (0 support cuts) in {path}")

    load = [Fraction(0)] * n
    dual_sum = Fraction(0)
    rhs1_checked = 0
    rhs_ge2_checked = 0
    rhs_ge2_skipped = 0
    for entry in support:
        verts = [int(u) for u in entry["verts"]]
        rhs = int(entry["rhs"])
        lam = Fraction(entry["weight"])
        if lam < 0:
            raise ValueError("Negative Farkas multiplier")
        if rhs < 1:
            raise ValueError(f"Invalid cut rhs={rhs} (must be >= 1)")
        if not verts:
            raise ValueError("Empty vertex list inside subgraph cut")
        if len(verts) != len(set(verts)):
            raise ValueError("Duplicate vertex inside subgraph cut")
        for u in verts:
            if not (0 <= u < n):
                raise ValueError(f"Vertex {u} out of range [0, {n})")
            load[u] += lam
        dual_sum += lam * rhs
        if rhs == 1:
            if not _check_induced_has_cycle_or_w_walk(sigma, k, w, verts):
                raise ValueError(f"Invalid rhs=1 cut: {verts}")
            rhs1_checked += 1
        elif check_milp:
            if not _check_subgraph_tau_milp(sigma, k, w, verts, rhs):
                raise ValueError(f"HiGHS MILP failed to certify tau_w(H) >= {rhs} for |H|={len(verts)}")
            rhs_ge2_checked += 1
        else:
            rhs_ge2_skipped += 1

    excess = sum(max(Fraction(0), ld - Fraction(1)) for ld in load)
    exact_lb = dual_sum - excess
    lb_str = f"{exact_lb.numerator}/{exact_lb.denominator}"
    int_lb = math.ceil(exact_lb)
    if lb_str != dc["exact_rational_lb_str"] or int_lb != int(dc["exact_int_lb"]):
        raise ValueError(f"Rational bound mismatch: computed {lb_str} (>={int_lb}), file claims {dc['exact_rational_lb_str']} (>={dc['exact_int_lb']})")

    cuts_verified = rhs1_checked + rhs_ge2_checked
    fully_verified = len(support) > 0 and rhs_ge2_skipped == 0 and cuts_verified == len(support)
    if check_milp and not fully_verified:
        raise ValueError(
            f"Incomplete support-cut verification in {path}: verified {cuts_verified}/{len(support)} "
            f"(skipped={rhs_ge2_skipped})"
        )

    return {
        "valid": fully_verified,
        "status": "FULL_VERIFIED" if fully_verified else "ARITHMETIC_ONLY_PARTIAL",
        "arithmetic_valid": True,
        "sigma": sigma,
        "k": k,
        "w": w,
        "support_size": len(support),
        "support_cuts_verified": f"{cuts_verified}/{len(support)}",
        "exact_rational_lb": lb_str,
        "exact_int_lb": int_lb,
        "rhs1_verified": rhs1_checked,
        "rhs_ge2_milp_verified": rhs_ge2_checked,
        "rhs_ge2_skipped": rhs_ge2_skipped,
    }


def verify_all_bundled(cert_dir: str, check_milp: bool = True) -> None:
    if not os.path.isdir(cert_dir):
        raise FileNotFoundError(
            f"missing required certificate directory: {cert_dir}. "
            "Pass --cert-dir <dir> pointing to new_certificates/ containing all 18 bundled JSON certificates."
        )

    required_files = (
        list(EXPECTED_DNA_CERTIFICATES)
        + list(EXPECTED_UHS_CERTIFICATES)
        + sorted(EXPECTED_FARKAS_CERTIFICATES.keys())
    )
    missing = [name for name in required_files if not os.path.isfile(os.path.join(cert_dir, name))]
    if missing:
        raise RuntimeError(
            f"missing required certificate files in {cert_dir} "
            f"({len(missing)}/{len(required_files)} missing): {', '.join(missing)}"
        )

    print(f"=== Verifying Bundled Certificates in {cert_dir} ===")
    uhs_paths = sorted(
        set(glob.glob(os.path.join(cert_dir, "uhs_*.json")) + glob.glob(os.path.join(cert_dir, "exact_*.json")))
    )
    n_uhs = 0
    for p in uhs_paths:
        res = verify_uhs(p)
        if not res.get("valid"):
            raise ValueError(f"UHS verification did not return valid=True for {p}")
        n_uhs += 1
        print(f"  [PASS UHS]    {os.path.basename(p):24s} ({res['sigma']},{res['k']},{res['w']:>3d}) |U|={res['uhs_size']:>4d} ({res['density_fraction']:>10s}) mw={res['max_uncovered_walk']}")

    dna_paths = sorted(glob.glob(os.path.join(cert_dir, "dna_witness_*.json")))
    n_dna = 0
    for p in dna_paths:
        res = verify_deletion_code(p)
        if not res.get("valid"):
            raise ValueError(f"DNA codebook verification did not return valid=True for {p}")
        n_dna += 1
        print(f"  [PASS DNA]    {os.path.basename(p):24s} n={res['n']} t={res['t']} |C|={res['codebook_size']:>4d} red={res['redundancy_quaternary']:.4f}")

    farkas_paths = sorted(glob.glob(os.path.join(cert_dir, "farkas_*.json")))
    n_dual = 0
    total_cuts = 0
    total_rhs1 = 0
    total_milp = 0
    total_verified = 0
    total_skipped = 0
    seen_farkas: Set[str] = set()
    for p in farkas_paths:
        base = os.path.basename(p)
        res = verify_farkas_dual(p, check_milp=check_milp)
        seen_farkas.add(base)
        if base in EXPECTED_FARKAS_CERTIFICATES:
            spec = EXPECTED_FARKAS_CERTIFICATES[base]
            if res["support_size"] != spec["support_size"]:
                raise ValueError(f"{base}: expected {spec['support_size']} support cuts, got {res['support_size']}")
            if res["exact_rational_lb"] != spec["exact_rational_lb"] or res["exact_int_lb"] != spec["exact_int_lb"]:
                raise ValueError(
                    f"{base}: expected LB {spec['exact_rational_lb']} (int>={spec['exact_int_lb']}), "
                    f"got {res['exact_rational_lb']} (int>={res['exact_int_lb']})"
                )
            if res["rhs1_verified"] != spec["rhs1"]:
                raise ValueError(f"{base}: expected {spec['rhs1']} rhs=1 graph checks, got {res['rhs1_verified']}")
            if check_milp and (res["rhs_ge2_milp_verified"] != spec["rhs_ge2"] or not res["valid"]):
                raise ValueError(
                    f"{base}: expected {spec['rhs_ge2']} rhs>=2 HiGHS MILP checks, "
                    f"got {res['rhs_ge2_milp_verified']} (valid={res['valid']})"
                )
        n_dual += 1
        total_cuts += res["support_size"]
        total_rhs1 += res["rhs1_verified"]
        total_milp += res["rhs_ge2_milp_verified"]
        total_verified += res["rhs1_verified"] + res["rhs_ge2_milp_verified"]
        total_skipped += res["rhs_ge2_skipped"]
        tag = "PASS FARKAS" if res["valid"] else "PARTIAL FARKAS"
        print(
            f"  [{tag:14s}] {base:24s} ({res['sigma']},{res['k']},{res['w']:>3d}) "
            f"LB={res['exact_rational_lb']} (int>={res['exact_int_lb']}, cuts={res['support_cuts_verified']}, "
            f"rhs1={res['rhs1_verified']}, rhs>=2_milp={res['rhs_ge2_milp_verified']}, skipped={res['rhs_ge2_skipped']})"
        )

    if n_dna < len(EXPECTED_DNA_CERTIFICATES):
        raise RuntimeError(f"verified only {n_dna} DNA codebooks (expected >= {len(EXPECTED_DNA_CERTIFICATES)})")
    if n_uhs < len(EXPECTED_UHS_CERTIFICATES):
        raise RuntimeError(f"verified only {n_uhs} UHS witnesses (expected >= {len(EXPECTED_UHS_CERTIFICATES)})")
    if n_dual < len(EXPECTED_FARKAS_CERTIFICATES) or not set(EXPECTED_FARKAS_CERTIFICATES).issubset(seen_farkas):
        raise RuntimeError(f"verified only {n_dual} Farkas duals (expected {sorted(EXPECTED_FARKAS_CERTIFICATES)})")
    if total_cuts < EXPECTED_TOTAL_SUPPORT_CUTS:
        raise RuntimeError(
            f"verified only {total_cuts} total support cuts (expected >= {EXPECTED_TOTAL_SUPPORT_CUTS})"
        )

    if total_skipped > 0:
        if check_milp:
            raise RuntimeError(f"unexpected skipped support cuts ({total_skipped}) while full MILP checking was enabled")
        print(
            f"PARTIAL CHECKS PASSED (support cuts skipped: {total_verified}/{total_cuts} verified, "
            f"{total_skipped} rhs>=2 cuts skipped; omit --arithmetic-only for full MILP verification)."
        )
    else:
        if total_verified != total_cuts or total_verified < EXPECTED_TOTAL_SUPPORT_CUTS:
            raise RuntimeError(
                f"incomplete support-cut verification: {total_verified}/{total_cuts} "
                f"(expected >= {EXPECTED_TOTAL_SUPPORT_CUTS})"
            )
        print(
            f"ALL CHECKS PASSED: {n_dna} DNA codebooks, {n_uhs} UHS witnesses, {n_dual} exact rational Farkas duals "
            f"(all {total_verified}/{total_cuts} support cuts verified: {total_milp} HiGHS MILPs + {total_rhs1} exact graph checks)."
        )


def main() -> None:
    ap = argparse.ArgumentParser(description="Standalone verifier for combinatorial certificates.")
    ap.add_argument("mode", nargs="?", default="all", choices=["all", "deletion_code", "uhs", "farkas"])
    ap.add_argument("path", nargs="?", default="")
    ap.add_argument(
        "--cert-dir",
        default="",
        help="Directory containing bundled new_certificates JSON files (for mode='all').",
    )
    ap.add_argument(
        "--check-milp",
        action="store_true",
        default=True,
        help="Verify every rhs>=2 support subgraph cut with HiGHS MILP (enabled by default).",
    )
    ap.add_argument(
        "--arithmetic-only",
        action="store_true",
        help="Skip HiGHS MILP checks on rhs>=2 cuts and report ARITHMETIC_ONLY_PARTIAL instead of full validity.",
    )
    args = ap.parse_args()
    check_milp = not args.arithmetic_only

    try:
        if args.mode == "all":
            if args.cert_dir and args.path and os.path.abspath(args.cert_dir) != os.path.abspath(args.path):
                raise ValueError(
                    f"conflicting certificate directories specified: positional '{args.path}' vs --cert-dir '{args.cert_dir}'"
                )
            default_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "new_certificates")
            target_dir = args.cert_dir or args.path or default_dir
            verify_all_bundled(target_dir, check_milp=check_milp)
        elif args.mode == "deletion_code":
            if not args.path:
                raise ValueError("mode 'deletion_code' requires a JSON witness path")
            print(json.dumps(verify_deletion_code(args.path), indent=2))
        elif args.mode == "uhs":
            if not args.path:
                raise ValueError("mode 'uhs' requires a JSON witness path")
            print(json.dumps(verify_uhs(args.path), indent=2))
        elif args.mode == "farkas":
            if not args.path:
                raise ValueError("mode 'farkas' requires a JSON certificate path")
            print(json.dumps(verify_farkas_dual(args.path, check_milp=check_milp), indent=2))
    except (FileNotFoundError, ValueError, RuntimeError, KeyError, json.JSONDecodeError) as exc:
        msg = str(exc)
        if not msg.startswith("FAIL:"):
            msg = f"FAIL: {msg}"
        print(msg, file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
