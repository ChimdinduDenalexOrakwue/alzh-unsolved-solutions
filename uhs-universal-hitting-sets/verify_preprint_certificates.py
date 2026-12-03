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

Every canonical preprint certificate filename (18/18) is strictly bound via
EXPECTED_CERTIFICATE_SPECS to its exact mathematical instance, word/k-mer length,
and expected witness cardinality or dual bound/support structure.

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


EXPECTED_CERTIFICATE_SPECS: Dict[str, Dict[str, object]] = {
    # 6 DNA two-deletion codebook witnesses (q=4, t=2)
    "dna_witness_n5.json": {
        "kind": "deletion_code",
        "q": 4,
        "n": 5,
        "t": 2,
        "word_length": 5,
        "codebook_size": 12,
    },
    "dna_witness_n6.json": {
        "kind": "deletion_code",
        "q": 4,
        "n": 6,
        "t": 2,
        "word_length": 6,
        "codebook_size": 28,
    },
    "dna_witness_n7.json": {
        "kind": "deletion_code",
        "q": 4,
        "n": 7,
        "t": 2,
        "word_length": 7,
        "codebook_size": 64,
    },
    "dna_witness_n8.json": {
        "kind": "deletion_code",
        "q": 4,
        "n": 8,
        "t": 2,
        "word_length": 8,
        "codebook_size": 162,
    },
    "dna_witness_n9.json": {
        "kind": "deletion_code",
        "q": 4,
        "n": 9,
        "t": 2,
        "word_length": 9,
        "codebook_size": 436,
    },
    "dna_witness_n10.json": {
        "kind": "deletion_code",
        "q": 4,
        "n": 10,
        "t": 2,
        "word_length": 10,
        "codebook_size": 1148,
    },
    # 10 Universal Hitting Set witnesses (exact optima, Mykkeltveit families, DNA records)
    "exact_2_9_2.json": {
        "kind": "uhs",
        "sigma": 2,
        "k": 9,
        "w": 2,
        "uhs_size": 286,
    },
    "exact_4_4_2.json": {
        "kind": "uhs",
        "sigma": 4,
        "k": 4,
        "w": 2,
        "uhs_size": 159,
    },
    "exact_myk_2_10.json": {
        "kind": "uhs",
        "sigma": 2,
        "k": 10,
        "w": 56,
        "uhs_size": 108,
    },
    "exact_myk_4_7.json": {
        "kind": "uhs",
        "sigma": 4,
        "k": 7,
        "w": 101,
        "uhs_size": 2344,
    },
    "uhs_4_5_10.json": {
        "kind": "uhs",
        "sigma": 4,
        "k": 5,
        "w": 10,
        "uhs_size": 271,
    },
    "uhs_4_5_12.json": {
        "kind": "uhs",
        "sigma": 4,
        "k": 5,
        "w": 12,
        "uhs_size": 251,
    },
    "uhs_4_6_12.json": {
        "kind": "uhs",
        "sigma": 4,
        "k": 6,
        "w": 12,
        "uhs_size": 937,
    },
    "uhs_4_6_15.json": {
        "kind": "uhs",
        "sigma": 4,
        "k": 6,
        "w": 15,
        "uhs_size": 859,
    },
    "uhs_4_6_20.json": {
        "kind": "uhs",
        "sigma": 4,
        "k": 6,
        "w": 20,
        "uhs_size": 795,
    },
    "uhs_4_7_15.json": {
        "kind": "uhs",
        "sigma": 4,
        "k": 7,
        "w": 15,
        "uhs_size": 3210,
    },
    # 2 Exact rational Farkas dual lower-bound certificates
    "farkas_2_9_2.json": {
        "kind": "farkas",
        "sigma": 2,
        "k": 9,
        "w": 2,
        "support_size": 67,
        "rhs1": 11,
        "rhs_ge2": 56,
        "exact_rational_lb": "285/1",
        "exact_int_lb": 285,
    },
    "farkas_4_4_2.json": {
        "kind": "farkas",
        "sigma": 4,
        "k": 4,
        "w": 2,
        "support_size": 177,
        "rhs1": 4,
        "rhs_ge2": 173,
        "exact_rational_lb": "6239/40",
        "exact_int_lb": 156,
    },
}

EXPECTED_DNA_CERTIFICATES: Tuple[str, ...] = tuple(
    name for name, spec in EXPECTED_CERTIFICATE_SPECS.items() if spec["kind"] == "deletion_code"
)

EXPECTED_UHS_CERTIFICATES: Tuple[str, ...] = tuple(
    name for name, spec in EXPECTED_CERTIFICATE_SPECS.items() if spec["kind"] == "uhs"
)

EXPECTED_FARKAS_CERTIFICATES: Dict[str, Dict[str, object]] = {
    name: spec for name, spec in EXPECTED_CERTIFICATE_SPECS.items() if spec["kind"] == "farkas"
}

EXPECTED_TOTAL_SUPPORT_CUTS = 244  # 67 + 177 = 229 HiGHS MILPs + 15 exact graph checks


def _require_int(value: object, name: str, *, min_value: Optional[int] = None) -> int:
    if not isinstance(value, int) or isinstance(value, bool):
        raise ValueError(f"Expected strict int for {name}, got {type(value).__name__} ({value!r})")
    if min_value is not None and value < min_value:
        raise ValueError(f"Expected {name} >= {min_value}, got {value}")
    return value


def _require_dict(value: object, name: str) -> dict:
    if not isinstance(value, dict):
        raise ValueError(f"Expected JSON object for {name}, got {type(value).__name__}")
    return value


def _require_str(value: object, name: str) -> str:
    if not isinstance(value, str):
        raise ValueError(f"Expected str for {name}, got {type(value).__name__} ({value!r})")
    return value


def _validate_against_canonical_spec(
    path: str,
    actual_kind: str,
    res: dict,
    *,
    check_milp: bool = True,
) -> None:
    base = os.path.basename(path)
    spec = EXPECTED_CERTIFICATE_SPECS.get(base)
    if spec is None:
        return
    if spec["kind"] != actual_kind:
        raise ValueError(
            f"{base}: canonical spec expects kind={spec['kind']!r}, got {actual_kind!r}"
        )

    mismatches: List[str] = []
    if actual_kind == "deletion_code":
        for field in ("q", "n", "t", "word_length", "codebook_size"):
            if res.get(field) != spec[field]:
                mismatches.append(f"{field}: expected {spec[field]!r}, got {res.get(field)!r}")
    elif actual_kind == "uhs":
        for field in ("sigma", "k", "w", "uhs_size"):
            if res.get(field) != spec[field]:
                mismatches.append(f"{field}: expected {spec[field]!r}, got {res.get(field)!r}")
        if res.get("kmer_length") != spec["k"]:
            mismatches.append(f"kmer_length: expected {spec['k']!r}, got {res.get('kmer_length')!r}")
    elif actual_kind == "farkas":
        for field in ("sigma", "k", "w", "support_size", "exact_rational_lb", "exact_int_lb"):
            if res.get(field) != spec[field]:
                mismatches.append(f"{field}: expected {spec[field]!r}, got {res.get(field)!r}")
        if res.get("rhs1_verified") != spec["rhs1"]:
            mismatches.append(
                f"rhs1_verified: expected {spec['rhs1']!r}, got {res.get('rhs1_verified')!r}"
            )
        if check_milp:
            if res.get("rhs_ge2_milp_verified") != spec["rhs_ge2"]:
                mismatches.append(
                    f"rhs_ge2_milp_verified: expected {spec['rhs_ge2']!r}, "
                    f"got {res.get('rhs_ge2_milp_verified')!r}"
                )
            if res.get("rhs_ge2_skipped") != 0:
                mismatches.append(
                    f"rhs_ge2_skipped: expected 0, got {res.get('rhs_ge2_skipped')!r}"
                )
            if res.get("valid") is not True:
                mismatches.append(f"valid: expected True, got {res.get('valid')!r}")
        else:
            if res.get("rhs_ge2_skipped") != spec["rhs_ge2"]:
                mismatches.append(
                    f"rhs_ge2_skipped: expected {spec['rhs_ge2']!r}, "
                    f"got {res.get('rhs_ge2_skipped')!r}"
                )
    else:
        raise ValueError(f"Unknown certificate kind {actual_kind!r} for {base}")

    if mismatches:
        raise ValueError(f"{base}: canonical certificate spec mismatch ({'; '.join(mismatches)})")


def verify_deletion_code(path: str, *, enforce_canonical_spec: bool = True) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        data = _require_dict(json.load(fh), path)
    n = _require_int(data["n"], "n", min_value=1)
    t = _require_int(data["t"], "t", min_value=1)
    if t >= n:
        raise ValueError(f"Invalid deletion parameters: t={t} must be < n={n}")
    q: Optional[int] = None
    if "q" in data:
        q = _require_int(data["q"], "q", min_value=2)
        if q != 4:
            raise ValueError(f"Unsupported alphabet size q={q} for DNA deletion code (expected q=4)")

    raw_words = data["codewords"]
    if not isinstance(raw_words, list):
        raise ValueError(f"Expected list for codewords in {path}, got {type(raw_words).__name__}")
    words: List[str] = []
    for idx, w in enumerate(raw_words):
        words.append(_require_str(w, f"codewords[{idx}]").upper())

    if len(words) == 0:
        raise ValueError(f"Empty DNA codebook witness: {path}")
    if "size" in data:
        declared_size = _require_int(data["size"], "size", min_value=1)
        if declared_size != len(words):
            raise ValueError(
                f"Codebook size metadata mismatch in {path}: size={declared_size} vs len(codewords)={len(words)}"
            )
    if len(words) != len(set(words)):
        raise ValueError("Duplicate codewords present")

    acgt = set("ACGT")
    digits = set("0123")
    all_chars = set("".join(words))
    if all_chars <= acgt:
        alphabet = acgt
    elif all_chars <= digits:
        alphabet = digits
    else:
        raise ValueError(
            f"Codewords in {path} must use a single quaternary alphabet (ACGT or 0123), got chars {sorted(all_chars)}"
        )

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

    res = {
        "valid": True,
        "q": q,
        "n": n,
        "t": t,
        "word_length": n,
        "codebook_size": len(words),
        "redundancy_quaternary": round(n - math.log(max(1, len(words)), 4), 4),
    }
    if enforce_canonical_spec:
        _validate_against_canonical_spec(path, "deletion_code", res)
    return res


def verify_uhs(path: str, *, enforce_canonical_spec: bool = True) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        data = _require_dict(json.load(fh), path)
    sigma = _require_int(data["sigma"], "sigma", min_value=2)
    k = _require_int(data["k"], "k", min_value=1)
    w = _require_int(data["w"], "w", min_value=1)

    raw_list = data["kmers"]
    if not isinstance(raw_list, list):
        raise ValueError(f"Expected list for kmers in {path}, got {type(raw_list).__name__}")
    raw_kmers: List[str] = []
    for idx, x in enumerate(raw_list):
        raw_kmers.append(_require_str(x, f"kmers[{idx}]").upper())

    if len(raw_kmers) == 0:
        raise ValueError(f"Empty UHS witness: {path}")
    if "size" in data:
        declared_size = _require_int(data["size"], "size", min_value=1)
        if declared_size != len(raw_kmers):
            raise ValueError(
                f"UHS size metadata mismatch in {path}: size={declared_size} vs len(kmers)={len(raw_kmers)}"
            )
    if len(raw_kmers) != len(set(raw_kmers)):
        raise ValueError("Duplicate k-mers in UHS witness")

    if sigma == 4:
        all_chars = set("".join(raw_kmers))
        if all_chars <= set("ACGT"):
            alphabet = ["A", "C", "G", "T"]
        elif all_chars <= set("0123"):
            alphabet = ["0", "1", "2", "3"]
        else:
            raise ValueError(
                f"UHS k-mers in {path} for sigma=4 must use a single alphabet (ACGT or 0123), got chars {sorted(all_chars)}"
            )
    else:
        if sigma > 10:
            raise ValueError(f"Unsupported UHS alphabet size sigma={sigma} (max 10 single-digit symbols)")
        alphabet = [str(i) for i in range(sigma)]

    alpha_set = set(alphabet)
    for x in raw_kmers:
        if len(x) != k or any(ch not in alpha_set for ch in x):
            raise ValueError(f"Invalid k-mer {x!r} for sigma={sigma}, k={k}")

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

    res = {
        "valid": True,
        "sigma": sigma,
        "k": k,
        "w": w,
        "kmer_length": k,
        "uhs_size": len(uhs),
        "density_fraction": f"{len(uhs)}/{len(all_kmers)}",
        "max_uncovered_walk": max_walk,
    }
    if enforce_canonical_spec:
        _validate_against_canonical_spec(path, "uhs", res)
    return res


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
    vs = list(verts)
    if w == 1:
        return len(vs) >= rhs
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


def verify_farkas_dual(
    path: str,
    check_milp: bool = True,
    *,
    enforce_canonical_spec: bool = True,
) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        data = _require_dict(json.load(fh), path)
    sigma = _require_int(data["sigma"], "sigma", min_value=2)
    k = _require_int(data["k"], "k", min_value=1)
    w = _require_int(data["w"], "w", min_value=1)
    n = sigma ** k
    if "n" in data:
        declared_n = _require_int(data["n"], "n", min_value=1)
        if declared_n != n:
            raise ValueError(f"Vertex count mismatch in {path}: n={declared_n} vs sigma**k={n}")

    dc = _require_dict(data["dual_certificate"], "dual_certificate")
    support = dc["support"]
    if not isinstance(support, list) or len(support) == 0:
        raise ValueError(f"Empty Farkas dual support (0 support cuts) in {path}")
    if "support_size" in dc:
        declared_support_size = _require_int(dc["support_size"], "dual_certificate.support_size", min_value=1)
        if declared_support_size != len(support):
            raise ValueError(
                f"Support size mismatch in {path}: support_size={declared_support_size} vs len(support)={len(support)}"
            )

    load = [Fraction(0)] * n
    dual_sum = Fraction(0)
    rhs1_checked = 0
    rhs_ge2_checked = 0
    rhs_ge2_skipped = 0
    for idx, entry in enumerate(support):
        entry_dict = _require_dict(entry, f"dual_certificate.support[{idx}]")
        raw_verts = entry_dict["verts"]
        if not isinstance(raw_verts, list):
            raise ValueError(
                f"Expected list for support[{idx}].verts in {path}, got {type(raw_verts).__name__}"
            )
        verts = [
            _require_int(u, f"support[{idx}].verts[{j}]", min_value=0)
            for j, u in enumerate(raw_verts)
        ]
        rhs = _require_int(entry_dict["rhs"], f"support[{idx}].rhs", min_value=1)
        raw_weight = entry_dict["weight"]
        if isinstance(raw_weight, bool) or not isinstance(raw_weight, (str, int)):
            raise ValueError(
                f"Expected exact rational str or strict int for support[{idx}].weight, "
                f"got {type(raw_weight).__name__} ({raw_weight!r})"
            )
        lam = Fraction(raw_weight)
        if lam <= 0:
            raise ValueError(f"Non-positive Farkas multiplier {lam} at support[{idx}]")
        if not verts:
            raise ValueError(f"Empty vertex list inside subgraph cut at support[{idx}]")
        if len(verts) != len(set(verts)):
            raise ValueError(f"Duplicate vertex inside subgraph cut at support[{idx}]")
        for u in verts:
            if not (0 <= u < n):
                raise ValueError(f"Vertex {u} out of range [0, {n}) at support[{idx}]")
            load[u] += lam
        dual_sum += lam * rhs
        if rhs == 1:
            if not _check_induced_has_cycle_or_w_walk(sigma, k, w, verts):
                raise ValueError(f"Invalid rhs=1 cut at support[{idx}]: {verts}")
            rhs1_checked += 1
        elif check_milp:
            if not _check_subgraph_tau_milp(sigma, k, w, verts, rhs):
                raise ValueError(
                    f"HiGHS MILP failed to certify tau_w(H) >= {rhs} for |H|={len(verts)} at support[{idx}]"
                )
            rhs_ge2_checked += 1
        else:
            rhs_ge2_skipped += 1

    excess = sum(max(Fraction(0), ld - Fraction(1)) for ld in load)
    exact_lb = dual_sum - excess
    lb_str = f"{exact_lb.numerator}/{exact_lb.denominator}"
    int_lb = math.ceil(exact_lb)
    claimed_lb_str = _require_str(dc["exact_rational_lb_str"], "dual_certificate.exact_rational_lb_str")
    claimed_int_lb = _require_int(dc["exact_int_lb"], "dual_certificate.exact_int_lb")
    if lb_str != claimed_lb_str or int_lb != claimed_int_lb:
        raise ValueError(
            f"Rational bound mismatch: computed {lb_str} (>={int_lb}), "
            f"file claims {claimed_lb_str} (>={claimed_int_lb})"
        )

    cuts_verified = rhs1_checked + rhs_ge2_checked
    fully_verified = len(support) > 0 and rhs_ge2_skipped == 0 and cuts_verified == len(support)
    if check_milp and not fully_verified:
        raise ValueError(
            f"Incomplete support-cut verification in {path}: verified {cuts_verified}/{len(support)} "
            f"(skipped={rhs_ge2_skipped})"
        )

    res = {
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
    if enforce_canonical_spec:
        _validate_against_canonical_spec(path, "farkas", res, check_milp=check_milp)
    return res


def verify_all_bundled(cert_dir: str, check_milp: bool = True) -> None:
    if not os.path.isdir(cert_dir):
        raise FileNotFoundError(
            f"missing required certificate directory: {cert_dir}. "
            "Pass --cert-dir <dir> pointing to new_certificates/ containing all 18 bundled JSON certificates."
        )

    required_files = sorted(EXPECTED_CERTIFICATE_SPECS.keys())
    missing = [name for name in required_files if not os.path.isfile(os.path.join(cert_dir, name))]
    if missing:
        raise RuntimeError(
            f"missing required certificate files in {cert_dir} "
            f"({len(missing)}/{len(required_files)} missing): {', '.join(missing)}"
        )

    print(f"=== Verifying Bundled Certificates in {cert_dir} ===")
    uhs_paths = sorted(
        set(
            [os.path.join(cert_dir, name) for name in EXPECTED_UHS_CERTIFICATES]
            + glob.glob(os.path.join(cert_dir, "uhs_*.json"))
            + glob.glob(os.path.join(cert_dir, "exact_*.json"))
        )
    )
    n_uhs = 0
    seen_uhs: Set[str] = set()
    for p in uhs_paths:
        base = os.path.basename(p)
        res = verify_uhs(p, enforce_canonical_spec=True)
        if res.get("valid") is not True:
            raise ValueError(f"UHS verification did not return valid=True for {p}")
        _validate_against_canonical_spec(p, "uhs", res)
        seen_uhs.add(base)
        n_uhs += 1
        print(
            f"  [PASS UHS]    {base:24s} ({res['sigma']},{res['k']},{res['w']:>3d}) "
            f"|U|={res['uhs_size']:>4d} ({res['density_fraction']:>10s}) mw={res['max_uncovered_walk']}"
        )

    dna_paths = sorted(
        set(
            [os.path.join(cert_dir, name) for name in EXPECTED_DNA_CERTIFICATES]
            + glob.glob(os.path.join(cert_dir, "dna_witness_*.json"))
        )
    )
    n_dna = 0
    seen_dna: Set[str] = set()
    for p in dna_paths:
        base = os.path.basename(p)
        res = verify_deletion_code(p, enforce_canonical_spec=True)
        if res.get("valid") is not True:
            raise ValueError(f"DNA codebook verification did not return valid=True for {p}")
        _validate_against_canonical_spec(p, "deletion_code", res)
        seen_dna.add(base)
        n_dna += 1
        print(
            f"  [PASS DNA]    {base:24s} n={res['n']} t={res['t']} "
            f"|C|={res['codebook_size']:>4d} red={res['redundancy_quaternary']:.4f}"
        )

    farkas_paths = sorted(
        set(
            [os.path.join(cert_dir, name) for name in sorted(EXPECTED_FARKAS_CERTIFICATES.keys())]
            + glob.glob(os.path.join(cert_dir, "farkas_*.json"))
        )
    )
    n_dual = 0
    total_cuts = 0
    total_rhs1 = 0
    total_milp = 0
    total_verified = 0
    total_skipped = 0
    seen_farkas: Set[str] = set()
    for p in farkas_paths:
        base = os.path.basename(p)
        res = verify_farkas_dual(p, check_milp=check_milp, enforce_canonical_spec=True)
        _validate_against_canonical_spec(p, "farkas", res, check_milp=check_milp)
        seen_farkas.add(base)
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

    if n_dna < len(EXPECTED_DNA_CERTIFICATES) or not set(EXPECTED_DNA_CERTIFICATES).issubset(seen_dna):
        raise RuntimeError(
            f"verified only {n_dna} DNA codebooks (expected all {len(EXPECTED_DNA_CERTIFICATES)}: "
            f"{sorted(EXPECTED_DNA_CERTIFICATES)})"
        )
    if n_uhs < len(EXPECTED_UHS_CERTIFICATES) or not set(EXPECTED_UHS_CERTIFICATES).issubset(seen_uhs):
        raise RuntimeError(
            f"verified only {n_uhs} UHS witnesses (expected all {len(EXPECTED_UHS_CERTIFICATES)}: "
            f"{sorted(EXPECTED_UHS_CERTIFICATES)})"
        )
    if n_dual < len(EXPECTED_FARKAS_CERTIFICATES) or not set(EXPECTED_FARKAS_CERTIFICATES).issubset(seen_farkas):
        raise RuntimeError(
            f"verified only {n_dual} Farkas duals (expected all {len(EXPECTED_FARKAS_CERTIFICATES)}: "
            f"{sorted(EXPECTED_FARKAS_CERTIFICATES)})"
        )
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
    except (
        FileNotFoundError,
        ValueError,
        RuntimeError,
        KeyError,
        TypeError,
        ZeroDivisionError,
        json.JSONDecodeError,
    ) as exc:
        msg = str(exc)
        if not msg.startswith("FAIL:"):
            msg = f"FAIL: {msg}"
        print(msg, file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
