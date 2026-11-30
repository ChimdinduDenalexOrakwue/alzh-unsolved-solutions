#!/usr/bin/env python3
"""
Independent End-to-End Auditor for all UHS Witnesses and Exact Rational Farkas Dual Certificates.
Checks:
  1. Official `verify.py uhs` on every witness JSON.
  2. Pure exact-Fraction Farkas inequality check on every rational dual certificate JSON
     (verifying sum_{i: v in H_i} lam_i - excess_v <= 1 and sum lam_i * rhs_i - sum excess_v == exact_LB).
  3. Independent exact MILP verification of tau_w(H_i) >= rhs_i for every support subgraph H_i.
"""
from __future__ import annotations

import glob
import json
import math
import os
import subprocess
import sys
from fractions import Fraction

from uhs_dual_cert import exact_tau_subgraph_milp
from uhs_exact import DeBruijnGraph

ROOT = os.path.dirname(os.path.abspath(__file__))
VERIFY_PY = os.environ.get("ALZH_VERIFY_PY") or os.path.abspath(os.path.join(ROOT, "..", "verify.py"))


def audit_witnesses() -> list:
    print("=== 1. AUDITING ALL WITNESS JSONS WITH OFFICIAL verify.py uhs ===")
    results = []
    for path in sorted(glob.glob(os.path.join(ROOT, "witnesses", "*.json"))):
        proc = subprocess.run(
            [sys.executable, VERIFY_PY, "uhs", path],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"verify.py FAILED on {path}:\n{proc.stderr}\n{proc.stdout}")
        out = json.loads(proc.stdout)
        assert out["valid"] is True
        out["file"] = os.path.basename(path)
        results.append(out)
        print(
            f"  [OK] {out['file']:28s} ({out['sigma']},{out['k']},{out['w']:>2d}) "
            f"|U|={out['uhs_size']:>4d} ({out['density_fraction']:>10s}) max_walk={out['max_uncovered_walk']}/{out['w']-1}"
        )
    return results


def audit_dual_certificates(verify_subgraphs: bool = True) -> list:
    print("\n=== 2. AUDITING ALL EXACT RATIONAL FARKAS DUAL CERTIFICATES ===")
    results = []
    for path in sorted(glob.glob(os.path.join(ROOT, "certs", "cert_*.json"))):
        data = json.load(open(path, "r", encoding="utf-8"))
        sigma, k, w = data["sigma"], data["k"], data["w"]
        dc = data["dual_certificate"]
        g = DeBruijnGraph(sigma, k)
        n = g.n

        # Pure exact Fraction check
        load = [Fraction(0)] * n
        dual_sum = Fraction(0)
        support = dc["support"]
        for entry in support:
            verts = entry["verts"]
            rhs = int(entry["rhs"])
            lam = Fraction(entry["weight"])
            assert lam >= 0
            assert len(verts) == len(set(verts)), "Duplicate vertex in subgraph cut!"
            for u in verts:
                assert 0 <= u < n
                load[u] += lam
            dual_sum += lam * rhs

            if verify_subgraphs:
                if rhs == 1:
                    mask = [1] * n
                    for u in verts:
                        mask[u] = 0
                    ok, _, _, _ = g.check_uhs(mask, w)
                    assert not ok, f"Invalid rhs=1 cut in {path}: {verts}"
                else:
                    tau_chk, db = exact_tau_subgraph_milp(g, verts, w, time_limit=15.0, cutoff_le=rhs - 1)
                    assert tau_chk is None and db >= rhs - 1e-6, f"Subgraph MILP check failed on {path} |H|={len(verts)} rhs={rhs}"

        excess = sum(max(Fraction(0), ld - Fraction(1)) for ld in load)
        exact_lb = dual_sum - excess
        assert f"{exact_lb.numerator}/{exact_lb.denominator}" == dc["exact_rational_lb_str"]
        int_lb = math.ceil(exact_lb)
        assert int_lb == dc["exact_int_lb"]

        milp_info = data.get("milp") or {}
        row = {
            "file": os.path.basename(path),
            "tuple": f"({sigma},{k},{w})",
            "myk": data["mykkeltveit"],
            "lp_base": round(data["lp_base"], 4),
            "exact_rational_lb": dc["exact_rational_lb_str"],
            "rational_int_lb": int_lb,
            "milp_obj": milp_info.get("obj"),
            "milp_final_lb": milp_info.get("final_lb"),
            "exact_optimal": milp_info.get("exact_optimal"),
            "support_size": len(support),
        }
        results.append(row)
        print(
            f"  [CERTIFIED] {row['tuple']:10s} Myk={row['myk']:>3d} BaseLP={row['lp_base']:>7.3f} "
            f"DualLB={row['exact_rational_lb']:>12s} (int>={int_lb:>3d}) "
            f"MILP_LB={str(row['milp_final_lb']):>4s} MILP_OBJ={str(row['milp_obj']):>4s} EXACT={row['exact_optimal']}"
        )
    return results


def audit_symmetry_breaking() -> None:
    print("\n=== 3. AUDITING SYMMETRY-BREAKING AUTOMORPHISM SOUNDNESS ===")
    for k in range(2, 11):
        g = DeBruijnGraph(2, k)
        edges_set = set(g.edges)
        # 1. Verify bit-complement is a directed graph automorphism
        for u, v in g.edges:
            assert (g.comp_map[u], g.comp_map[v]) in edges_set
        # 2. Verify string-reversal is a directed anti-automorphism (u->v iff rev(v)->rev(u))
        for u, v in g.edges:
            assert (g.rev_map[v], g.rev_map[u]) in edges_set
        # 3. Verify alternating u0 = 0101... forms a directed 2-cycle with comp(u0)
        u0 = 0
        for i in range(k):
            u0 = (u0 << 1) | (i & 1)
        u1 = g.comp_map[u0]
        assert (u0, u1) in edges_set and (u1, u0) in edges_set
        # 4. Verify residual involution fixes u0 and swaps a != b
        a = 1
        if k % 2 == 0:
            # rev_comp is anti-automorphism fixing u0
            assert g.comp_map[g.rev_map[u0]] == u0
            b = g.comp_map[g.rev_map[a]]
            assert g.comp_map[g.rev_map[b]] == a
        else:
            # rev is anti-automorphism fixing u0
            assert g.rev_map[u0] == u0
            b = g.rev_map[a]
            assert g.rev_map[b] == a
        if k >= 3:
            assert a != b
        else:
            assert a == b  # for k=2, get_symmetry_breaking_constraints skips the second constraint
    print("  [OK] Order-4 binary symmetry breaking verified 100% sound for all k=2..10!")


if __name__ == "__main__":
    w_res = audit_witnesses()
    c_res = audit_dual_certificates(verify_subgraphs=True)
    audit_symmetry_breaking()
    print(f"\nALL AUDITS PASSED: {len(w_res)} witnesses verified by verify.py, {len(c_res)} rational dual certs independently verified!")
