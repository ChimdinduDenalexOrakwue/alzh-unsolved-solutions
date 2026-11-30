#!/usr/bin/env python3
"""
Batch runner for exact MILP global optimality proofs + exact rational Farkas dual certificates
across open binary B(2,7), B(2,8) and DNA B(4,4), B(4,5) UHS instances.
"""
from __future__ import annotations

import json
import os
import time

from uhs_dual_cert import lift_and_certify

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certs")
WIT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "witnesses")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(WIT_DIR, exist_ok=True)


def run_batch():
    # (sigma, k, w, sub_time, milp_time, big_sizes)
    targets = [
        # Open binary k=8 small-w exact proofs (|V|=256, Myk=36)
        (2, 8, 2, 5.0, 20.0, (24, 32)),
        (2, 8, 3, 12.0, 35.0, (28, 36)),
        (2, 8, 4, 18.0, 45.0, (28, 36, 44)),
        (2, 8, 5, 20.0, 45.0, (28, 36, 44)),
        (2, 8, 6, 20.0, 45.0, (28, 36, 44)),
        # Open DNA k=4 exact proofs (|V|=256, Myk=70)
        (4, 4, 2, 5.0, 20.0, (24, 32)),
        (4, 4, 3, 15.0, 40.0, (28, 36)),
        (4, 4, 4, 20.0, 45.0, (28, 36, 44)),
        (4, 4, 6, 20.0, 45.0, (28, 36, 44)),
        # Open DNA k=5 small-w exact proofs (|V|=1024, Myk=208)
        (4, 5, 2, 8.0, 30.0, (24, 32)),
        (4, 5, 3, 20.0, 45.0, (24, 32)),
        # Binary k=7 exact proof attempts (|V|=128, Myk=20)
        (2, 7, 4, 10.0, 30.0, (28, 36, 44)),
        (2, 7, 6, 15.0, 35.0, (28, 36, 44)),
        (2, 7, 8, 20.0, 40.0, (32, 40, 48)),
        (2, 7, 10, 30.0, 60.0, (36, 44, 52)),
    ]

    summary = []
    for sigma, k, w, st, mt, bs in targets:
        cert_path = os.path.join(OUT_DIR, f"cert_{sigma}_{k}_{w}.json")
        wit_path = os.path.join(WIT_DIR, f"exact_{sigma}_{k}_{w}.json")
        res = lift_and_certify(
            sigma, k, w,
            sub_time=st,
            milp_time=mt,
            big_sub_sizes=bs,
            cert_out_path=cert_path,
            wit_out_path=wit_path,
        )
        m = res["milp"]
        dc = res["dual_certificate"]
        summary.append({
            "tuple": f"({sigma},{k},{w})",
            "n": res["n"],
            "myk": res["mykkeltveit"],
            "lp_base": round(res["lp_base"], 4),
            "rational_lb": dc["exact_rational_lb_str"],
            "int_lb": m["final_lb"] if m else dc["exact_int_lb"],
            "obj": m["obj"] if m else None,
            "exact_opt": m["exact_optimal"] if m else False,
            "verified_dual": dc["independently_verified"],
        })
        print("SUMMARY SO FAR:", json.dumps(summary[-1]), flush=True)

    with open(os.path.join(OUT_DIR, "batch_exact_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\n=== BATCH COMPLETE ===")
    for row in summary:
        print(row)


if __name__ == "__main__":
    run_batch()
