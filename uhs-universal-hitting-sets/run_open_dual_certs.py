#!/usr/bin/env python3
"""
Generate independently-verified Exact Rational Farkas Dual Lower-Bound Certificates
on the marquee open UHS benchmarks (with subgraph-cut budget measured AFTER base LP!).
"""
from __future__ import annotations

import json
import os

from uhs_dual_cert import lift_and_certify

ROOT = os.path.dirname(os.path.abspath(__file__))
CERT_DIR = os.path.join(ROOT, "certs")
os.makedirs(CERT_DIR, exist_ok=True)


def main() -> None:
    targets = [
        # Already have 2_8_10 (>=46), 2_8_15 (>=38), 2_8_20 (>=37) — also try lifting 2_8_15 & 2_9_* & 4_5_*!
        (2, 9, 12, 35.0, 0.0, (32, 40, 48)),
        (2, 9, 16, 25.0, 0.0, (32, 40, 48)),
        (2, 9, 20, 20.0, 0.0, (32, 40)),
        (4, 5, 8, 40.0, 0.0, (24, 30, 36)),
        (4, 5, 10, 35.0, 0.0, (24, 30, 36)),
        (4, 5, 12, 30.0, 0.0, (24, 30, 36)),
        (4, 5, 20, 25.0, 0.0, (24, 30)),
    ]
    summary = []
    for s, k, w, st, mt, bs in targets:
        cert_path = os.path.join(CERT_DIR, f"cert_{s}_{k}_{w}.json")
        res = lift_and_certify(s, k, w, sub_time=st, milp_time=mt, big_sub_sizes=bs, cert_out_path=cert_path)
        dc = res["dual_certificate"]
        summary.append({
            "tuple": f"({s},{k},{w})",
            "myk": res["mykkeltveit"],
            "lp_base": round(res["lp_base"], 4),
            "rational_lb": dc["exact_rational_lb_str"],
            "float_lb": round(dc["exact_rational_lb_float"], 5),
            "int_lb": dc["exact_int_lb"],
            "support": dc["support_size"],
            "verified": dc["independently_verified"],
        })
        print("OPEN DUAL CERT:", json.dumps(summary[-1]), flush=True)

    with open(os.path.join(CERT_DIR, "open_dual_summary_v2.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)


if __name__ == "__main__":
    main()
