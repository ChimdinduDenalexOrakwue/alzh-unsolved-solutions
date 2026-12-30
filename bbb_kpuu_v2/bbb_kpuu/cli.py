"""Command-line interface for bbb-kpuu."""

from __future__ import annotations

import argparse
import json
import sys
from typing import Sequence

from .ionization import estimate_ionization_ph74
from .leicns_pk import LeiCNSParameters, simulate_leicns_pk
from .predictor import inspect_benchmark, predict_kpuu


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="bbb-kpuu",
        description="Mechanistic BBB Kp,uu,brain prediction, micro-pKa speciation, and LeiCNS-PK3.0 CNS PK simulator.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_pred = sub.add_parser("predict", help="Predict BBB Kp,uu,brain for one or more SMILES strings.")
    p_pred.add_argument("smiles", nargs="+", help="One or more input SMILES strings.")
    p_pred.add_argument("--model-dir", default=None, help="Optional path to outputs_v3/model_bundle.")
    p_pred.add_argument("--standalone", action="store_true", help="Force standalone biophysical surrogate.")

    p_ion = sub.add_parser("ionize", help="Compute Henderson-Hasselbalch microspecies & LeiCNS pH factors.")
    p_ion.add_argument("smiles", help="Input SMILES string.")
    p_ion.add_argument("--ph", type=float, default=7.4, help="Physiological pH (default: 7.4).")

    p_sim = sub.add_parser("simulate", help="Simulate 5-compartment LeiCNS-PK3.0 CNS pharmacokinetics.")
    p_sim.add_argument("--species", choices=("human", "rat"), default="human")
    p_sim.add_argument("--kpuu", type=float, default=0.35, help="Steady-state Kp,uu,brain target.")
    p_sim.add_argument("--ps-bbb", type=float, default=120.0, help="Passive BBB PS (mL/h).")
    p_sim.add_argument("--fup", type=float, default=0.10, help="Unbound fraction in plasma.")
    p_sim.add_argument("--fub", type=float, default=0.05, help="Unbound fraction in brain tissue.")
    p_sim.add_argument("--ki-nm", type=float, default=10.0, help="Target Ki (nM) for occupancy.")
    p_sim.add_argument("--cmax-nm", type=float, default=500.0, help="Peak total plasma concentration (nM).")
    p_sim.add_argument("--ka", type=float, default=1.2, help="Oral absorption rate constant ka (1/h).")
    p_sim.add_argument("--kel", type=float, default=0.12, help="Systemic elimination rate constant kel (1/h).")
    p_sim.add_argument("--hours", type=float, default=24.0, help="Simulation horizon (hours).")
    p_sim.add_argument("--dosing", choices=("oral", "infusion"), default="oral")

    p_insp = sub.add_parser("inspect", help="Inspect verified v2/v3 benchmark JSON artifacts.")
    p_insp.add_argument("--root", default=None, help="Optional path to bbb_kpuu_v2 repository root.")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "predict":
        preds = predict_kpuu(args.smiles, model_dir=args.model_dir, use_bundle=not args.standalone)
        print(json.dumps([p.to_dict() for p in preds], indent=2))
        return 0

    if args.command == "ionize":
        prof = estimate_ionization_ph74(args.smiles, ph=args.ph)
        print(json.dumps(prof.__dict__, indent=2))
        return 0

    if args.command == "simulate":
        params = LeiCNSParameters(
            species=args.species,
            kpuu_brain=args.kpuu,
            ps_bbb_ml_h=args.ps_bbb,
            fu_plasma=args.fup,
            fu_brain=args.fub,
            target_ki_nm=args.ki_nm,
            cmax_total_plasma_nm=args.cmax_nm,
            ka_per_h=args.ka,
            kel_per_h=args.kel,
            duration_h=args.hours,
            dosing_mode=args.dosing,
        )
        res = simulate_leicns_pk(params)
        summary = {
            "species": params.species,
            "dosing_mode": params.dosing_mode,
            "ps_bbb_ml_h": round(res.ps_bbb_ml_h, 3),
            "cl_efflux_ml_h": round(res.cl_efflux_ml_h, 3),
            "cl_uptake_ml_h": round(res.cl_uptake_ml_h, 3),
            "kpuu_ecf_ss": round(res.kpuu_ecf_ss, 4),
            "kpuu_icf_ss": round(res.kpuu_icf_ss, 4),
            "kpuu_csf_ss": round(res.kpuu_csf_ss, 4),
            "kp_brain_total_ss": round(res.kp_brain_total_ss, 4),
            "csf_to_ecf_ratio_ss": round(res.csf_to_ecf_ratio_ss, 3),
            "peak_cu_ecf_nm": round(res.peak_cu_ecf_nm, 3),
            "peak_occupancy_pct": round(res.peak_occupancy_pct, 2),
            "auc_ecf_over_plasma": round(res.auc_ecf_over_plasma, 4),
        }
        print(json.dumps(summary, indent=2))
        return 0

    if args.command == "inspect":
        print(json.dumps(inspect_benchmark(args.root), indent=2))
        return 0

    parser.print_help(sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
