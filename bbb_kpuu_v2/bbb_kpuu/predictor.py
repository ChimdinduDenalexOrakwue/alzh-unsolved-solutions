"""Typed BBB Kp,uu,brain prediction API and benchmark inspection helpers."""

from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Sequence

import joblib
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors

from ._portable_model import PORTABLE_ENSEMBLE_FORMAT, predict_portable_ensemble
from .chemistry import StandardizedMolecule, ecfp4_fingerprint, parse_and_standardize
from .ionization import IonizationProfile, estimate_ionization_ph74

TOBIT_CENSOR_FLOOR_LOG10 = -2.744727494896694


@dataclass(frozen=True)
class KpuuPrediction:
    """Typed prediction output for unbound brain-to-plasma partition ratio Kp,uu,brain."""

    input_smiles: str
    canonical_smiles: str
    ik14: str
    log10_kpuu: float
    kpuu: float
    pi90_lo_log10: float | None
    pi90_hi_log10: float | None
    regime: str
    ionization_class: str
    pka_acid: float
    pka_base: float
    f_neutral_74: float
    f_cation_74: float
    f_anion_74: float
    f_zwitterion_74: float
    mw: float
    clogp: float
    tpsa: float
    hbd: int
    hba: int
    cns_mpo_score: float
    model_source: str
    interval_calibrated: bool = True

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def classify_kpuu_regime(log10_kpuu: float) -> str:
    """Map log10(Kp,uu,brain) to biological transport regime."""
    if log10_kpuu < -1.5:
        return "Extreme Efflux (<-1.5)"
    if log10_kpuu < -0.5:
        return "Moderate Efflux (-1.5..-0.5)"
    if log10_kpuu <= 0.2:
        return "Passive Equilibrium (-0.5..+0.2)"
    return "Active CNS Uptake (>+0.2)"


def compute_cns_mpo(mw: float, clogp: float, logd: float, tpsa: float, hbd: int, pka_base: float) -> float:
    """Compute Wager et al. (2010) 6-parameter Pfizer CNS-MPO desirability score (0..6)."""

    def ramp_down(val: float, lo: float, hi: float) -> float:
        if val <= lo:
            return 1.0
        if val >= hi:
            return 0.0
        return (hi - val) / (hi - lo)

    def tpsa_score(val: float) -> float:
        if 40.0 <= val <= 90.0:
            return 1.0
        if val <= 20.0 or val >= 120.0:
            return 0.0
        if val < 40.0:
            return (val - 20.0) / 20.0
        return (120.0 - val) / 30.0

    return float(
        ramp_down(clogp, 3.0, 5.0)
        + ramp_down(logd, 2.0, 4.0)
        + ramp_down(mw, 360.0, 500.0)
        + tpsa_score(tpsa)
        + ramp_down(float(hbd), 0.5, 3.5)
        + ramp_down(pka_base, 8.0, 10.0)
    )


def _standalone_biophysical_log10_kpuu(meta: StandardizedMolecule, ion: IonizationProfile) -> float:
    """Deterministic RDKit + Henderson-Hasselbalch biophysical surrogate for standalone inference.

    Used automatically when the full trained `outputs_v3/model_bundle/` artifacts are not present
    on disk, capturing passive permeability (TPSA, HBD, MW), anionic OAT3/BCRP efflux penalty,
    and cationic H+/OC antiporter uptake tendency.
    """
    hbd_pen = -0.23 * meta.hbd
    tpsa_pen = -0.0115 * max(0.0, meta.tpsa - 35.0)
    mw_pen = -0.0022 * max(0.0, meta.mw - 320.0)
    anion_pen = -0.82 * ion.f_anion - 0.55 * ion.f_zwitterion
    lip_term = 0.09 * max(-2.0, min(4.5, meta.clogp)) - 0.055 * max(0.0, meta.clogp - 3.8) ** 2
    hoc_boost = 0.24 * ion.f_cation * math.exp(-((meta.tpsa / 65.0) ** 2)) * (1.0 if meta.mw < 420.0 else 0.25)
    raw = 0.14 + hbd_pen + tpsa_pen + mw_pen + anion_pen + lip_term + hoc_boost
    return float(max(TOBIT_CENSOR_FLOOR_LOG10, min(1.2, raw)))


_BUNDLE_CACHE: dict[str, Any] = {}


def _default_package_root() -> Path:
    return Path(__file__).resolve().parents[1]


def _packaged_models_dir() -> Path:
    return Path(__file__).resolve().parent / "models"


def _candidate_bundle_dirs(model_dir: str | Path | None) -> list[Path]:
    if model_dir is not None:
        return [Path(model_dir)]
    # Prefer packaged wheel bundle (`bbb_kpuu/models/`), with repo `outputs_v3/model_bundle` fallback
    return [
        _packaged_models_dir(),
        _default_package_root() / "outputs_v3" / "model_bundle",
    ]


def _extract_bundle_features(mol: Chem.Mol, meta: StandardizedMolecule, ion: IonizationProfile) -> dict[str, float]:
    """Build standard RDKit + Morgan + ionization feature dictionary for bundle inference."""
    fp = ecfp4_fingerprint(mol)
    feats: dict[str, float] = {
        "mw": meta.mw,
        "clogp": meta.clogp,
        "tpsa": meta.tpsa,
        "hbd": float(meta.hbd),
        "hba": float(meta.hba),
        "rotatable_bonds": float(meta.rotatable_bonds),
        "aromatic_rings": float(meta.aromatic_rings),
        "fsp3": meta.fsp3,
        "heavy_atoms": float(mol.GetNumHeavyAtoms()),
        "ring_count": float(rdMolDescriptors.CalcNumRings(mol)),
        "formal_charge": float(Chem.GetFormalCharge(mol)),
        "qed": float(Descriptors.qed(mol)),
        "num_heteroatoms": float(Lipinski.NumHeteroatoms(mol)),
        "pka_acid": ion.pka_acid,
        "pka_base": ion.pka_base,
        "f_neutral_74": ion.f_neutral,
        "f_cation_74": ion.f_cation,
        "f_anion_74": ion.f_anion,
        "f_zwitterion_74": ion.f_zwitterion,
        "net_charge_74": ion.net_charge,
        "logd_est": ion.logd_est,
        "kpuu_icf_ecf_ph": ion.kpuu_icf_ecf_ph,
        "kpuu_cell_eff_ph": ion.kpuu_cell_eff_ph,
    }
    arr = np.zeros((2048,), dtype=np.float32)
    Chem.DataStructs.ConvertToNumpyArray(fp, arr)
    feats["_ecfp4"] = arr  # type: ignore[assignment]
    return feats


def _try_predict_with_bundle(
    mol: Chem.Mol,
    meta: StandardizedMolecule,
    ion: IonizationProfile,
    model_dirs: Sequence[Path],
) -> tuple[float, float | None, str, bool] | None:
    """Attempt inference using an exported v3 model bundle in `model_dirs`."""
    for model_dir in model_dirs:
        if not model_dir.exists():
            continue
        for candidate in ("v3_deploy_bundle.joblib", "model_bundle.joblib", "bbb_kpuu_v3_bundle.joblib"):
            bundle_path = model_dir / candidate
            if not bundle_path.exists():
                continue
            cache_key = str(bundle_path.resolve())
            bundle = _BUNDLE_CACHE.get(cache_key)
            if bundle is None:
                bundle = joblib.load(bundle_path)
                _BUNDLE_CACHE[cache_key] = bundle
            if callable(bundle):
                out = bundle(meta.canonical_smiles)
                if isinstance(out, dict) and "log10_kpuu" in out:
                    hw_raw = out.get("pi90_half_width")
                    hw = float(hw_raw) if hw_raw is not None else None
                    return (
                        float(out["log10_kpuu"]),
                        hw,
                        str(out.get("model_source", f"v3_bundle:{candidate}")),
                        hw is not None,
                    )
            if isinstance(bundle, dict) and bundle.get("portable_format") == PORTABLE_ENSEMBLE_FORMAT:
                hw_raw = bundle.get("pi90_half_width")
                half_w = float(hw_raw) if hw_raw is not None else None
                is_cal = half_w is not None
                feat_dict = _extract_bundle_features(mol, meta, ion)
                phys_keys = list(
                    bundle.get(
                        "phys_keys",
                        [
                            "mw", "clogp", "tpsa", "hbd", "hba", "rotatable_bonds",
                            "aromatic_rings", "fsp3", "pka_acid", "pka_base",
                            "f_neutral_74", "f_cation_74", "f_anion_74", "f_zwitterion_74",
                        ],
                    )
                )
                phys_vec = np.array([float(feat_dict[k]) for k in phys_keys], dtype=np.float64)
                x = np.hstack([phys_vec, np.asarray(feat_dict["_ecfp4"], dtype=np.float64)]).reshape(1, -1)
                pred = float(np.asarray(predict_portable_ensemble(bundle, x)).ravel()[0])
                return pred, half_w, f"v3_bundle:{candidate}", is_cal
            if isinstance(bundle, dict) and "model" in bundle:
                model = bundle["model"]
                hw_raw = bundle.get("pi90_half_width")
                half_w = float(hw_raw) if hw_raw is not None else None
                is_cal = half_w is not None
                feat_mode = bundle.get("feature_mode", "rdkit_ecfp4")
                if feat_mode == "smiles_list":
                    pred = float(np.asarray(model.predict([meta.canonical_smiles])).ravel()[0])
                    return pred, half_w, f"v3_bundle:{candidate}", is_cal
                feat_dict = _extract_bundle_features(mol, meta, ion)
                if "feature_names" in bundle:
                    fnames = list(bundle["feature_names"])
                    if all(name in feat_dict for name in fnames):
                        x = np.array([[float(feat_dict[name]) for name in fnames]], dtype=np.float64)
                        pred = float(np.asarray(model.predict(x)).ravel()[0])
                        return pred, half_w, f"v3_bundle:{candidate}", is_cal
                elif feat_mode == "ecfp4_2048_plus_phys":
                    phys_keys = list(
                        bundle.get(
                            "phys_keys",
                            [
                                "mw", "clogp", "tpsa", "hbd", "hba", "rotatable_bonds",
                                "aromatic_rings", "fsp3", "pka_acid", "pka_base",
                                "f_neutral_74", "f_cation_74", "f_anion_74", "f_zwitterion_74",
                            ],
                        )
                    )
                    phys_vec = np.array([float(feat_dict[k]) for k in phys_keys], dtype=np.float64)
                    x = np.hstack([phys_vec, np.asarray(feat_dict["_ecfp4"], dtype=np.float64)]).reshape(1, -1)
                    pred = float(np.asarray(model.predict(x)).ravel()[0])
                    return pred, half_w, f"v3_bundle:{candidate}", is_cal
    return None


def predict_kpuu(
    smiles: str | Sequence[str],
    model_dir: str | Path | None = None,
    use_bundle: bool = True,
) -> list[KpuuPrediction]:
    """Predict BBB log10(Kp,uu,brain), linear Kp,uu, ionization, and calibrated 90% PI for SMILES.

    By default, loads the trained v3 deploy bundle packaged inside `bbb_kpuu/models/` (with its own
    strictly nested conformal 90% half-width, `interval_calibrated=True`). If the uncalibrated
    standalone biophysical surrogate is explicitly requested (`use_bundle=False`) or no trained
    bundle is found, `pi90_lo_log10` and `pi90_hi_log10` are set to `None` (`interval_calibrated=False`)
    rather than emitting an unvalidated interval.
    """
    items = [smiles] if isinstance(smiles, str) else list(smiles)
    if not items:
        return []

    resolved_dirs = _candidate_bundle_dirs(model_dir)

    results: list[KpuuPrediction] = []
    for smi in items:
        mol, meta = parse_and_standardize(smi)
        ion = estimate_ionization_ph74(mol, ph=7.4)
        cns_mpo = compute_cns_mpo(
            meta.mw, meta.clogp, ion.logd_est, meta.tpsa, meta.hbd, ion.pka_base
        )

        bundle_out = _try_predict_with_bundle(mol, meta, ion, resolved_dirs) if use_bundle else None
        if bundle_out is not None:
            log10_kpuu, half_w, source, interval_calibrated = bundle_out
        else:
            log10_kpuu = _standalone_biophysical_log10_kpuu(meta, ion)
            half_w = None
            source = "standalone_biophysical_surrogate"
            interval_calibrated = False

        log10_kpuu = float(max(TOBIT_CENSOR_FLOOR_LOG10, min(1.6, log10_kpuu)))
        pi90_lo = round(log10_kpuu - half_w, 4) if (interval_calibrated and half_w is not None) else None
        pi90_hi = round(log10_kpuu + half_w, 4) if (interval_calibrated and half_w is not None) else None
        results.append(
            KpuuPrediction(
                input_smiles=smi,
                canonical_smiles=meta.canonical_smiles,
                ik14=meta.ik14,
                log10_kpuu=round(log10_kpuu, 4),
                kpuu=round(float(10.0 ** log10_kpuu), 5),
                pi90_lo_log10=pi90_lo,
                pi90_hi_log10=pi90_hi,
                regime=classify_kpuu_regime(log10_kpuu),
                ionization_class=ion.ionization_class,
                pka_acid=round(ion.pka_acid, 2),
                pka_base=round(ion.pka_base, 2),
                f_neutral_74=round(ion.f_neutral, 4),
                f_cation_74=round(ion.f_cation, 4),
                f_anion_74=round(ion.f_anion, 4),
                f_zwitterion_74=round(ion.f_zwitterion, 4),
                mw=round(meta.mw, 2),
                clogp=round(meta.clogp, 3),
                tpsa=round(meta.tpsa, 2),
                hbd=meta.hbd,
                hba=meta.hba,
                cns_mpo_score=round(cns_mpo, 2),
                model_source=source,
                interval_calibrated=interval_calibrated,
            )
        )
    return results


def inspect_benchmark(root: str | Path | None = None) -> dict[str, Any]:
    """Load verified v2 and v3 nested-CV and noise-floor summaries from the repository root."""
    base = Path(root) if root is not None else _default_package_root()
    out: dict[str, Any] = {"root": str(base.name), "v2": None, "v3": None, "noise_floor": None, "aux_manifest": None}

    v2_path = base / "results" / "v2_nested_cv_results.json"
    if v2_path.exists():
        v2 = json.loads(v2_path.read_text())
        out["v2"] = {
            "best_model": v2.get("best_model_name"),
            "wt_rat_best": v2.get("rat_only_nested_cv", {}).get("Grand_6Paradigm_Consensus_RatOnly"),
            "biophysical_eq": v2.get("rat_only_nested_cv", {}).get("Exact_LeiCNS_Biophysical_Eq"),
        }

    v3_path = base / "outputs_v3" / "v3_results.json"
    if v3_path.exists():
        out["v3"] = json.loads(v3_path.read_text())

    nf_path = base / "outputs_v3" / "noise_floor_analysis.json"
    if nf_path.exists():
        out["noise_floor"] = json.loads(nf_path.read_text())

    aux_path = base / "data" / "aux_expanded" / "manifest.json"
    if aux_path.exists():
        out["aux_manifest"] = json.loads(aux_path.read_text())

    return out
