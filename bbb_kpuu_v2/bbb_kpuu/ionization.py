"""Physiological micro-pKa speciation and LeiCNS-PK3.0 pH-partitioning utilities."""

from __future__ import annotations

import importlib.util
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict

from rdkit import Chem
from rdkit.Chem import Descriptors

_TRAINED_PKA_FN: Callable | None | bool = None


def _load_trained_micro_pka_fn() -> Callable | None:
    """Lazily load trained site-aware micro-pKa predictor (packaged wheel bundle first, then repo fallback)."""
    global _TRAINED_PKA_FN
    if _TRAINED_PKA_FN is False:
        return None
    if callable(_TRAINED_PKA_FN):
        return _TRAINED_PKA_FN

    # 1. Preferred: self-contained pure-sklearn micro-pKa bundle packaged inside `bbb_kpuu/models/`
    try:
        from ._micro_pka_runtime import PACKAGED_PKA_BUNDLE, predict_micro_pka_packaged

        if PACKAGED_PKA_BUNDLE.exists():
            _TRAINED_PKA_FN = predict_micro_pka_packaged
            return predict_micro_pka_packaged
    except Exception:
        pass

    # 2. Secondary fallback: repo-level `scripts/micro_pka_infer.py` + `data/aux_expanded/micro_pka_models.joblib`
    root = Path(__file__).resolve().parents[1]
    script_path = root / "scripts" / "micro_pka_infer.py"
    bundle_path = root / "data" / "aux_expanded" / "micro_pka_models.joblib"
    if not (script_path.exists() and bundle_path.exists()):
        _TRAINED_PKA_FN = False
        return None
    try:
        spec = importlib.util.spec_from_file_location("_bbb_kpuu_micro_pka_infer", script_path)
        if spec is None or spec.loader is None:
            _TRAINED_PKA_FN = False
            return None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        fn = getattr(mod, "predict_micro_pka", None)
        _TRAINED_PKA_FN = fn if callable(fn) else False
        return fn if callable(fn) else None
    except Exception:
        _TRAINED_PKA_FN = False
        return None

# Compact SMARTS library matching the mechanistic BBB feature definitions
_SMARTS_PATTERNS: Dict[str, Chem.Mol] = {
    name: Chem.MolFromSmarts(sma)
    for name, sma in {
        "sulfonic_acid": "[SX4](=O)(=O)[OH]",
        "phosphonic_acid": "[PX4](=O)([OH])[OH,O-]",
        "carboxylic_acid": "C(=O)[OH]",
        "acylsulfonamide": "C(=O)[NH]S(=O)(=O)",
        "tetrazole": "c1nnn[nH]1",
        "sulfonamide_nh": "[SX4](=O)(=O)[NH2,NH1]",
        "phenol": "[OX2H]c1ccccc1",
        "quaternary_n": "[NX4+]",
        "guanidine": "NC(=[NH,N])N",
        "amidine": "[CX3](=[NH])[NH2,NH1]",
        "morpholine": "C1COCCN1",
        "aliph_amine_1": "[NX3;H2;!$(NC=O);!$(NS=O);!$(Nc)]",
        "aliph_amine_2": "[NX3;H1;!$(NC=O);!$(NS=O);!$(Nc);!$(n)]",
        "aliph_amine_3": "[NX3;H0;!$(NC=O);!$(NS=O);!$(Nc);!$(n);!$([N+](=O)[O-])]",
        "imidazole": "c1c[nH]cn1",
        "pyridine": "n1ccccc1",
        "aniline": "[NX3;H2,H1]c1ccccc1",
        "basic_n_beta_ewg": "[NX3;!$(NC=O);!$(Nc)]CC[F,Cl,Br,O,N]",
        "basic_n_alpha_cf": "[NX3;!$(NC=O);!$(Nc)]CC(F)(F)",
    }.items()
}


@dataclass(frozen=True)
class IonizationProfile:
    """Diprotic Henderson-Hasselbalch microspecies profile and LeiCNS pH-partitioning."""

    pka_acid: float
    pka_base: float
    ph: float
    f_neutral: float
    f_cation: float
    f_anion: float
    f_zwitterion: float
    net_charge: float
    abs_charge: float
    logd_est: float
    kpuu_icf_ecf_ph: float
    kpuu_lysosome_ph: float
    kpuu_cell_eff_ph: float
    ionization_class: str
    source: str = "smarts_henderson_hasselbalch"


def henderson_hasselbalch_species(
    pka_acid: float, pka_base: float, ph: float = 7.4
) -> tuple[float, float, float, float]:
    """Compute exact independent diprotic microspecies fractions (neutral, cation, anion, zwitterion).

    Guarantees f_neutral + f_cation + f_anion + f_zwitterion == 1.0 within floating-point precision.
    """
    ka_term = 10.0 ** max(-30.0, min(30.0, ph - pka_acid)) if pka_acid < 13.5 else 0.0
    kb_term = 10.0 ** max(-30.0, min(30.0, pka_base - ph)) if pka_base > 0.5 else 0.0
    p_deprot = ka_term / (1.0 + ka_term)
    p_prot = kb_term / (1.0 + kb_term)
    f_zwit = p_deprot * p_prot
    f_cat = p_prot * (1.0 - p_deprot)
    f_ani = p_deprot * (1.0 - p_prot)
    f_neut = (1.0 - p_prot) * (1.0 - p_deprot)
    return float(f_neut), float(f_cat), float(f_ani), float(f_zwit)


def classify_ionization(pka_acid: float, pka_base: float) -> str:
    """Classify dominant physiological ionization regime at pH 7.4."""
    if pka_acid <= 6.5 and pka_base >= 6.5:
        return "Zwitterion"
    if pka_acid <= 6.5 and pka_base < 6.5:
        return "Strong Acid (anionic)"
    if pka_base >= 8.0 and pka_acid > 6.5:
        return "Strong Base (cationic)"
    if 6.0 <= pka_base < 8.0 and pka_acid > 6.5:
        return "Weak Base"
    return "Neutral"


def leicns_ph_partition_factors(
    pka_acid: float,
    pka_base: float,
    ph_ecf: float = 7.3,
    ph_icf: float = 7.0,
    ph_lyso: float = 5.0,
    lyso_volume_frac: float = 0.01,
) -> tuple[float, float, float]:
    """Compute Friden (2011) / LeiCNS-PK3.0 intracellular and lysosomal pH-partitioning factors."""

    def ion_sum(ph: float) -> float:
        a = 10.0 ** max(-30.0, min(30.0, ph - pka_acid)) if pka_acid < 13.5 else 0.0
        b = 10.0 ** max(-30.0, min(30.0, pka_base - ph)) if pka_base > 0.5 else 0.0
        return 1.0 + a + b

    denom = ion_sum(ph_ecf)
    kpuu_icf_ecf = ion_sum(ph_icf) / denom
    kpuu_lyso = ion_sum(ph_lyso) / denom
    kpuu_cell_eff = (1.0 - lyso_volume_frac) * kpuu_icf_ecf + lyso_volume_frac * min(kpuu_lyso, 1000.0)
    return float(kpuu_icf_ecf), float(kpuu_lyso), float(kpuu_cell_eff)


def build_ionization_profile(
    pka_acid: float,
    pka_base: float,
    clogp: float,
    ph: float = 7.4,
    source: str = "smarts_henderson_hasselbalch",
) -> IonizationProfile:
    """Build a complete IonizationProfile from acidic/basic pKa values and cLogP."""
    f_n, f_c, f_a, f_z = henderson_hasselbalch_species(pka_acid, pka_base, ph=ph)
    net_q = f_c - f_a
    abs_q = f_c + f_a + 2.0 * f_z
    f_eff = max(f_n + 0.001 * (1.0 - f_n), 1e-4)
    logd_est = clogp + math.log10(f_eff)
    k_icf, k_lyso, k_cell = leicns_ph_partition_factors(pka_acid, pka_base)
    return IonizationProfile(
        pka_acid=float(pka_acid),
        pka_base=float(pka_base),
        ph=float(ph),
        f_neutral=f_n,
        f_cation=f_c,
        f_anion=f_a,
        f_zwitterion=f_z,
        net_charge=float(net_q),
        abs_charge=float(abs_q),
        logd_est=float(logd_est),
        kpuu_icf_ecf_ph=k_icf,
        kpuu_lysosome_ph=k_lyso,
        kpuu_cell_eff_ph=k_cell,
        ionization_class=classify_ionization(pka_acid, pka_base),
        source=source,
    )


def estimate_ionization_ph74(
    mol_or_smiles: Chem.Mol | str,
    ph: float = 7.4,
    pka_acid_override: float | None = None,
    pka_base_override: float | None = None,
    use_trained_model: bool = True,
) -> IonizationProfile:
    """Estimate physiological microspecies and pH-partitioning for an RDKit Mol or SMILES."""
    if isinstance(mol_or_smiles, str):
        mol = Chem.MolFromSmiles(mol_or_smiles.strip())
        if mol is None:
            raise ValueError(f"Invalid SMILES: {mol_or_smiles!r}")
        smi = mol_or_smiles.strip()
    else:
        mol = mol_or_smiles
        smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)

    clogp = float(Descriptors.MolLogP(mol))
    if pka_acid_override is not None and pka_base_override is not None:
        return build_ionization_profile(
            pka_acid_override, pka_base_override, clogp, ph=ph, source="trained_micro_pka"
        )

    if use_trained_model and pka_acid_override is None and pka_base_override is None:
        fn = _load_trained_micro_pka_fn()
        if fn is not None:
            try:
                res = fn(smi)
                if isinstance(res, dict) and "pred_pka_acid" in res and "pred_pka_base" in res:
                    pa = float(res["pred_pka_acid"])
                    pb = float(res["pred_pka_base"])
                    return build_ionization_profile(
                        pa, pb, clogp, ph=ph, source="trained_site_micro_pka_v3"
                    )
            except Exception:
                pass

    counts = {
        name: len(mol.GetSubstructMatches(pat)) if pat is not None else 0
        for name, pat in _SMARTS_PATTERNS.items()
    }

    acid_pkas = []
    if counts["sulfonic_acid"] > 0:
        acid_pkas.append(1.0)
    if counts["phosphonic_acid"] > 0:
        acid_pkas.append(2.2)
    if counts["carboxylic_acid"] > 0:
        acid_pkas.append(4.2)
    if counts["acylsulfonamide"] > 0:
        acid_pkas.append(4.6)
    if counts["tetrazole"] > 0:
        acid_pkas.append(4.9)
    if counts["sulfonamide_nh"] > 0 and counts["acylsulfonamide"] == 0:
        acid_pkas.append(9.8)
    if counts["phenol"] > 0:
        acid_pkas.append(9.9)

    base_pkas = []
    if counts["quaternary_n"] > 0:
        base_pkas.append(14.0)
    if counts["guanidine"] > 0:
        base_pkas.append(12.5)
    if counts["amidine"] > 0:
        base_pkas.append(11.2)
    ewg_shift = 1.1 if counts["basic_n_beta_ewg"] > 0 else 0.0
    if counts["basic_n_alpha_cf"] > 0:
        ewg_shift += 1.0
    if counts["morpholine"] > 0:
        base_pkas.append(8.3 - 0.5 * ewg_shift)
    if counts["aliph_amine_2"] > 0:
        base_pkas.append(9.9 - ewg_shift)
    if counts["aliph_amine_1"] > 0:
        base_pkas.append(9.5 - ewg_shift)
    if counts["aliph_amine_3"] > 0:
        base_pkas.append(9.1 - ewg_shift)
    if counts["imidazole"] > 0:
        base_pkas.append(6.8)
    if counts["pyridine"] > 0:
        base_pkas.append(5.2)
    if counts["aniline"] > 0:
        base_pkas.append(4.6)

    pka_acid = pka_acid_override if pka_acid_override is not None else (min(acid_pkas) if acid_pkas else 14.0)
    pka_base = pka_base_override if pka_base_override is not None else (max(base_pkas) if base_pkas else 0.0)
    return build_ionization_profile(pka_acid, pka_base, clogp, ph=ph)
