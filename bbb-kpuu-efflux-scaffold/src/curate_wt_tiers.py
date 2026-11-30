#!/usr/bin/env python3
"""Create biologically sanitized Wild-Type Rat and Wild-Type All-Species Kp,uu,brain benchmarks + confounder audit log."""
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
CUR = ROOT / "data" / "curated"

ALLOWED_ELEMENTS = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
LFC = rdMolStandardize.LargestFragmentChooser()
UNCHARGER = rdMolStandardize.Uncharger()
MFGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def standardize_smiles(smi: str):
    if not isinstance(smi, str) or not smi.strip():
        return None
    mol = Chem.MolFromSmiles(smi.strip())
    if mol is None:
        return None
    try:
        mol = LFC.choose(mol)
        mol = UNCHARGER.uncharge(mol)
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    if mol.GetNumHeavyAtoms() < 5 or Descriptors.MolWt(mol) > 1200.0:
        return None
    if any(a.GetAtomicNum() not in ALLOWED_ELEMENTS for a in mol.GetAtoms()):
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True), Chem.MolToInchiKey(mol)[:14]


def detect_species_strict(desc: str) -> str:
    d = (desc or "").lower()
    if re.search(r"\b(rat|rats|sprague|wistar|han-wistar|long-evans)\b", d):
        return "rat"
    if re.search(r"\b(mouse|mice|cd-?1|icr|c57bl|c57|b6/j|b6|fvb|balb|nmri)\b", d) or "cd-1mouse" in d:
        return "mouse"
    if re.search(r"\bguinea pig\b", d):
        return "guinea_pig"
    if re.search(r"\b(monkey|cynomolgus|macaque)\b", d):
        return "monkey"
    if re.search(r"\b(dog|beagle)\b", d):
        return "dog"
    if re.search(r"\bhuman\b", d):
        return "human"
    if re.search(r"\b(pig|sheep|lambs?)\b", d):
        return "large_mammal"
    return "unspecified"


def check_biological_confounder(desc: str):
    """Strictly objective assay-text filter for non-wild-type-BBB-Kpuu confounders."""
    d = (desc or "").lower()
    if re.search(r"\b(ko|knockout|knock-out|knock out|mdr1a/1b|mdr1a-deficient|bcrp1?/-/-|abcb1a mutant|deficient|null)\b", d):
        return "transporter_knockout"
    if re.search(r"\b(elacridar|zosuquidar|cyclosporin|tariquidar|gf120918|ko143|in presence of|co-admin|pretreated|pretreatment)\b", d):
        return "efflux_inhibitor_codose"
    if re.search(r"\b(prodrug|release of|metabolite|conversion in mouse)\b", d):
        return "prodrug_or_metabolite_release"
    if re.search(r"plasma to brain|plasma-to-brain|blood to brain|blood-to-brain", d) and not re.search(r"brain to plasma|brain-to-plasma|brain to blood|brain-to-blood", d):
        return "inverted_plasma_to_brain"
    if re.search(r"ratio of fraction unbound in brain to fraction unbound in plasma|ratio of unbound fraction in brain to plasma", d):
        return "fu_ratio_not_kpuu"
    if re.search(r"\b(tumor|glioma|xenograft|metastas|intracranial|gbm|cancer|orthotopic)\b", d):
        return "tumor_blood_tumor_barrier"
    if re.search(r"\b(csf|cerebrospinal)\b", d) and "brain" not in d:
        return "csf_not_brain"
    return None


def make_strict_splits(df: pd.DataFrame, threshold: float = 0.40, n_folds: int = 5):
    mols = [Chem.MolFromSmiles(s) for s in df["canonical_smiles"]]
    fps = [MFGEN.GetFingerprint(m) for m in mols]
    n = len(fps)
    rows_e, cols_e = [], []
    sim_mat = np.eye(n, dtype=np.float32)
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1 :])
        for offset, s in enumerate(sims):
            j = i + 1 + offset
            sim_mat[i, j] = s
            sim_mat[j, i] = s
            if s > threshold:
                rows_e.extend([i, j])
                cols_e.extend([j, i])
    adj = csr_matrix((np.ones(len(rows_e), dtype=np.int8), (rows_e, cols_e)), shape=(n, n))
    n_comp, labels = connected_components(adj, directed=False)
    y = df["log10_kpuu"].values
    comp_stats = []
    for c in range(n_comp):
        idx = np.where(labels == c)[0]
        comp_stats.append((c, len(idx), float(y[idx].mean()), idx.tolist()))
    comp_stats.sort(key=lambda x: (-x[1], x[0]))

    fold_counts = [0] * n_folds
    fold_sum_y = [0.0] * n_folds
    fold_assign = np.full(n, -1, dtype=int)
    global_mean = float(y.mean())
    for c, sz, mean_y, idxs in comp_stats:
        best_f = min(
            range(n_folds),
            key=lambda f: (fold_counts[f], abs(((fold_sum_y[f] + sz * mean_y) / max(1, fold_counts[f] + sz)) - global_mean)),
        )
        for i in idxs:
            fold_assign[i] = best_f
        fold_counts[best_f] += sz
        fold_sum_y[best_f] += sz * mean_y

    max_sims = []
    for f in range(n_folds):
        te = np.where(fold_assign == f)[0]
        tr = np.where(fold_assign != f)[0]
        ms = float(sim_mat[np.ix_(tr, te)].max())
        assert ms <= threshold + 1e-7
        max_sims.append(ms)

    out = df.copy()
    out["cluster_id"] = labels
    out["fold"] = fold_assign
    return out, n_comp, max(max_sims)


def main():
    chembl_acts = json.loads((RAW / "chembl" / "stdtype_kpuu_all.json").read_text())
    clean_rows = []
    excluded_rows = []

    for a in chembl_acts:
        if a.get("standard_type") != "K(p,uu,brain)":
            continue
        if str(a.get("standard_relation") or "").strip() not in ("=", "=="):
            continue
        if str(a.get("standard_units") or "").strip() not in ("", "None", "null", "ratio", "Ratio", "1"):
            continue
        val, smi = a.get("standard_value"), a.get("canonical_smiles")
        if val is None or not smi:
            continue
        try:
            v = float(val)
        except ValueError:
            continue
        if not (0.0005 <= v <= 50.0):
            continue
        desc = a.get("assay_description") or ""
        reason = check_biological_confounder(desc)
        if reason is not None:
            excluded_rows.append({
                "molecule_chembl_id": a.get("molecule_chembl_id"),
                "assay_chembl_id": a.get("assay_chembl_id"),
                "document_chembl_id": a.get("document_chembl_id"),
                "standard_value": v,
                "exclusion_reason": reason,
                "assay_description": desc[:200],
            })
            continue
        std = standardize_smiles(smi)
        if std is None:
            continue
        clean_rows.append({
            "ik14": std[1],
            "can_smi": std[0],
            "log10_kpuu": math.log10(v),
            "source": "chembl_kpuu",
            "species": detect_species_strict(desc),
            "compound_id": a.get("molecule_chembl_id") or "",
            "doc_id": a.get("document_chembl_id") or "",
        })

    # Add curated wild-type rat literature benchmarks (Friden, Lawrenz/Schrodinger, Morales 2024)
    for fname, src in [("friden_111.csv", "friden_rat"), ("lawrenz_87.csv", "lawrenz_rat"), ("morales_145.csv", "morales_rat")]:
        df = pd.read_csv(RAW / "predict_logkpuu" / fname)
        for _, r in df.iterrows():
            v = float(r["Kp,uu,brain"])
            if not (0.0005 <= v <= 50.0):
                continue
            std = standardize_smiles(str(r["SMILES"]))
            if std is None:
                continue
            clean_rows.append({
                "ik14": std[1],
                "can_smi": std[0],
                "log10_kpuu": math.log10(v),
                "source": src,
                "species": "rat",
                "compound_id": str(r.get("ID", "")),
                "doc_id": src,
            })

    excl_df = pd.DataFrame(excluded_rows)
    excl_df.to_csv(CUR / "excluded_confounders_audit.csv", index=False)
    print(f"Excluded {len(excl_df)} biologically confounded ChEMBL records -> excluded_confounders_audit.csv")
    print(excl_df["exclusion_reason"].value_counts().to_string())

    raw_df = pd.DataFrame(clean_rows)

    def aggregate(sub_df: pd.DataFrame):
        prio = {"chembl_kpuu": 0, "friden_rat": 1, "morales_rat": 2, "lawrenz_rat": 3}
        out_rows = []
        for ik14, g in sub_df.groupby("ik14", sort=True):
            gs = g.assign(_p=g["source"].map(prio)).sort_values(["_p", "can_smi"])
            vals = g["log10_kpuu"].values
            srcs = sorted(set(g["source"]))
            sps = sorted(set(g["species"]))
            out_rows.append({
                "ik14": ik14,
                "canonical_smiles": gs["can_smi"].iloc[0],
                "compound_id": gs["compound_id"].iloc[0],
                "log10_kpuu": float(np.median(vals)),
                "kpuu_linear": 10.0 ** float(np.median(vals)),
                "n_measurements": len(g),
                "log10_kpuu_std": float(np.std(vals, ddof=0)),
                "sources": ";".join(srcs),
                "species": ";".join(sps),
                "in_chembl": int("chembl_kpuu" in srcs),
                "in_friden": int("friden_rat" in srcs),
                "in_lawrenz": int("lawrenz_rat" in srcs),
                "in_morales": int("morales_rat" in srcs),
            })
        return pd.DataFrame(out_rows).reset_index(drop=True)

    wt_all = aggregate(raw_df)
    wt_all_s, nc_all, ms_all = make_strict_splits(wt_all, threshold=0.40, n_folds=5)
    wt_all_s.to_csv(CUR / "kpuu_wt_all.csv", index=False)
    print(f"\nWT All-Species Curated: N={len(wt_all_s)}, comps={nc_all}, global_max_tanimoto={ms_all:.6f}, std={wt_all_s['log10_kpuu'].std():.3f}")

    wt_rat = aggregate(raw_df[raw_df["species"] == "rat"])
    wt_rat_s, nc_rat, ms_rat = make_strict_splits(wt_rat, threshold=0.40, n_folds=5)
    wt_rat_s.to_csv(CUR / "kpuu_wt_rat.csv", index=False)
    print(f"WT Rat-Only Curated   : N={len(wt_rat_s)}, comps={nc_rat}, global_max_tanimoto={ms_rat:.6f}, std={wt_rat_s['log10_kpuu'].std():.3f}")

    # Also build strict Tanimoto <= 0.40 splits for the 210-compound published rat literature compendium (Friden U Lawrenz U Morales)
    lit_rat = aggregate(raw_df[raw_df["source"] != "chembl_kpuu"])
    lit_rat_s, nc_lit, ms_lit = make_strict_splits(lit_rat, threshold=0.40, n_folds=5)
    lit_rat_s.to_csv(CUR / "kpuu_lit_rat_210.csv", index=False)
    print(f"Published Lit Rat Set : N={len(lit_rat_s)}, comps={nc_lit}, global_max_tanimoto={ms_lit:.6f}, std={lit_rat_s['log10_kpuu'].std():.3f}")


if __name__ == "__main__":
    main()
