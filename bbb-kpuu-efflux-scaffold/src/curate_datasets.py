#!/usr/bin/env python3
"""Curate 100% genuine Kp,uu,brain master dataset, auxiliary efflux/ADME sets, and strict Tanimoto<=0.40 splits."""
import json
import math
from collections import defaultdict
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
CUR.mkdir(parents=True, exist_ok=True)

ALLOWED_ELEMENTS = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}  # H,B,C,N,O,F,Si,P,S,Cl,Br,I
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
    if mol.GetNumHeavyAtoms() < 5:
        return None
    if Descriptors.MolWt(mol) > 1200.0:
        return None
    if any(a.GetAtomicNum() not in ALLOWED_ELEMENTS for a in mol.GetAtoms()):
        return None
    can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    ik14 = Chem.MolToInchiKey(mol)[:14]
    return can_smi, ik14


def detect_species(desc: str) -> str:
    d = (desc or "").lower()
    if "rat" in d:
        return "rat"
    if "mouse" in d or "mice" in d:
        return "mouse"
    if "human" in d:
        return "human"
    if "monkey" in d or "cynomolgus" in d:
        return "monkey"
    if "dog" in d:
        return "dog"
    if "guinea pig" in d:
        return "guinea_pig"
    return "other"


def curate_kpuu_master():
    records = []

    # 1. ChEMBL primary standard_type='K(p,uu,brain)' records
    chembl_acts = json.loads((RAW / "chembl" / "stdtype_kpuu_all.json").read_text())
    chembl_kept = 0
    for a in chembl_acts:
        rel = str(a.get("standard_relation") or "").strip()
        su = str(a.get("standard_units") or "").strip()
        val = a.get("standard_value")
        smi = a.get("canonical_smiles")
        desc = str(a.get("assay_description") or "")
        st = str(a.get("standard_type") or "")
        if st != "K(p,uu,brain)":
            continue
        if rel not in ("=", "=="):
            continue
        if su not in ("", "None", "null", "ratio", "Ratio", "dimensionless", "1"):
            continue
        if val is None or not smi:
            continue
        try:
            v = float(val)
        except ValueError:
            continue
        if not (0.0005 <= v <= 50.0):
            continue
        if "csf" in desc.lower() and "brain" not in desc.lower():
            continue
        std = standardize_smiles(smi)
        if std is None:
            continue
        can_smi, ik14 = std
        chembl_kept += 1
        records.append({
            "ik14": ik14,
            "can_smi": can_smi,
            "kpuu_linear": v,
            "log10_kpuu": math.log10(v),
            "source": "chembl_kpuu",
            "species": detect_species(desc),
            "compound_id": a.get("molecule_chembl_id") or "",
            "doc_id": a.get("document_chembl_id") or "",
            "assay_id": a.get("assay_chembl_id") or "",
        })

    # 2. Published rat Kp,uu,brain compendia (Friden, Lawrenz/Schrodinger, Morales 2024)
    lit_counts = {}
    for fname, src in [
        ("friden_111.csv", "friden_rat"),
        ("lawrenz_87.csv", "lawrenz_rat"),
        ("morales_145.csv", "morales_rat"),
    ]:
        df = pd.read_csv(RAW / "predict_logkpuu" / fname)
        cnt = 0
        for _, r in df.iterrows():
            v = float(r["Kp,uu,brain"])
            if not (0.0005 <= v <= 50.0):
                continue
            std = standardize_smiles(str(r["SMILES"]))
            if std is None:
                continue
            can_smi, ik14 = std
            cnt += 1
            records.append({
                "ik14": ik14,
                "can_smi": can_smi,
                "kpuu_linear": v,
                "log10_kpuu": math.log10(v),
                "source": src,
                "species": "rat",
                "compound_id": str(r.get("ID", "")),
                "doc_id": src,
                "assay_id": src,
            })
        lit_counts[src] = cnt

    raw_df = pd.DataFrame(records)
    raw_df.to_csv(CUR / "kpuu_measurements_long.csv", index=False)

    # Deduplicate strictly by 2D connectivity (ik14) -> zero stereoisomer/salt leakage!
    agg_rows = []
    for ik14, g in raw_df.groupby("ik14", sort=True):
        # Pick representative canonical SMILES: prefer ChEMBL, then Friden, then Morales, then Lawrenz
        prio = {"chembl_kpuu": 0, "friden_rat": 1, "morales_rat": 2, "lawrenz_rat": 3}
        g_sorted = g.assign(_p=g["source"].map(prio)).sort_values(["_p", "can_smi"])
        rep_smi = g_sorted["can_smi"].iloc[0]
        rep_id = g_sorted["compound_id"].iloc[0]
        vals = g["log10_kpuu"].values
        med_log = float(np.median(vals))
        mean_log = float(np.mean(vals))
        std_log = float(np.std(vals, ddof=0))
        sources = sorted(set(g["source"]))
        species = sorted(set(g["species"]))
        docs = sorted(set(g["doc_id"]))
        agg_rows.append({
            "ik14": ik14,
            "canonical_smiles": rep_smi,
            "compound_id": rep_id,
            "log10_kpuu": med_log,
            "log10_kpuu_mean": mean_log,
            "kpuu_linear": 10.0 ** med_log,
            "n_measurements": len(g),
            "log10_kpuu_std": std_log,
            "log10_kpuu_range": float(vals.max() - vals.min()),
            "sources": ";".join(sources),
            "species": ";".join(species),
            "n_docs": len(docs),
            "in_chembl": int("chembl_kpuu" in sources),
            "in_friden": int("friden_rat" in sources),
            "in_lawrenz": int("lawrenz_rat" in sources),
            "in_morales": int("morales_rat" in sources),
            "is_rat": int("rat" in species),
        })

    master = pd.DataFrame(agg_rows).reset_index(drop=True)
    master.to_csv(CUR / "kpuu_master.csv", index=False)
    print(f"CURATED kpuu_master.csv: N={len(master)} unique ik14 (from {len(raw_df)} measurements: chembl={chembl_kept}, {lit_counts})")
    print(f"  log10_kpuu: mean={master['log10_kpuu'].mean():.3f}, std={master['log10_kpuu'].std():.3f}, min={master['log10_kpuu'].min():.3f}, max={master['log10_kpuu'].max():.3f}")
    print(f"  in_chembl={master['in_chembl'].sum()}, in_friden={master['in_friden'].sum()}, in_lawrenz={master['in_lawrenz'].sum()}, in_morales={master['in_morales'].sum()}, is_rat={master['is_rat'].sum()}")
    return master


def build_strict_tanimoto_splits(master: pd.DataFrame, threshold: float = 0.40, n_folds: int = 5):
    """Build STRICT pairwise ECFP4 Tanimoto <= threshold grouped 5-fold CV + held-out test split.

    Uses connected components of the similarity graph G_{>threshold} so that EVERY pair
    (train_i, test_j) in EVERY fold is mathematically guaranteed to satisfy Tanimoto <= threshold!
    """
    mols = [Chem.MolFromSmiles(s) for s in master["canonical_smiles"]]
    fps = [MFGEN.GetFingerprint(m) for m in mols]
    n = len(fps)

    # Exact pairwise ECFP4 Tanimoto matrix
    rows_e, cols_e = [], []
    sim_mat = np.eye(n, dtype=np.float32)
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1 :])
        for offset, s in enumerate(sims):
            j = i + 1 + offset
            sim_mat[i, j] = s
            sim_mat[j, i] = s
            if s > threshold:
                rows_e.append(i)
                cols_e.append(j)
                rows_e.append(j)
                cols_e.append(i)

    adj = csr_matrix((np.ones(len(rows_e), dtype=np.int8), (rows_e, cols_e)), shape=(n, n))
    n_comp, labels = connected_components(adj, directed=False)
    comp_sizes = pd.Series(labels).value_counts()
    print(f"\nStrict ECFP4 Tanimoto > {threshold} graph: {n_comp} connected components!")
    print(f"  Top 15 component sizes: {comp_sizes.head(15).tolist()}")
    print(f"  Singletons: {(comp_sizes == 1).sum()}, size>=5: {(comp_sizes >= 5).sum()}, max_size={comp_sizes.max()} ({100*comp_sizes.max()/n:.1f}%)")

    # Assign components to n_folds balanced by both size AND mean target value (deterministic greedy bin-packing)
    comp_stats = []
    y = master["log10_kpuu"].values
    for c in range(n_comp):
        idx = np.where(labels == c)[0]
        comp_stats.append((c, len(idx), float(y[idx].mean()), idx.tolist()))
    # Sort largest first, tie-break deterministically by component id
    comp_stats.sort(key=lambda x: (-x[1], x[0]))

    fold_counts = [0] * n_folds
    fold_sum_y = [0.0] * n_folds
    fold_assign = np.full(n, -1, dtype=int)
    global_mean = float(y.mean())

    for c, sz, mean_y, idxs in comp_stats:
        # Choose fold minimizing size imbalance + small penalty for mean-y drift
        best_f = min(
            range(n_folds),
            key=lambda f: (
                fold_counts[f],
                abs(((fold_sum_y[f] + sz * mean_y) / max(1, fold_counts[f] + sz)) - global_mean),
            ),
        )
        for i in idxs:
            fold_assign[i] = best_f
        fold_counts[best_f] += sz
        fold_sum_y[best_f] += sz * mean_y

    # Verify STRICT pairwise max Tanimoto <= threshold across EVERY fold!
    fold_summary = []
    for f in range(n_folds):
        te = np.where(fold_assign == f)[0]
        tr = np.where(fold_assign != f)[0]
        max_sim = float(sim_mat[np.ix_(tr, te)].max())
        p95_sim = float(np.percentile(sim_mat[np.ix_(tr, te)].max(axis=0), 95))
        med_nn = float(np.median(sim_mat[np.ix_(tr, te)].max(axis=0)))
        assert max_sim <= threshold + 1e-7, f"LEAKAGE DETECTED in fold {f}: max_sim={max_sim}"
        fold_summary.append({
            "fold": f,
            "n_train": int(len(tr)),
            "n_test": int(len(te)),
            "y_test_mean": round(float(y[te].mean()), 4),
            "y_test_std": round(float(y[te].std()), 4),
            "max_train_test_tanimoto": round(max_sim, 6),
            "p95_nn_tanimoto": round(p95_sim, 4),
            "median_nn_tanimoto": round(med_nn, 4),
        })
        print(f"  Fold {f}: n_tr={len(tr)}, n_te={len(te)}, y_te={y[te].mean():.3f}+/-{y[te].std():.3f}, MAX_TANIMOTO={max_sim:.4f} (med_NN={med_nn:.3f})")

    master["cluster_id"] = labels
    master["fold"] = fold_assign
    master.to_csv(CUR / "kpuu_master.csv", index=False)

    split_meta = {
        "threshold": threshold,
        "fingerprint": "ECFP4 (RDKit Morgan radius=2, 2048 bits)",
        "method": "Exact connected components of similarity graph (Tanimoto > 0.40) -> balanced 5-fold group CV",
        "n_molecules": int(n),
        "n_components": int(n_comp),
        "max_component_size": int(comp_sizes.max()),
        "folds": fold_summary,
        "global_max_cross_fold_tanimoto": max(x["max_train_test_tanimoto"] for x in fold_summary),
    }
    (CUR / "kpuu_splits.json").write_text(json.dumps(split_meta, indent=2))
    print(f"VERIFIED GLOBAL MAX CROSS-FOLD TANIMOTO = {split_meta['global_max_cross_fold_tanimoto']:.6f} <= {threshold}")
    return master


def curate_auxiliary_datasets():
    summary = {}

    # 1. ChEMBL Efflux Ratio (MDR1 / P-gp / BCRP continuous log10 ER)
    er_acts = json.loads((RAW / "chembl" / "er_activities_all.json").read_text())
    er_rows = []
    for a in er_acts:
        rel = str(a.get("standard_relation") or "").strip()
        su = str(a.get("standard_units") or "").strip()
        st = str(a.get("standard_type") or "").strip()
        val = a.get("standard_value")
        smi = a.get("canonical_smiles")
        desc = (a.get("assay_description") or "").lower()
        if st not in ("Ratio", "B-A/A-B", "Calculated Ratio"):
            continue
        if rel not in ("=", "==", ">", "<", ">=", "<="):
            continue
        if su not in ("", "None", "null", "ratio", "Ratio", "1"):
            continue
        if val is None or not smi:
            continue
        try:
            v = float(val)
        except ValueError:
            continue
        if not (0.05 <= v <= 500.0):
            continue
        # Exclude inverted A->B / B->A assays (keep B->A / A->B efflux ratio!)
        if "apical to basolateral over basolateral to apical" in desc or "a-b/b-a" in desc or "ab/ba" in desc:
            v = 1.0 / v
        std = standardize_smiles(smi)
        if std is None:
            continue
        is_bcrp = int("bcrp" in desc or "abcg2" in desc)
        is_mdr1 = int("mdr1" in desc or "p-gp" in desc or "pgp" in desc or "abcb1" in desc)
        er_rows.append((std[1], std[0], math.log10(v), is_mdr1, is_bcrp))

    er_df = pd.DataFrame(er_rows, columns=["ik14", "canonical_smiles", "log10_er", "is_mdr1", "is_bcrp"])
    er_mdr1 = er_df[er_df["is_mdr1"] == 1].groupby("ik14", as_index=False).agg(
        canonical_smiles=("canonical_smiles", "first"),
        y=("log10_er", "median"),
    )
    er_mdr1["y_bin"] = (er_mdr1["y"] >= math.log10(2.0)).astype(int)
    er_mdr1.to_csv(CUR / "aux_chembl_mdr1_er.csv", index=False)
    summary["aux_chembl_mdr1_er"] = len(er_mdr1)

    er_bcrp = er_df[er_df["is_bcrp"] == 1].groupby("ik14", as_index=False).agg(
        canonical_smiles=("canonical_smiles", "first"),
        y=("log10_er", "median"),
    )
    er_bcrp["y_bin"] = (er_bcrp["y"] >= math.log10(2.0)).astype(int)
    er_bcrp.to_csv(CUR / "aux_chembl_bcrp_er.csv", index=False)
    summary["aux_chembl_bcrp_er"] = len(er_bcrp)

    # 2. ChEMBL Human ABCB1 (CHEMBL4302) and ABCG2 (CHEMBL5393) pChEMBL
    for tag in ["abcb1", "abcg2"]:
        acts = json.loads((RAW / "chembl" / f"{tag}_pchembl_all.json").read_text())
        rows = []
        for a in acts:
            pv = a.get("pchembl_value")
            smi = a.get("canonical_smiles")
            if pv is None or not smi:
                continue
            try:
                v = float(pv)
            except ValueError:
                continue
            std = standardize_smiles(smi)
            if std:
                rows.append((std[1], std[0], v))
        df = pd.DataFrame(rows, columns=["ik14", "canonical_smiles", "y"]).groupby("ik14", as_index=False).agg(
            canonical_smiles=("canonical_smiles", "first"),
            y=("y", "median"),
        )
        df.to_csv(CUR / f"aux_chembl_{tag}_pchembl.csv", index=False)
        summary[f"aux_chembl_{tag}_pchembl"] = len(df)

    # 3. TDC auxiliary ADME datasets (strictly excluding BBB_Martins from aux features!)
    tdc_specs = [
        ("pgp_broccatelli", "aux_tdc_pgp.csv", "binary"),
        ("lipophilicity_astrazeneca", "aux_tdc_logd.csv", "reg"),
        ("caco2_wang", "aux_tdc_caco2.csv", "reg"),
        ("pampa_ncats", "aux_tdc_pampa.csv", "binary"),
        ("ppbr_az", "aux_tdc_ppbr.csv", "reg"),
        ("hydrationfreeenergy_freesolv", "aux_tdc_freesolv.csv", "reg"),
        ("bbb_martins", "bench_tdc_bbb_martins.csv", "binary"),
    ]
    for src, out_name, kind in tdc_specs:
        raw_t = pd.read_csv(RAW / "tdc" / f"{src}.tab", sep="\t")
        rows = []
        for _, r in raw_t.iterrows():
            std = standardize_smiles(str(r["Drug"]))
            if std is None:
                continue
            try:
                yv = float(r["Y"])
            except Exception:
                continue
            if not math.isfinite(yv):
                continue
            rows.append((std[1], std[0], yv))
        df = pd.DataFrame(rows, columns=["ik14", "canonical_smiles", "y"]).groupby("ik14", as_index=False).agg(
            canonical_smiles=("canonical_smiles", "first"),
            y=("y", "median"),
        )
        if kind == "binary":
            df["y"] = (df["y"] >= 0.5).astype(int)
        df.to_csv(CUR / out_name, index=False)
        summary[out_name.replace(".csv", "")] = len(df)

    print("\nCurated auxiliary & secondary benchmark datasets:")
    for k, v in summary.items():
        print(f"  {k:32s}: N={v}")
    (CUR / "aux_summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    master = curate_kpuu_master()
    build_strict_tanimoto_splits(master, threshold=0.40, n_folds=5)
    curate_auxiliary_datasets()
    print("\nALL CURATION COMPLETE!")
