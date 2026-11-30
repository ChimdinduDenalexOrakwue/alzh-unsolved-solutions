#!/usr/bin/env python3
"""Package 100% sanitized (zero PII, zero local paths) data bundle for live Colab GPU training & foundation embeddings."""
import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"
SCRATCH = ROOT / "scratch"
BUNDLE_DIR = SCRATCH / "colab_bundle"
BUNDLE_DIR.mkdir(parents=True, exist_ok=True)

MFGEN_2048 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
THRESHOLD = 0.40

AUX_FOR_MT = [
    ("chembl_mdr1_er", "aux_chembl_mdr1_er.csv", "y", "reg"),
    ("chembl_mdr1_er_bin", "aux_chembl_mdr1_er.csv", "y_bin", "clf"),
    ("chembl_bcrp_er", "aux_chembl_bcrp_er.csv", "y", "reg"),
    ("tdc_logd", "aux_tdc_logd.csv", "y", "reg"),
    ("tdc_freesolv", "aux_tdc_freesolv.csv", "y", "reg"),
    ("tdc_caco2", "aux_tdc_caco2.csv", "y", "reg"),
    ("tdc_pampa", "aux_tdc_pampa.csv", "y", "clf"),
    ("tdc_ppbr", "aux_tdc_ppbr.csv", "y", "reg"),
    ("iupac_pka_acid", "aux_iupac_pka_acid.csv", "y", "reg"),
    ("iupac_pka_base", "aux_iupac_pka_base.csv", "y", "reg"),
]


def main():
    master = pd.read_csv(CUR / "kpuu_master.csv")
    wt_all = pd.read_csv(CUR / "kpuu_wt_all.csv")
    wt_rat = pd.read_csv(CUR / "kpuu_wt_rat.csv")
    lit_rat = pd.read_csv(CUR / "kpuu_lit_rat_210.csv")

    # Map every ik14 to its canonical master fold (guarantees identical <=0.40 connected-component folds across ALL tiers!)
    ik_to_fold = dict(zip(master["ik14"], master["fold"]))
    ik_to_idx = {ik: i for i, ik in enumerate(master["ik14"])}

    # Build unified sanitized master table containing ONLY anonymized structural/target columns!
    wt_all_map = dict(zip(wt_all["ik14"], wt_all["log10_kpuu"]))
    wt_rat_map = dict(zip(wt_rat["ik14"], wt_rat["log10_kpuu"]))
    lit_rat_map = dict(zip(lit_rat["ik14"], lit_rat["log10_kpuu"]))

    san_master = pd.DataFrame({
        "ik14": master["ik14"],
        "canonical_smiles": master["canonical_smiles"],
        "fold": master["fold"].astype(int),
        "cluster_id": master["cluster_id"].astype(int),
        "y_all932": master["log10_kpuu"].astype(float),
        "y_wt_all": [wt_all_map.get(ik, np.nan) for ik in master["ik14"]],
        "y_wt_rat": [wt_rat_map.get(ik, np.nan) for ik in master["ik14"]],
        "y_lit_rat": [lit_rat_map.get(ik, np.nan) for ik in master["ik14"]],
        "in_friden": master["in_friden"].astype(int),
        "in_lawrenz": master["in_lawrenz"].astype(int),
        "in_morales": master["in_morales"].astype(int),
        "in_chembl": master["in_chembl"].astype(int),
    })
    san_master.to_csv(BUNDLE_DIR / "kpuu_tiers.csv", index=False)

    # Check balance of inherited folds on WT Rat (N=663) and WT All (N=899)
    for col in ["y_all932", "y_wt_all", "y_wt_rat", "y_lit_rat"]:
        sub = san_master[san_master[col].notna()]
        counts = sub["fold"].value_counts().sort_index().to_dict()
        print(f"Tier {col:10s}: N={len(sub):3d}, fold_counts={counts}, std={sub[col].std():.3f}")

    # Copy numeric 3D + GFN2-xTB + fold aux feature CSVs (strictly numeric + ik14 only!)
    f3d = pd.read_csv(FEAT / "kpuu_mechanistic_features.csv")
    fxtb = pd.read_csv(FEAT / "kpuu_xtb_quantum_features.csv")
    assert (f3d["ik14"].values == master["ik14"].values).all()
    assert (fxtb["ik14"].values == master["ik14"].values).all()
    f3d.to_csv(BUNDLE_DIR / "kpuu_3d.csv", index=False)
    fxtb.to_csv(BUNDLE_DIR / "kpuu_xtb.csv", index=False)
    for f in range(5):
        adf = pd.read_csv(FEAT / f"aux_transfer_fold_{f}.csv")
        assert (adf["ik14"].values == master["ik14"].values).all()
        adf.to_csv(BUNDLE_DIR / f"aux_fold_{f}.csv", index=False)

    # Build compact deduplicated auxiliary multi-task table with precomputed strict ECFP4 Tanimoto <= 0.40 fold masks!
    kpuu_fps = [MFGEN_2048.GetFingerprint(Chem.MolFromSmiles(s)) for s in master["canonical_smiles"]]
    folds = master["fold"].values
    fold_idxs = {f: np.where(folds == f)[0] for f in range(5)}
    fold_iks = {f: set(master["ik14"].values[fold_idxs[f]]) for f in range(5)}

    aux_smiles_map = {}  # ik14 -> canonical_smiles
    aux_tasks_vals = {name: {} for name, _, _, _ in AUX_FOR_MT}
    for tname, fname, ycol, kind in AUX_FOR_MT:
        df = pd.read_csv(CUR / fname)
        for ik, smi, yv in zip(df["ik14"], df["canonical_smiles"], df[ycol]):
            aux_smiles_map[ik] = smi
            aux_tasks_vals[tname][ik] = float(yv)

    all_aux_iks = sorted(aux_smiles_map.keys())
    all_aux_smis = [aux_smiles_map[ik] for ik in all_aux_iks]
    all_aux_fps = [MFGEN_2048.GetFingerprint(Chem.MolFromSmiles(s)) for s in all_aux_smis]

    # Exact max ECFP4 Tanimoto of EVERY aux molecule to EACH of the 5 Kp,uu folds!
    keep_masks = np.ones((5, len(all_aux_iks)), dtype=bool)
    max_sims_kept = []
    for f in range(5):
        f_fps = [kpuu_fps[idx] for idx in fold_idxs[f]]
        ms = np.zeros(len(all_aux_iks), dtype=np.float32)
        for qfp in f_fps:
            sims = np.array(DataStructs.BulkTanimotoSimilarity(qfp, all_aux_fps), dtype=np.float32)
            ms = np.maximum(ms, sims)
        for i, ik in enumerate(all_aux_iks):
            if ik in fold_iks[f]:
                ms[i] = 1.0
        keep_masks[f] = ms <= THRESHOLD
        max_sims_kept.append(float(ms[keep_masks[f]].max()))
        assert max_sims_kept[-1] <= THRESHOLD + 1e-7

    aux_mt_df = pd.DataFrame({
        "ik14": all_aux_iks,
        "canonical_smiles": all_aux_smis,
        "keep_f0": keep_masks[0].astype(np.int8),
        "keep_f1": keep_masks[1].astype(np.int8),
        "keep_f2": keep_masks[2].astype(np.int8),
        "keep_f3": keep_masks[3].astype(np.int8),
        "keep_f4": keep_masks[4].astype(np.int8),
    })
    for tname, _, _, _ in AUX_FOR_MT:
        mp = aux_tasks_vals[tname]
        aux_mt_df[f"t_{tname}"] = [mp.get(ik, np.nan) for ik in all_aux_iks]
    aux_mt_df.to_csv(BUNDLE_DIR / "aux_multitask.csv", index=False)
    print(f"Aux multi-task union table: N={len(aux_mt_df)} unique ik14, max_kept_tanimoto_per_fold={[round(x, 4) for x in max_sims_kept]}")

    tar_path = SCRATCH / "colab_bundle.tar.gz"
    with tarfile.open(tar_path, "w:gz") as tar:
        for p in sorted(BUNDLE_DIR.iterdir()):
            tar.add(p, arcname=p.name)
    print(f"Created sanitized Colab bundle: {tar_path.name} ({tar_path.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
