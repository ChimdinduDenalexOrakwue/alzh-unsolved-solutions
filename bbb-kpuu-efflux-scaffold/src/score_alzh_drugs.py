#!/usr/bin/env python3
"""Score 231 curated small-molecule Alzheimer's drugs & clinical candidates from map.alzh.ai/drugs/ for predicted Kp,uu,brain and P-gp/BCRP efflux vulnerability."""
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import MACCSkeys, rdFingerprintGenerator
from sklearn.ensemble import ExtraTreesRegressor

from compute_xtb_solvation import compute_xtb_one
from featurize_3d_mechanistic import featurize_one

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"
RES = ROOT / "results"
MFGEN_2048 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
MFGEN_1024 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)


def main():
    t0 = time.time()
    ad_df = pd.read_csv(CUR / "alzh_map_small_molecules.csv")
    wt_rat = pd.read_csv(CUR / "kpuu_wt_rat.csv")
    master = pd.read_csv(CUR / "kpuu_master.csv")
    f3d_master = pd.read_csv(FEAT / "kpuu_mechanistic_features.csv")
    fxtb_master = pd.read_csv(FEAT / "kpuu_xtb_quantum_features.csv")

    # Align WT rat rows to master features
    ik_to_m_idx = {ik: i for i, ik in enumerate(master["ik14"])}
    rat_idx = [ik_to_m_idx[ik] for ik in wt_rat["ik14"]]

    # Featurize the 231 AD drugs (3D ETKDGv3/MMFF94s/rdFreeSASA + GFN2-xTB ALPB!)
    print(f"Featurizing {len(ad_df)} map.alzh.ai small-molecule AD drugs (3D + GFN2-xTB)...", flush=True)
    smis_ad = ad_df["canonical_smiles"].tolist()
    res_3d = [None] * len(smis_ad)
    with ProcessPoolExecutor(max_workers=12) as ex:
        for idx, d in ex.map(featurize_one, [(i, s, True) for i, s in enumerate(smis_ad)], chunksize=4):
            res_3d[idx] = d
    ad_3d = pd.DataFrame(res_3d).fillna(0.0)

    res_xtb = [None] * len(smis_ad)
    with ProcessPoolExecutor(max_workers=12) as ex:
        for idx, d in ex.map(compute_xtb_one, [(i, s) for i, s in enumerate(smis_ad)], chunksize=4):
            res_xtb[idx] = d
    ad_xtb = pd.DataFrame(res_xtb).fillna(0.0)

    cols_3d = [c for c in f3d_master.columns if c != "ik14"]
    cols_xtb = [c for c in fxtb_master.columns if c not in ("ik14", "xtb_ok")]
    for c in cols_3d:
        if c not in ad_3d.columns:
            ad_3d[c] = 0.0
    for c in cols_xtb:
        if c not in ad_xtb.columns:
            ad_xtb[c] = 0.0

    X_train = np.hstack([
        f3d_master.iloc[rat_idx][cols_3d].values.astype(np.float64),
        fxtb_master.iloc[rat_idx][cols_xtb].values.astype(np.float64),
    ])
    X_ad = np.hstack([
        ad_3d[cols_3d].values.astype(np.float64),
        ad_xtb[cols_xtb].values.astype(np.float64),
    ])
    X_train = np.nan_to_num(X_train, nan=0.0, posinf=0.0, neginf=0.0)
    X_ad = np.nan_to_num(X_ad, nan=0.0, posinf=0.0, neginf=0.0)
    y_train = wt_rat["log10_kpuu"].values

    # Fit full WT-rat Quantum+3D CatBoost + ExtraTrees ensemble for prospective AD drug audit
    cb = CatBoostRegressor(iterations=900, learning_rate=0.03, depth=5, l2_leaf_reg=10.0, random_seed=42, verbose=0)
    cb.fit(X_train, y_train)
    et = ExtraTreesRegressor(n_estimators=600, max_features=0.45, min_samples_leaf=2, random_state=42, n_jobs=-1)
    et.fit(X_train, y_train)
    pred_log_kpuu = 0.55 * cb.predict(X_ad) + 0.45 * et.predict(X_ad)

    # Also compute prospective MDR1 Efflux Ratio predictions from ChEMBL MDR1 ER (N=3,392)!
    mdr1_df = pd.read_csv(CUR / "aux_chembl_mdr1_er.csv")
    mdr1_fps = np.vstack([MFGEN_1024.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)).astype(np.float32) for s in mdr1_df["canonical_smiles"]])
    ad_fps_1024 = np.vstack([MFGEN_1024.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)).astype(np.float32) for s in smis_ad])
    cb_er = CatBoostRegressor(iterations=600, learning_rate=0.04, depth=5, l2_leaf_reg=8.0, random_seed=42, verbose=0)
    cb_er.fit(mdr1_fps, mdr1_df["y"].values)
    pred_log10_er = cb_er.predict(ad_fps_1024)

    # Compute max ECFP4 Tanimoto to WT rat training set (flagging novel vs known drugs!)
    rat_fps_2048 = [MFGEN_2048.GetFingerprint(Chem.MolFromSmiles(s)) for s in wt_rat["canonical_smiles"]]
    rat_ik_to_true = dict(zip(wt_rat["ik14"], wt_rat["log10_kpuu"]))
    nn_sims = []
    true_vals = []
    for ik, smi in zip(ad_df["ik14"], smis_ad):
        fp = MFGEN_2048.GetFingerprint(Chem.MolFromSmiles(smi))
        nn_sims.append(float(max(DataStructs.BulkTanimotoSimilarity(fp, rat_fps_2048))))
        true_vals.append(rat_ik_to_true.get(ik, np.nan))

    out = ad_df.copy()
    out["pred_log10_kpuu"] = np.round(pred_log_kpuu, 4)
    out["pred_kpuu_linear"] = np.round(10.0 ** pred_log_kpuu, 4)
    out["pred_log10_mdr1_er"] = np.round(pred_log10_er, 4)
    out["pred_mdr1_er_linear"] = np.round(10.0 ** pred_log10_er, 2)
    out["sasa_polar_mem"] = np.round(ad_3d["sasa_polar_mem"].values, 1)
    out["imhb_mem"] = np.round(ad_3d["imhb_mem"].values, 2)
    out["xtb_gsolv_water"] = np.round(ad_xtb["xtb_gsolv_water"].values, 2)
    out["cns_mpo"] = np.round(ad_3d["cns_mpo"].values, 2)
    out["max_train_tanimoto"] = np.round(nn_sims, 4)
    out["in_train_true_log10_kpuu"] = true_vals
    out["efflux_risk_tier"] = np.where(
        out["pred_kpuu_linear"] < 0.15, "High_Efflux_or_Excluded (Kp,uu<0.15)",
        np.where(out["pred_kpuu_linear"] < 0.40, "Moderate_CNS_Impairment (0.15-0.40)", "Favorable_Free_CNS (Kp,uu>=0.40)")
    )
    out.to_csv(RES / "alzh_drugs_kpuu_audit.csv", index=False)

    novel = out[out["max_train_tanimoto"] <= 0.40]
    print(f"DONE scoring {len(out)} map.alzh.ai AD small molecules in {time.time()-t0:.1f}s! (Strictly novel scaffolds <=0.40 Tanimoto: N={len(novel)})")
    print("Tier breakdown across all 231 AD small molecules:")
    print(out["efflux_risk_tier"].value_counts().to_string())
    print("\nTop 10 Favorable Novel-Scaffold AD Candidates (max_tanimoto<=0.40):")
    print(novel[novel["pref_name"] != ""].sort_values("pred_log10_kpuu", ascending=False)[["chembl_id", "pref_name", "max_phase", "pred_kpuu_linear", "pred_mdr1_er_linear", "sasa_polar_mem", "imhb_mem", "max_train_tanimoto"]].head(10).to_string(index=False))
    print("\nTop 10 Efflux/Exclusion-Limited Novel-Scaffold AD Candidates (max_tanimoto<=0.40):")
    print(novel[novel["pref_name"] != ""].sort_values("pred_log10_kpuu", ascending=True)[["chembl_id", "pref_name", "max_phase", "pred_kpuu_linear", "pred_mdr1_er_linear", "sasa_polar_mem", "imhb_mem", "max_train_tanimoto"]].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
