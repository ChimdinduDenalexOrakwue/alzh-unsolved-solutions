#!/usr/bin/env python3
"""Build 100% zero-leakage (double-excluded, max ECFP4 Tanimoto <= 0.40) auxiliary efflux & ADME transfer features for each Kp,uu outer fold."""
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import MACCSkeys, rdFingerprintGenerator
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.preprocessing import StandardScaler

from featurize_3d_mechanistic import featurize_one

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT_DIR = ROOT / "data" / "features"
FEAT_DIR.mkdir(parents=True, exist_ok=True)

MFGEN_2048 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
MFGEN_1024 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
THRESHOLD = 0.40

AUX_SPECS = [
    ("chembl_mdr1_er", "aux_chembl_mdr1_er.csv", "y", "reg"),
    ("chembl_mdr1_er_bin", "aux_chembl_mdr1_er.csv", "y_bin", "clf"),
    ("chembl_bcrp_er", "aux_chembl_bcrp_er.csv", "y", "reg"),
    ("chembl_abcb1_pchembl", "aux_chembl_abcb1_pchembl.csv", "y", "reg"),
    ("chembl_abcg2_pchembl", "aux_chembl_abcg2_pchembl.csv", "y", "reg"),
    ("tdc_pgp", "aux_tdc_pgp.csv", "y", "clf"),
    ("tdc_logd", "aux_tdc_logd.csv", "y", "reg"),
    ("tdc_freesolv", "aux_tdc_freesolv.csv", "y", "reg"),
    ("tdc_caco2", "aux_tdc_caco2.csv", "y", "reg"),
    ("tdc_pampa", "aux_tdc_pampa.csv", "y", "clf"),
    ("tdc_ppbr", "aux_tdc_ppbr.csv", "y", "reg"),
    ("iupac_pka_acid", "aux_iupac_pka_acid.csv", "y", "reg"),
    ("iupac_pka_base", "aux_iupac_pka_base.csv", "y", "reg"),
]


def _featurize_aux_chunk(smi_list):
    """Compute 2D mechanistic descriptors + MACCS (167) + ECFP4 (1024) + ECFP4-2048 fingerprint."""
    desc_rows = []
    fp1024_rows = []
    maccs_rows = []
    for i, smi in enumerate(smi_list):
        _, d = featurize_one((i, smi, False))
        desc_rows.append(d)
        m = Chem.MolFromSmiles(smi)
        fp1024_rows.append(MFGEN_1024.GetFingerprintAsNumPy(m).astype(np.float32))
        maccs = np.zeros(167, dtype=np.float32)
        DataStructs.ConvertToNumpyArray(MACCSkeys.GenMACCSKeys(m), maccs)
        maccs_rows.append(maccs)
    return desc_rows, np.vstack(fp1024_rows), np.vstack(maccs_rows)


def featurize_smiles_2d_plus_fp(smiles_list, desc_cols=None, workers=12):
    n = len(smiles_list)
    chunk_sz = max(1, (n + workers - 1) // workers)
    chunks = [smiles_list[i : i + chunk_sz] for i in range(0, n, chunk_sz)]
    all_desc, all_fp, all_maccs = [], [], []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for d_rows, fp_arr, mc_arr in ex.map(_featurize_aux_chunk, chunks):
            all_desc.extend(d_rows)
            all_fp.append(fp_arr)
            all_maccs.append(mc_arr)
    df_d = pd.DataFrame(all_desc).fillna(0.0)
    if desc_cols is None:
        desc_cols = list(df_d.columns)
    else:
        for c in desc_cols:
            if c not in df_d.columns:
                df_d[c] = 0.0
        df_d = df_d[desc_cols]
    X_desc = df_d.values.astype(np.float32)
    X_fp = np.vstack(all_fp)
    X_mc = np.vstack(all_maccs)
    X_full = np.hstack([X_desc, X_mc, X_fp])
    return X_full, X_desc, desc_cols


def fit_and_predict_aux(X_tr, y_tr, X_te, kind: str, seed: int = 42):
    """Blend LightGBM (full 2D+MACCS+ECFP4) + Regularized Linear (2D+MACCS+ECFP4) for strong out-of-scaffold transfer."""
    n_tr = len(y_tr)
    if n_tr < 25:
        return np.full(len(X_te), float(np.mean(y_tr)), dtype=np.float64)

    scaler = StandardScaler()
    X_tr_s = np.clip(scaler.fit_transform(X_tr), -8.0, 8.0)
    X_te_s = np.clip(scaler.transform(X_te), -8.0, 8.0)

    if kind == "reg":
        n_est = 300 if n_tr >= 600 else 150
        num_leaves = 23 if n_tr >= 600 else 11
        m_lgb = lgb.LGBMRegressor(
            n_estimators=n_est,
            learning_rate=0.04,
            num_leaves=num_leaves,
            min_child_samples=max(8, min(25, n_tr // 20)),
            subsample=0.8,
            colsample_bytree=0.5,
            reg_alpha=1.0,
            reg_lambda=5.0,
            random_state=seed,
            n_jobs=8,
            verbose=-1,
        )
        m_lgb.fit(X_tr, y_tr)
        p_lgb = m_lgb.predict(X_te)

        m_lin = Ridge(alpha=max(50.0, 0.25 * n_tr))
        m_lin.fit(X_tr_s, y_tr)
        p_lin = m_lin.predict(X_te_s)
        # Clip linear extrapolations to reasonable range of training labels
        lo, hi = float(np.min(y_tr)) - 1.5, float(np.max(y_tr)) + 1.5
        p_lin = np.clip(p_lin, lo, hi)
        return 0.65 * p_lgb + 0.35 * p_lin
    else:
        n_est = 250 if n_tr >= 600 else 120
        m_lgb = lgb.LGBMClassifier(
            n_estimators=n_est,
            learning_rate=0.04,
            num_leaves=23 if n_tr >= 600 else 11,
            min_child_samples=max(10, min(25, n_tr // 20)),
            subsample=0.8,
            colsample_bytree=0.5,
            reg_alpha=1.0,
            reg_lambda=5.0,
            random_state=seed,
            n_jobs=8,
            verbose=-1,
        )
        m_lgb.fit(X_tr, y_tr.astype(int))
        p_lgb = m_lgb.predict_proba(X_te)[:, 1]

        m_lin = LogisticRegression(C=0.02, max_iter=500)
        m_lin.fit(X_tr_s, y_tr.astype(int))
        p_lin = m_lin.predict_proba(X_te_s)[:, 1]
        return 0.65 * p_lgb + 0.35 * p_lin


def main():
    t0 = time.time()
    master = pd.read_csv(CUR / "kpuu_master.csv")
    n_kpuu = len(master)
    folds = master["fold"].values
    kpuu_iks = master["ik14"].values
    kpuu_mols = [Chem.MolFromSmiles(s) for s in master["canonical_smiles"]]
    kpuu_fps2048 = [MFGEN_2048.GetFingerprint(m) for m in kpuu_mols]

    print(f"Featurizing {n_kpuu} Kp,uu molecules (2D+MACCS+ECFP4)...", flush=True)
    X_kpuu, _, desc_cols = featurize_smiles_2d_plus_fp(master["canonical_smiles"].tolist(), desc_cols=None, workers=12)

    # Pre-group Kp,uu fold indices
    fold_indices = {f: np.where(folds == f)[0] for f in range(5)}
    fold_ik_sets = {f: set(kpuu_iks[fold_indices[f]]) for f in range(5)}

    # Storage: per outer fold f, DataFrame of shape (n_kpuu, n_tasks)
    fold_preds = {f: pd.DataFrame({"ik14": kpuu_iks}) for f in range(5)}
    audit = {"threshold": THRESHOLD, "fingerprint": "ECFP4 (RDKit Morgan radius=2, 2048 bits)", "tasks": {}}

    # Cache loaded & featurized auxiliary files (mdr1_er is used twice: reg + bin)
    file_cache = {}
    for task_name, fname, y_col, kind in AUX_SPECS:
        t_task = time.time()
        if fname not in file_cache:
            adf = pd.read_csv(CUR / fname)
            amols = [Chem.MolFromSmiles(s) for s in adf["canonical_smiles"]]
            afps = [MFGEN_2048.GetFingerprint(m) for m in amols]
            X_aux, _, _ = featurize_smiles_2d_plus_fp(adf["canonical_smiles"].tolist(), desc_cols=desc_cols, workers=12)
            # Compute max similarity of EVERY aux molecule to EACH of the 5 Kp,uu folds!
            # max_sim_to_fold[f, i] = max_{t in Fold_f} Tanimoto(aux_i, t)
            max_sim_to_fold = np.zeros((5, len(adf)), dtype=np.float32)
            for f in range(5):
                f_fps = [kpuu_fps2048[idx] for idx in fold_indices[f]]
                ms = np.zeros(len(adf), dtype=np.float32)
                for qfp in f_fps:
                    sims = np.array(DataStructs.BulkTanimotoSimilarity(qfp, afps), dtype=np.float32)
                    ms = np.maximum(ms, sims)
                # Also force exact ik14 match to 1.0
                for i, ik in enumerate(adf["ik14"].values):
                    if ik in fold_ik_sets[f]:
                        ms[i] = 1.0
                max_sim_to_fold[f] = ms
            file_cache[fname] = (adf, X_aux, max_sim_to_fold)
        else:
            adf, X_aux, max_sim_to_fold = file_cache[fname]

        y_aux = adf[y_col].values.astype(np.float64)
        task_audit = {"n_total_aux": int(len(adf)), "kind": kind, "folds": []}

        for f in range(5):
            # 1. STRICT outer exclusion: keep ONLY aux molecules with max_tanimoto(aux, Test_f) <= 0.40
            keep_outer = max_sim_to_fold[f] <= THRESHOLD
            max_kept_sim = float(max_sim_to_fold[f, keep_outer].max()) if keep_outer.any() else 0.0
            assert max_kept_sim <= THRESHOLD + 1e-7, f"LEAKAGE in {task_name} fold {f}: {max_kept_sim}"

            preds_f = np.zeros(n_kpuu, dtype=np.float64)

            # Predict on Test_f using ALL of A^{(-f)}
            te_idx = fold_indices[f]
            preds_f[te_idx] = fit_and_predict_aux(X_aux[keep_outer], y_aux[keep_outer], X_kpuu[te_idx], kind=kind, seed=42 + f)

            # Predict on each Train sub-fold g != f using DOUBLE-EXCLUDED A^{(-f, -g)}
            # (guarantees train-time aux features have identical <= 0.40 out-of-scaffold distribution AND zero leakage from Test_f!)
            for g in range(5):
                if g == f:
                    continue
                keep_double = keep_outer & (max_sim_to_fold[g] <= THRESHOLD)
                g_idx = fold_indices[g]
                preds_f[g_idx] = fit_and_predict_aux(X_aux[keep_double], y_aux[keep_double], X_kpuu[g_idx], kind=kind, seed=100 + 10 * f + g)

            fold_preds[f][f"aux_{task_name}"] = preds_f
            task_audit["folds"].append({
                "fold": f,
                "n_aux_kept": int(keep_outer.sum()),
                "n_aux_excluded": int((~keep_outer).sum()),
                "max_tanimoto_to_test": round(max_kept_sim, 6),
            })

        audit["tasks"][task_name] = task_audit
        # Quick diagnostic correlation of out-of-fold test predictions with true log10_kpuu!
        oof = np.zeros(n_kpuu)
        for f in range(5):
            oof[fold_indices[f]] = fold_preds[f][f"aux_{task_name}"].values[fold_indices[f]]
        r_corr = float(np.corrcoef(oof, master["log10_kpuu"].values)[0, 1])
        print(
            f"  [{task_name:22s}] N_aux={len(adf):4d}, kept~{task_audit['folds'][0]['n_aux_kept']:4d}, "
            f"max_sim={max(x['max_tanimoto_to_test'] for x in task_audit['folds']):.4f} | "
            f"strict-OOF r(aux, logKpuu)={r_corr:+.3f} ({time.time()-t_task:.1f}s)",
            flush=True,
        )

    # Add derived biophysical mechanistic composites inside each fold (computed purely from that fold's clean aux predictions + 3D features!)
    f3d = pd.read_csv(FEAT_DIR / "kpuu_mechanistic_features.csv")
    for f in range(5):
        df = fold_preds[f].copy()
        er_mdr1 = np.clip(df["aux_chembl_mdr1_er"].values, -0.5, 2.5)
        er_bcrp = np.clip(df["aux_chembl_bcrp_er"].values, -0.5, 2.5)
        p_mdr1 = np.clip(df["aux_chembl_mdr1_er_bin"].values, 0.0, 1.0)
        p_pgp = np.clip(df["aux_tdc_pgp"].values, 0.0, 1.0)
        pred_logd = df["aux_tdc_logd"].values
        pred_dghyd = df["aux_tdc_freesolv"].values
        pred_ppbr = np.clip(df["aux_tdc_ppbr"].values, 0.0, 99.9)
        pred_caco2 = df["aux_tdc_caco2"].values
        pred_pampa = df["aux_tdc_pampa"].values

        # Hammarlund-Udenaes / LeiCNS efflux-vs-passive transport law: Kp,uu = PS / (PS + CL_efflux)
        er_lin_mdr1 = np.maximum(1.0, 10.0 ** er_mdr1)
        er_lin_bcrp = np.maximum(1.0, 10.0 ** er_bcrp)
        df["mech_log10_kpuu_mdr1_law"] = -np.log10(er_lin_mdr1)
        df["mech_log10_kpuu_dual_efflux"] = -np.log10(1.0 + (er_lin_mdr1 - 1.0) + 0.5 * (er_lin_bcrp - 1.0))
        df["mech_pgp_consensus_prob"] = 0.55 * p_mdr1 + 0.45 * p_pgp
        df["mech_efflux_x_caco2"] = er_mdr1 * (-pred_caco2)
        df["mech_logd_minus_dghyd"] = pred_logd + 0.12 * pred_dghyd
        df["mech_log_fu_plasma"] = np.log10(np.clip((100.0 - pred_ppbr) / 100.0, 0.001, 1.0))
        df["mech_efflux_x_polar_sasa"] = er_mdr1 * (f3d["sasa_polar_mem"].values / 100.0)
        df["mech_dghyd_x_imhb_shield"] = pred_dghyd * (1.0 - 0.15 * np.minimum(f3d["imhb_mem"].values, 3.0))
        df["mech_logd_x_f_neutral"] = pred_logd * f3d["heur_f_neutral_74"].values
        df["mech_pampa_x_no_efflux"] = pred_pampa * (1.0 - df["mech_pgp_consensus_prob"].values)

        # IUPAC ML-predicted pKa gated by presence of ionizable acidic / basic functional groups
        has_acid = (
            (f3d["fg_carboxylic_acid"].values + f3d["fg_sulfonic_acid"].values + f3d["fg_phosphonic_acid"].values
             + f3d["fg_tetrazole"].values + f3d["fg_acylsulfonamide"].values + f3d["fg_sulfonamide_nh"].values
             + f3d["fg_phenol"].values) > 0
        ).astype(np.float64)
        has_base = (
            (f3d["fg_aliph_amine_1"].values + f3d["fg_aliph_amine_2"].values + f3d["fg_aliph_amine_3"].values
             + f3d["fg_guanidine"].values + f3d["fg_amidine"].values + f3d["fg_aniline"].values
             + f3d["fg_pyridine"].values + f3d["fg_imidazole"].values + f3d["fg_morpholine"].values
             + f3d["fg_piperazine"].values + f3d["fg_quaternary_n"].values) > 0
        ).astype(np.float64)
        eff_pka_acid = np.where(has_acid > 0, np.clip(df["aux_iupac_pka_acid"].values, 0.5, 13.5), 14.0)
        eff_pka_base = np.where(has_base > 0, np.clip(df["aux_iupac_pka_base"].values, 0.5, 13.5), 0.0)
        ka74 = np.where(eff_pka_acid < 13.5, 10.0 ** (7.4 - eff_pka_acid), 0.0)
        kb74 = np.where(eff_pka_base > 0.5, 10.0 ** (eff_pka_base - 7.4), 0.0)
        p_dep = ka74 / (1.0 + ka74)
        p_pro = kb74 / (1.0 + kb74)
        df["iupac_eff_pka_acid"] = eff_pka_acid
        df["iupac_eff_pka_base"] = eff_pka_base
        df["iupac_f_neutral_74"] = (1.0 - p_pro) * (1.0 - p_dep)
        df["iupac_f_cation_74"] = p_pro * (1.0 - p_dep)
        df["iupac_f_anion_74"] = p_dep * (1.0 - p_pro)
        df["iupac_net_charge_74"] = df["iupac_f_cation_74"] - df["iupac_f_anion_74"]
        df["iupac_base_x_logd"] = df["iupac_f_cation_74"] * np.maximum(0.0, pred_logd)
        df["iupac_acid_x_efflux"] = df["iupac_f_anion_74"] * (1.0 + np.maximum(0.0, er_mdr1))

        df.to_csv(FEAT_DIR / f"aux_transfer_fold_{f}.csv", index=False)

    (FEAT_DIR / "aux_leakage_audit.json").write_text(json.dumps(audit, indent=2))
    print(f"\nALL 5 ZERO-LEAKAGE FOLD AUX MATRICES SAVED in {time.time()-t0:.1f}s! Audit -> aux_leakage_audit.json")


if __name__ == "__main__":
    main()
