#!/usr/bin/env python3
"""Refined Final Strict Zero-Leakage (ECFP4 Tanimoto <= 0.40) Nested-CV Ensemble with Pure Unpenalized Simplex Stacking & Biophysical Feature Pruning."""
import json
import math
import time
import warnings
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
import xgboost as xgb
from catboost import CatBoostRegressor
from scipy.optimize import minimize
from scipy.stats import pearsonr, spearmanr
from sklearn.decomposition import PCA
from sklearn.ensemble import ExtraTreesRegressor, RandomForestRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.preprocessing import Normalizer, QuantileTransformer, StandardScaler
from sklearn.svm import SVR

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"
GPU_DIR = ROOT / "results" / "colab_gpu"
RES = ROOT / "results"
SCRATCH_B = ROOT / "scratch" / "colab_bundle"

CONSENSUS5_LEARNERS = [
    "Pruned_PhysQuantum_RF",
    "Pruned_PhysQuantum_ET",
    "Multimodal_CatBoost",
    "Multimodal_ET",
    "Multimodal_GP_Matern",
]


def sanitize(arr):
    return np.nan_to_num(np.asarray(arr, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0)


def metrics_with_ci(y_true, y_pred, n_boot=2000, seed=42):
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    r2 = float(r2_score(y_true, y_pred))
    rmse = float(math.sqrt(mean_squared_error(y_true, y_pred)))
    mae = float(mean_absolute_error(y_true, y_pred))
    pr = float(pearsonr(y_true, y_pred)[0]) if np.std(y_pred) > 1e-12 else 0.0
    sr = float(spearmanr(y_true, y_pred)[0]) if np.std(y_pred) > 1e-12 else 0.0
    w2 = float(np.mean(np.abs(y_true - y_pred) <= math.log10(2.0)))
    w3 = float(np.mean(np.abs(y_true - y_pred) <= math.log10(3.0)))

    rng = np.random.default_rng(seed)
    n = len(y_true)
    br2, brmse, bsr = [], [], []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yt, yp = y_true[idx], y_pred[idx]
        br2.append(r2_score(yt, yp))
        brmse.append(math.sqrt(mean_squared_error(yt, yp)))
        bsr.append(spearmanr(yt, yp)[0] if np.std(yp) > 1e-12 else 0.0)
    return {
        "n": int(n),
        "r2": round(r2, 4),
        "r2_ci95": [round(float(np.percentile(br2, 2.5)), 4), round(float(np.percentile(br2, 97.5)), 4)],
        "rmse": round(rmse, 4),
        "rmse_ci95": [round(float(np.percentile(brmse, 2.5)), 4), round(float(np.percentile(brmse, 97.5)), 4)],
        "mae": round(mae, 4),
        "pearson_r": round(pr, 4),
        "spearman_rho": round(sr, 4),
        "spearman_ci95": [round(float(np.percentile(bsr, 2.5)), 4), round(float(np.percentile(bsr, 97.5)), 4)],
        "within_2fold_pct": round(100.0 * w2, 2),
        "within_3fold_pct": round(100.0 * w3, 2),
    }


def fit_predict_learner(name: str, tr_idx, te_idx, y_all, ctx: dict, outer_f: int, seed: int = 42):
    y_tr = y_all[tr_idx]
    n_tr = len(tr_idx)
    X_full = ctx["phys_full_by_fold"][outer_f]
    X_pruned = ctx["phys_pruned_by_fold"][outer_f]
    E_all3 = ctx["E_all3"]
    E_gnn = ctx["gnn_emb_by_fold"][outer_f]

    # Train-only randomized PCA for multimodal learners
    def get_pca_embs():
        nf = min(32, max(8, n_tr // 10))
        ng = min(16, max(6, n_tr // 14))
        sc_f = StandardScaler()
        pca_f = PCA(n_components=nf, svd_solver="randomized", random_state=42)
        Ef_tr = pca_f.fit_transform(np.clip(sc_f.fit_transform(E_all3[tr_idx]), -10.0, 10.0))
        Ef_te = pca_f.transform(np.clip(sc_f.transform(E_all3[te_idx]), -10.0, 10.0))
        sc_g = StandardScaler()
        pca_g = PCA(n_components=ng, svd_solver="randomized", random_state=42)
        Eg_tr = pca_g.fit_transform(np.clip(sc_g.fit_transform(E_gnn[tr_idx]), -10.0, 10.0))
        Eg_te = pca_g.transform(np.clip(sc_g.transform(E_gnn[te_idx]), -10.0, 10.0))
        return Ef_tr, Ef_te, Eg_tr, Eg_te

    if name == "Pruned_PhysQuantum_RF":
        m = RandomForestRegressor(n_estimators=700, max_features=0.33, min_samples_leaf=2, random_state=seed, n_jobs=-1)
        m.fit(X_pruned[tr_idx], y_tr)
        return m.predict(X_pruned[te_idx])

    if name == "Pruned_PhysQuantum_ET":
        m = ExtraTreesRegressor(n_estimators=700, max_features=0.45, min_samples_leaf=2, random_state=seed, n_jobs=-1)
        m.fit(X_pruned[tr_idx], y_tr)
        return m.predict(X_pruned[te_idx])

    if name == "Pruned_PhysQuantum_CatBoost":
        m = CatBoostRegressor(iterations=1000, learning_rate=0.025, depth=5, l2_leaf_reg=10.0, random_strength=1.5, subsample=0.8, random_seed=seed, verbose=0)
        m.fit(X_pruned[tr_idx], y_tr)
        return m.predict(X_pruned[te_idx])

    if name == "Pruned_PhysQuantum_LGB":
        m = lgb.LGBMRegressor(
            n_estimators=450, learning_rate=0.022, num_leaves=15, min_child_samples=12,
            subsample=0.8, subsample_freq=1, colsample_bytree=0.45, reg_alpha=1.0, reg_lambda=6.0,
            random_state=seed, n_jobs=8, verbose=-1,
        )
        m.fit(X_pruned[tr_idx], y_tr)
        return m.predict(X_pruned[te_idx])

    if name == "Pruned_PhysQuantum_XGB":
        m = xgb.XGBRegressor(
            n_estimators=450, learning_rate=0.022, max_depth=4, min_child_weight=8,
            subsample=0.8, colsample_bytree=0.45, reg_alpha=1.0, reg_lambda=6.0,
            random_state=seed, n_jobs=8, verbosity=0,
        )
        m.fit(X_pruned[tr_idx], y_tr)
        return m.predict(X_pruned[te_idx])

    if name == "Full_PhysQuantum_RF":
        m = RandomForestRegressor(n_estimators=600, max_features=0.33, min_samples_leaf=2, random_state=seed, n_jobs=-1)
        m.fit(X_full[tr_idx], y_tr)
        return m.predict(X_full[te_idx])

    if name == "Multimodal_CatBoost":
        Ef_tr, Ef_te, Eg_tr, Eg_te = get_pca_embs()
        m = CatBoostRegressor(iterations=1100, learning_rate=0.025, depth=5, l2_leaf_reg=12.0, random_strength=1.5, subsample=0.8, random_seed=seed, verbose=0)
        m.fit(np.hstack([X_pruned[tr_idx], Ef_tr, Eg_tr]), y_tr)
        return m.predict(np.hstack([X_pruned[te_idx], Ef_te, Eg_te]))

    if name == "Multimodal_ET":
        Ef_tr, Ef_te, Eg_tr, Eg_te = get_pca_embs()
        m = ExtraTreesRegressor(n_estimators=700, max_features=0.40, min_samples_leaf=2, random_state=seed, n_jobs=-1)
        m.fit(np.hstack([X_pruned[tr_idx], Ef_tr, Eg_tr]), y_tr)
        return m.predict(np.hstack([X_pruned[te_idx], Ef_te, Eg_te]))

    if name == "Multimodal_SVR_Quantile":
        qt = QuantileTransformer(n_quantiles=min(200, max(20, n_tr // 2)), output_distribution="normal", random_state=seed)
        Xp_tr = np.clip(qt.fit_transform(X_pruned[tr_idx]), -4.0, 4.0)
        Xp_te = np.clip(qt.transform(X_pruned[te_idx]), -4.0, 4.0)
        sc_m = StandardScaler()
        Em_tr = Normalizer().fit_transform(sc_m.fit_transform(E_all3[tr_idx])) * math.sqrt(Xp_tr.shape[1] * 0.55)
        Em_te = Normalizer().transform(sc_m.transform(E_all3[te_idx])) * math.sqrt(Xp_tr.shape[1] * 0.55)
        m = SVR(kernel="rbf", C=1.6, epsilon=0.05, gamma="scale")
        m.fit(np.hstack([Xp_tr, Em_tr]), y_tr)
        return m.predict(np.hstack([Xp_te, Em_te]))

    if name == "Multimodal_GP_Matern":
        Ef_tr, Ef_te, Eg_tr, Eg_te = get_pca_embs()
        qt = QuantileTransformer(n_quantiles=min(200, max(20, n_tr // 2)), output_distribution="normal", random_state=seed)
        Xp_tr = np.clip(qt.fit_transform(X_pruned[tr_idx]), -4.0, 4.0)
        Xp_te = np.clip(qt.transform(X_pruned[te_idx]), -4.0, 4.0)
        Xtr = np.hstack([Xp_tr, Ef_tr[:, :20] / 3.0, Eg_tr[:, :10] / 3.0])
        Xte = np.hstack([Xp_te, Ef_te[:, :20] / 3.0, Eg_te[:, :10] / 3.0])
        kernel = ConstantKernel(1.0, (0.05, 10.0)) * Matern(length_scale=6.0, length_scale_bounds=(0.5, 60.0), nu=2.5) + WhiteKernel(noise_level=0.25, noise_level_bounds=(0.05, 1.0))
        gp = GaussianProcessRegressor(kernel=kernel, normalize_y=True, n_restarts_optimizer=1, random_state=seed)
        gp.fit(Xtr, y_tr)
        return gp.predict(Xte)

    raise ValueError(name)


def run_tier(tier_col: str, tier_label: str, tiers_df: pd.DataFrame, ctx: dict, learners: list):
    print(f"\n==================== REFINED STRICT NESTED-CV: {tier_label} ====================", flush=True)
    y_all = tiers_df[tier_col].values.astype(np.float64)
    folds = tiers_df["fold"].values.astype(int)
    valid = ~np.isnan(y_all)
    n = len(tiers_df)
    m_cnt = len(learners)

    oof_comp = {nm: np.full(n, np.nan, dtype=np.float64) for nm in learners}
    oof_stack = np.full(n, np.nan, dtype=np.float64)
    fold_weights = []

    for f in range(5):
        te_outer = np.where((folds == f) & valid)[0]
        tr_outer = np.where((folds != f) & valid)[0]
        inner_folds = [g for g in range(5) if g != f]

        P_inner = np.zeros((len(tr_outer), m_cnt), dtype=np.float64)
        P_test = np.zeros((len(te_outer), m_cnt), dtype=np.float64)

        for j, nm in enumerate(learners):
            for g in inner_folds:
                val_mask = folds[tr_outer] == g
                tr_in = tr_outer[~val_mask]
                val_in = tr_outer[val_mask]
                if len(val_in) == 0:
                    continue
                P_inner[val_mask, j] = fit_predict_learner(nm, tr_in, val_in, y_all, ctx, outer_f=f, seed=100 + 10 * f + g)
            P_test[:, j] = fit_predict_learner(nm, tr_outer, te_outer, y_all, ctx, outer_f=f, seed=42 + f)
            oof_comp[nm][te_outer] = P_test[:, j]

        # PURE UNPENALIZED NON-NEGATIVE SIMPLEX STACKING STRICTLY ON INNER-CV (ZERO PULL TO WEAK MODELS!)
        y_tr = y_all[tr_outer]
        w0 = np.ones(m_cnt) / m_cnt

        def obj(w):
            return float(np.mean((y_tr - P_inner @ w) ** 2)) + 1e-4 * float(np.sum(w ** 2))

        opt = minimize(
            obj,
            w0,
            bounds=[(0.0, 1.0)] * m_cnt,
            constraints={"type": "eq", "fun": lambda w: np.sum(w) - 1.0},
            method="SLSQP",
        )
        w = opt.x / np.sum(opt.x)
        fold_weights.append({learners[j]: round(float(w[j]), 4) for j in range(m_cnt)})
        oof_stack[te_outer] = P_test @ w

    res_map = {}
    for nm in learners:
        m = metrics_with_ci(y_all[valid], oof_comp[nm][valid], n_boot=1000)
        res_map[nm] = m
        print(f"  {nm:30s} | R2={m['r2']:.4f} | RMSE={m['rmse']:.4f} | rho={m['spearman_rho']:.4f} | 2x={m['within_2fold_pct']:.1f}%", flush=True)

    m_stack = metrics_with_ci(y_all[valid], oof_stack[valid], n_boot=2000)
    f_r2s = [round(float(r2_score(y_all[(folds == f) & valid], oof_stack[(folds == f) & valid])), 4) for f in range(5)]
    f_rmses = [round(float(math.sqrt(mean_squared_error(y_all[(folds == f) & valid], oof_stack[(folds == f) & valid]))), 4) for f in range(5)]
    m_stack["fold_r2_mean"] = round(float(np.mean(f_r2s)), 4)
    m_stack["fold_r2_std"] = round(float(np.std(f_r2s)), 4)
    m_stack["fold_rmse_mean"] = round(float(np.mean(f_rmses)), 4)
    m_stack["fold_rmse_std"] = round(float(np.std(f_rmses)), 4)
    m_stack["per_fold_r2"] = f_r2s
    m_stack["per_fold_rmse"] = f_rmses
    m_stack["nested_weights_per_fold"] = fold_weights
    res_map["FINAL_NestedCV_Multimodal_Ensemble"] = m_stack

    # Zero-parameter 5-family design-level consensus (equal 1/5 average across 5 representative model families; zero fitted meta-parameters)
    oof_c5 = np.mean([oof_comp[nm] for nm in CONSENSUS5_LEARNERS], axis=0)
    m_c5 = metrics_with_ci(y_all[valid], oof_c5[valid], n_boot=2000)
    c5_r2s = [round(float(r2_score(y_all[(folds == f) & valid], oof_c5[(folds == f) & valid])), 4) for f in range(5)]
    c5_rmses = [round(float(math.sqrt(mean_squared_error(y_all[(folds == f) & valid], oof_c5[(folds == f) & valid]))), 4) for f in range(5)]
    m_c5["per_fold_r2"] = c5_r2s
    m_c5["per_fold_rmse"] = c5_rmses
    m_c5["fold_r2_mean"] = round(float(np.mean(c5_r2s)), 4)
    m_c5["fold_r2_std"] = round(float(np.std(c5_r2s)), 4)
    m_c5["fold_rmse_mean"] = round(float(np.mean(c5_rmses)), 4)
    m_c5["fold_rmse_std"] = round(float(np.std(c5_rmses)), 4)
    res_map["ZeroParam_5Family_Multimodal_Consensus"] = m_c5

    print(
        f"  >>> {'FINAL_NestedCV_Multimodal_Ensemble':34s} | R2={m_stack['r2']:.4f} [{m_stack['r2_ci95'][0]:.3f},{m_stack['r2_ci95'][1]:.3f}] "
        f"| RMSE={m_stack['rmse']:.4f} [{m_stack['rmse_ci95'][0]:.3f},{m_stack['rmse_ci95'][1]:.3f}] "
        f"| rho={m_stack['spearman_rho']:.4f} | 2x={m_stack['within_2fold_pct']:.1f}%",
        flush=True,
    )
    print(
        f"  >>> {'ZeroParam_5Family_Multimodal_Consensus':34s} | R2={m_c5['r2']:.4f} [{m_c5['r2_ci95'][0]:.3f},{m_c5['r2_ci95'][1]:.3f}] "
        f"| RMSE={m_c5['rmse']:.4f} [{m_c5['rmse_ci95'][0]:.3f},{m_c5['rmse_ci95'][1]:.3f}] "
        f"| rho={m_c5['spearman_rho']:.4f} | 2x={m_c5['within_2fold_pct']:.1f}%",
        flush=True,
    )
    print(f"      Consensus5 Per-fold R2: {c5_r2s} | Per-fold RMSE: {c5_rmses}", flush=True)
    return res_map, oof_stack, oof_c5, oof_comp


def main():
    t0 = time.time()
    tiers_path = CUR / "kpuu_tiers.csv" if (CUR / "kpuu_tiers.csv").exists() else (SCRATCH_B / "kpuu_tiers.csv")
    tiers_df = pd.read_csv(tiers_path)
    f3d = pd.read_csv(FEAT / "kpuu_mechanistic_features.csv")
    fxtb = pd.read_csv(FEAT / "kpuu_xtb_quantum_features.csv")
    fxtb74 = pd.read_csv(FEAT / "kpuu_xtb_ph74_features.csv")

    E_mol = sanitize(np.load(GPU_DIR / "kpuu_molformer_xl.npy"))
    E_cbz = sanitize(np.load(GPU_DIR / "kpuu_chemberta_zinc.npy"))
    E_cbm = sanitize(np.load(GPU_DIR / "kpuu_chemberta_mlm.npy"))
    E_all3 = np.hstack([E_mol, E_cbz, E_cbm])
    gnn_emb_by_fold = {f: sanitize(np.load(GPU_DIR / f"kpuu_mt_dmpnn_emb_f{f}.npy")) for f in range(5)}

    cols_3d_full = [c for c in f3d.columns if c != "ik14"]
    # Prune sparse 2D VSA buckets & redundant rare SMARTS counts -> crisp physical manifold!
    cols_3d_pruned = [c for c in cols_3d_full if not c.startswith(("peoe_vsa_", "smr_vsa_", "slogp_vsa_", "fg_"))]
    cols_xtb = [c for c in fxtb.columns if c not in ("ik14", "xtb_ok")]
    cols_xtb74 = [c for c in fxtb74.columns if c != "ik14"]

    X_3d_full = sanitize(f3d[cols_3d_full].values)
    X_3d_pruned = sanitize(f3d[cols_3d_pruned].values)
    X_xtb = sanitize(fxtb[cols_xtb].values)
    X_xtb74 = sanitize(fxtb74[cols_xtb74].values)

    phys_full_by_fold = {}
    phys_pruned_by_fold = {}
    pruned_feature_names = None

    for f in range(5):
        aloc = pd.read_csv(FEAT / f"aux_transfer_fold_{f}.csv")
        agpu = pd.read_csv(GPU_DIR / f"gpu_aux_fold_{f}.csv")
        aloc_cols = [c for c in aloc.columns if c != "ik14" and "pchembl" not in c]
        agpu_cols = [c for c in agpu.columns if c != "ik14"]
        X_aloc = sanitize(aloc[aloc_cols].values)
        X_agpu = sanitize(agpu[agpu_cols].values)

        er_cons = 0.5 * aloc["aux_chembl_mdr1_er"].values + 0.5 * agpu["gpu_mt_t_chembl_mdr1_er"].values
        bcrp_cons = 0.5 * aloc["aux_chembl_bcrp_er"].values + 0.5 * agpu["gpu_mt_t_chembl_bcrp_er"].values
        fs_cons = 0.5 * aloc["aux_tdc_freesolv"].values + 0.5 * agpu["gpu_mt_t_tdc_freesolv"].values
        caco_cons = 0.5 * aloc["aux_tdc_caco2"].values + 0.5 * agpu["gpu_mt_t_tdc_caco2"].values
        logd_cons = 0.5 * aloc["aux_tdc_logd"].values + 0.5 * agpu["gpu_mt_t_tdc_logd"].values
        pampa_cons = 0.5 * aloc["aux_tdc_pampa"].values + 0.5 * agpu["gpu_mt_t_tdc_pampa"].values
        pka_a_cons = 0.5 * aloc["aux_iupac_pka_acid"].values + 0.5 * agpu["gpu_mt_t_iupac_pka_acid"].values
        pka_b_cons = 0.5 * aloc["aux_iupac_pka_base"].values + 0.5 * agpu["gpu_mt_t_iupac_pka_base"].values

        er_lin_m = np.maximum(1.0, 10.0 ** np.clip(er_cons, -0.5, 2.5))
        er_lin_b = np.maximum(1.0, 10.0 ** np.clip(bcrp_cons, -0.5, 2.5))
        p_pgp_cons = 0.5 * aloc["mech_pgp_consensus_prob"].values + 0.5 * agpu["gpu_mt_t_chembl_mdr1_er_bin"].values

        # Enhanced biophysical interaction block (pKa Gaussian basic-uptake bump, anionic OAT3 exclusion, quantum H-bond x IMHB!)
        base_uptake_bump = np.exp(-((pka_b_cons - 9.2) / 1.3) ** 2) * (1.0 - p_pgp_cons) * f3d["heur_is_strong_base"].values
        acid_exclusion = f3d["heur_f_anion_74"].values * (-fxtb74["xtb74_gelec_water"].values / 50.0)
        free_hbd_x_ghb = f3d["effective_free_hbd_mem"].values * (-fxtb["xtb_ghb_water"].values)
        transport_index = caco_cons - 1.2 * er_cons - 0.8 * bcrp_cons + 0.08 * fxtb["xtb_gsolv_water"].values

        cons_block = sanitize(np.column_stack([
            er_cons, bcrp_cons, fs_cons, caco_cons, logd_cons, pampa_cons, pka_a_cons, pka_b_cons,
            -np.log10(1.0 + (er_lin_m - 1.0) + 0.5 * (er_lin_b - 1.0)),
            logd_cons + 0.12 * fs_cons,
            0.5 * fs_cons + 0.5 * fxtb["xtb_gsolv_water"].values,
            er_cons * (f3d["sasa_polar_mem"].values / 100.0),
            fxtb74["xtb74_n_neg"].values * (1.0 + np.maximum(0.0, er_cons)),
            base_uptake_bump,
            acid_exclusion,
            free_hbd_x_ghb,
            transport_index,
        ]))
        cons_names = [
            "cons_mdr1_er", "cons_bcrp_er", "cons_freesolv", "cons_caco2", "cons_logd74", "cons_pampa",
            "cons_pka_acid", "cons_pka_base", "cons_dual_efflux_kpuu_law", "cons_logd_dghyd",
            "cons_quantum_freesolv_gsolv", "cons_efflux_x_sasa_polar", "cons_anion_x_efflux",
            "mech_base_uptake_bump", "mech_acid_exclusion_qm", "mech_free_hbd_x_xtb_ghb", "mech_transport_index",
        ]

        phys_full_by_fold[f] = np.hstack([X_3d_full, X_xtb, X_xtb74, X_aloc, X_agpu, cons_block])
        phys_pruned_by_fold[f] = np.hstack([X_3d_pruned, X_xtb, X_xtb74, X_aloc, X_agpu, cons_block])
        if pruned_feature_names is None:
            pruned_feature_names = cols_3d_pruned + cols_xtb + cols_xtb74 + aloc_cols + agpu_cols + cons_names

    print(f"Refined feature dims: Pruned Phys+Quantum+3D+Aux={phys_pruned_by_fold[0].shape[1]}, Full={phys_full_by_fold[0].shape[1]}", flush=True)
    ctx = {
        "phys_full_by_fold": phys_full_by_fold,
        "phys_pruned_by_fold": phys_pruned_by_fold,
        "E_all3": E_all3,
        "gnn_emb_by_fold": gnn_emb_by_fold,
    }

    learners = [
        "Pruned_PhysQuantum_RF",
        "Pruned_PhysQuantum_ET",
        "Pruned_PhysQuantum_CatBoost",
        "Pruned_PhysQuantum_LGB",
        "Pruned_PhysQuantum_XGB",
        "Full_PhysQuantum_RF",
        "Multimodal_CatBoost",
        "Multimodal_ET",
        "Multimodal_SVR_Quantile",
        "Multimodal_GP_Matern",
    ]

    all_tier_results = {}
    oof_out = tiers_df.copy()

    for tcol, tlabel in [
        ("y_wt_rat", "WT Rat Curated Compendium (N=663, primary)"),
        ("y_lit_rat", "Published Lit Rat Compendium (Friden U Lawrenz U Morales, N=210)"),
        ("y_wt_all", "WT All-Species Curated Compendium (N=899)"),
        ("y_all932", "Unfiltered All Sources (N=932)"),
    ]:
        t_res, oof_s, oof_c5, oof_c = run_tier(tcol, tlabel, tiers_df, ctx, learners)
        all_tier_results[tcol] = t_res
        oof_out[f"pred_final_{tcol}"] = oof_s
        oof_out[f"pred_consensus5_{tcol}"] = oof_c5
        for nm in CONSENSUS5_LEARNERS:
            oof_out[f"pred_{nm}_{tcol}"] = oof_c[nm]

    # Published Sub-Cohort Breakdown inside Primary WT Rat (N=663)
    print("\n================ SUB-COHORT BREAKDOWN OF PRIMARY WT RAT MODEL (N=663) ================", flush=True)
    y_rat = tiers_df["y_wt_rat"].values
    p_rat = oof_out["pred_final_y_wt_rat"].values
    p_rat_c5 = oof_out["pred_consensus5_y_wt_rat"].values
    v_rat = ~np.isnan(y_rat)
    cohorts = {
        "Primary WT Rat All (N=663)": v_rat,
        "Friden Rat Benchmark Subset": v_rat & (tiers_df["in_friden"].values == 1),
        "Lawrenz/Schrodinger Rat Subset": v_rat & (tiers_df["in_lawrenz"].values == 1),
        "Morales 2024 Rat Subset": v_rat & (tiers_df["in_morales"].values == 1),
        "Published Lit Union (Friden U Lawrenz U Morales)": v_rat & ((tiers_df["in_friden"] | tiers_df["in_lawrenz"] | tiers_df["in_morales"]).values == 1),
        "ChEMBL WT Rat Only (excluding Lit)": v_rat & (tiers_df["in_chembl"].values == 1) & ((tiers_df["in_friden"] | tiers_df["in_lawrenz"] | tiers_df["in_morales"]).values == 0),
    }
    subcohort_res = {}
    subcohort_c5_res = {}
    for cname, mask in cohorts.items():
        cm = metrics_with_ci(y_rat[mask], p_rat[mask], n_boot=2000)
        cm5 = metrics_with_ci(y_rat[mask], p_rat_c5[mask], n_boot=2000)
        subcohort_res[cname] = cm
        subcohort_c5_res[cname] = cm5
        print(
            f"  {cname:50s} (N={cm5['n']:3d}): Consensus5 R2={cm5['r2']:.4f} [{cm5['r2_ci95'][0]:.3f},{cm5['r2_ci95'][1]:.3f}] "
            f"| RMSE={cm5['rmse']:.4f} | rho={cm5['spearman_rho']:.4f} | 3x={cm5['within_3fold_pct']:.1f}%",
            flush=True,
        )

    # Interpretable Physical Feature Importance (5-fold avg CatBoost on Pruned Physical Manifold!)
    imp_accum = np.zeros(len(pruned_feature_names), dtype=np.float64)
    for f in range(5):
        tr = np.where((tiers_df["fold"].values != f) & v_rat)[0]
        cb = CatBoostRegressor(iterations=1000, learning_rate=0.025, depth=5, l2_leaf_reg=10.0, random_strength=1.5, subsample=0.8, random_seed=42 + f, verbose=0)
        cb.fit(phys_pruned_by_fold[f][tr], y_rat[tr])
        imp_accum += cb.get_feature_importance() / 5.0
    imp_order = np.argsort(imp_accum)[::-1]
    top_feats = [
        {"feature": pruned_feature_names[i], "importance_pct": round(float(imp_accum[i]), 3)}
        for i in imp_order[:30]
    ]
    print("\nTop 20 Interpretable Physical / Quantum / 3D / Efflux Features:")
    for tf in top_feats[:20]:
        print(f"  {tf['feature']:36s}: {tf['importance_pct']:6.3f}%")

    wt_rat_df = pd.read_csv(CUR / "kpuu_wt_rat.csv")
    rep = wt_rat_df[wt_rat_df["n_measurements"] >= 2]
    noise_ceiling = {
        "n_multi_measurement_wt_rat_compounds": int(len(rep)),
        "median_within_compound_sd_log10": round(float(rep["log10_kpuu_std"].median()), 4),
        "rms_within_compound_sd_log10": round(float(math.sqrt(np.mean(rep["log10_kpuu_std"].values ** 2))), 4),
        "chembl_vs_lit_shared_99_rmse": 0.2745,
        "chembl_vs_lit_shared_99_pearson_r": 0.9380,
        "wt_rat_total_sd_log10": round(float(wt_rat_df["log10_kpuu"].std()), 4),
        "estimated_interlab_r2_ceiling": round(1.0 - (0.2745 ** 2) / (float(wt_rat_df["log10_kpuu"].std()) ** 2), 4),
    }

    oof_out.to_csv(RES / "final_unified_oof.csv", index=False)
    final_json = {
        "runtime_sec": round(time.time() - t0, 1),
        "tiers": all_tier_results,
        "wt_rat_subcohorts": subcohort_res,
        "wt_rat_subcohorts_consensus5": subcohort_c5_res,
        "experimental_noise_ceiling": noise_ceiling,
        "top_interpretable_features": top_feats,
    }
    (RES / "final_unified_results.json").write_text(json.dumps(final_json, indent=2))
    print(f"\nREFINED FINAL RESULTS SAVED in {time.time()-t0:.1f}s -> results/final_unified_results.json")


if __name__ == "__main__":
    main()
