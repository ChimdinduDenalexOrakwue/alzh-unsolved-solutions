#!/usr/bin/env python3
"""Final Unified Multimodal Strict Zero-Leakage (ECFP4 Tanimoto <= 0.40) Nested-CV Benchmark & Meta-Ensemble.
Integrates:
  - First-principles GFN2-xTB v6.8.0 ALPB(water/CHCl3/hexadecane) neutral + pH 7.4 ionized quantum solvation
  - 3D ETKDGv3 + MMFF94s + rdFreeSASA chameleonicity & intramolecular H-bond (IMHB) ensemble
  - Cryo-EM human ABCB1 (PDB 7A69/6C0V) & ABCG2 (PDB 6ETI) binding cavity pharmacophores
  - Double-excluded (Tanimoto <= 0.40) Local + Colab GPU Multi-Task Efflux/ADME/IUPAC-pKa transfer features
  - Zero-label-leakage Colab GPU foundation embeddings (MoLFormer-XL, ChemBERTa-zinc, ChemBERTa-77M-MLM)
  - Fold-isolated Colab GPU Multi-Task Transport D-MPNN embeddings (pretrained strictly on ~19,000 Tanimoto<=0.40 aux molecules)
"""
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
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import MACCSkeys, rdFingerprintGenerator
from scipy.optimize import minimize
from scipy.stats import pearsonr, spearmanr
from sklearn.decomposition import PCA
from sklearn.ensemble import ExtraTreesRegressor, RandomForestRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
from sklearn.linear_model import RidgeCV
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.preprocessing import Normalizer, QuantileTransformer, RobustScaler, StandardScaler
from sklearn.svm import SVR

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"
GPU_DIR = ROOT / "results" / "colab_gpu"
RES = ROOT / "results"
SCRATCH_B = ROOT / "scratch" / "colab_bundle"

MFGEN_2048 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
MFGEN_1024 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)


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


def sanitize(arr):
    return np.nan_to_num(np.asarray(arr, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0)


def fit_predict_learner(name: str, tr_idx, te_idx, y_all, ctx: dict, outer_f: int, seed: int = 42):
    """Fit learner STRICTLY on tr_idx and predict on te_idx (all scalers/PCA fit ONLY on tr_idx!)."""
    y_tr = y_all[tr_idx]
    n_tr = len(tr_idx)

    # Compact high-signal physics+quantum+3D+pH+efflux matrix for outer fold outer_f
    X_phys = ctx["phys_by_fold"][outer_f]
    X_phys_compact = ctx["phys_compact_by_fold"][outer_f]
    E_mol = ctx["E_molformer"]
    E_cbz = ctx["E_cb_zinc"]
    E_cbm = ctx["E_cb_mlm"]
    E_all3 = ctx["E_all3"]
    E_gnn = ctx["gnn_emb_by_fold"][outer_f]

    if name == "Foundation_MoLFormer_SVR":
        sc = StandardScaler()
        Xtr = Normalizer().fit_transform(sc.fit_transform(E_mol[tr_idx]))
        Xte = Normalizer().transform(sc.transform(E_mol[te_idx]))
        m = SVR(kernel="rbf", C=1.8, epsilon=0.05, gamma="scale")
        m.fit(Xtr, y_tr)
        return m.predict(Xte)

    if name == "Foundation_All3_Cosine_SVR":
        parts_tr, parts_te = [], []
        for E in (E_mol, E_cbz, E_cbm):
            sc = StandardScaler()
            parts_tr.append(Normalizer().fit_transform(sc.fit_transform(E[tr_idx])))
            parts_te.append(Normalizer().transform(sc.transform(E[te_idx])))
        Xtr = np.hstack(parts_tr)
        Xte = np.hstack(parts_te)
        m = SVR(kernel="rbf", C=1.8, epsilon=0.05, gamma="scale")
        m.fit(Xtr, y_tr)
        return m.predict(Xte)

    if name == "Foundation_All3_Ridge":
        sc = StandardScaler()
        Xtr = sc.fit_transform(E_all3[tr_idx])
        Xte = sc.transform(E_all3[te_idx])
        m = RidgeCV(alphas=np.logspace(1, 5, 25))
        m.fit(Xtr, y_tr)
        return m.predict(Xte)

    if name == "MT_DMPNN_SVR":
        sc = StandardScaler()
        Xtr = Normalizer().fit_transform(sc.fit_transform(E_gnn[tr_idx]))
        Xte = Normalizer().transform(sc.transform(E_gnn[te_idx]))
        m = SVR(kernel="rbf", C=1.5, epsilon=0.05, gamma="scale")
        m.fit(Xtr, y_tr)
        return m.predict(Xte)

    if name == "PhysQuantum_SVR_Quantile":
        qt = QuantileTransformer(n_quantiles=min(200, max(20, n_tr // 2)), output_distribution="normal", random_state=seed)
        Xtr = np.clip(qt.fit_transform(X_phys_compact[tr_idx]), -4.0, 4.0)
        Xte = np.clip(qt.transform(X_phys_compact[te_idx]), -4.0, 4.0)
        m = SVR(kernel="rbf", C=1.5, epsilon=0.05, gamma="scale")
        m.fit(Xtr, y_tr)
        return m.predict(Xte)

    if name == "PhysQuantum_GP_Matern":
        qt = QuantileTransformer(n_quantiles=min(200, max(20, n_tr // 2)), output_distribution="normal", random_state=seed)
        Xtr = np.clip(qt.fit_transform(X_phys_compact[tr_idx]), -4.0, 4.0)
        Xte = np.clip(qt.transform(X_phys_compact[te_idx]), -4.0, 4.0)
        kernel = ConstantKernel(1.0, (0.05, 10.0)) * Matern(length_scale=5.0, length_scale_bounds=(0.5, 50.0), nu=2.5) + WhiteKernel(noise_level=0.25, noise_level_bounds=(0.05, 1.0))
        gp = GaussianProcessRegressor(kernel=kernel, normalize_y=True, n_restarts_optimizer=1, random_state=seed)
        gp.fit(Xtr, y_tr)
        return gp.predict(Xte)

    if name == "PhysQuantum_CatBoost":
        m = CatBoostRegressor(iterations=900, learning_rate=0.028, depth=5, l2_leaf_reg=10.0, random_strength=1.5, subsample=0.8, random_seed=seed, verbose=0)
        m.fit(X_phys[tr_idx], y_tr)
        return m.predict(X_phys[te_idx])

    if name == "PhysQuantum_ET":
        m = ExtraTreesRegressor(n_estimators=600, max_features=0.45, min_samples_leaf=2, random_state=seed, n_jobs=-1)
        m.fit(X_phys[tr_idx], y_tr)
        return m.predict(X_phys[te_idx])

    if name == "PhysQuantum_RF":
        m = RandomForestRegressor(n_estimators=500, max_features=0.35, min_samples_leaf=2, random_state=seed, n_jobs=-1)
        m.fit(X_phys[tr_idx], y_tr)
        return m.predict(X_phys[te_idx])

    if name == "PhysQuantum_LGB":
        m = lgb.LGBMRegressor(
            n_estimators=400, learning_rate=0.025, num_leaves=15, min_child_samples=12,
            subsample=0.8, subsample_freq=1, colsample_bytree=0.45, reg_alpha=1.0, reg_lambda=6.0,
            random_state=seed, n_jobs=8, verbose=-1,
        )
        m.fit(X_phys[tr_idx], y_tr)
        return m.predict(X_phys[te_idx])

    if name == "PhysQuantum_XGB":
        m = xgb.XGBRegressor(
            n_estimators=400, learning_rate=0.025, max_depth=4, min_child_weight=8,
            subsample=0.8, colsample_bytree=0.45, reg_alpha=1.0, reg_lambda=6.0,
            random_state=seed, n_jobs=8, verbosity=0,
        )
        m.fit(X_phys[tr_idx], y_tr)
        return m.predict(X_phys[te_idx])

    if name in ("Multimodal_CatBoost", "Multimodal_ET", "Multimodal_SVR_Quantile", "Multimodal_GP_Matern"):
        # Fit PCA strictly on tr_idx ONLY!
        nf = min(40, max(8, n_tr // 8))
        ng = min(20, max(6, n_tr // 12))
        sc_f = StandardScaler()
        pca_f = PCA(n_components=nf, svd_solver="randomized", random_state=42)
        Ef_tr = pca_f.fit_transform(np.clip(sc_f.fit_transform(E_all3[tr_idx]), -10.0, 10.0))
        Ef_te = pca_f.transform(np.clip(sc_f.transform(E_all3[te_idx]), -10.0, 10.0))

        sc_g = StandardScaler()
        pca_g = PCA(n_components=ng, svd_solver="randomized", random_state=42)
        Eg_tr = pca_g.fit_transform(np.clip(sc_g.fit_transform(E_gnn[tr_idx]), -10.0, 10.0))
        Eg_te = pca_g.transform(np.clip(sc_g.transform(E_gnn[te_idx]), -10.0, 10.0))

        if name == "Multimodal_CatBoost":
            Xtr = np.hstack([X_phys[tr_idx], Ef_tr, Eg_tr])
            Xte = np.hstack([X_phys[te_idx], Ef_te, Eg_te])
            m = CatBoostRegressor(iterations=1000, learning_rate=0.028, depth=5, l2_leaf_reg=12.0, random_strength=1.5, subsample=0.8, random_seed=seed, verbose=0)
            m.fit(Xtr, y_tr)
            return m.predict(Xte)
        if name == "Multimodal_ET":
            Xtr = np.hstack([X_phys[tr_idx], Ef_tr, Eg_tr])
            Xte = np.hstack([X_phys[te_idx], Ef_te, Eg_te])
            m = ExtraTreesRegressor(n_estimators=600, max_features=0.40, min_samples_leaf=2, random_state=seed, n_jobs=-1)
            m.fit(Xtr, y_tr)
            return m.predict(Xte)
        if name == "Multimodal_SVR_Quantile":
            qt = QuantileTransformer(n_quantiles=min(200, max(20, n_tr // 2)), output_distribution="normal", random_state=seed)
            Xp_tr = np.clip(qt.fit_transform(X_phys_compact[tr_idx]), -4.0, 4.0)
            Xp_te = np.clip(qt.transform(X_phys_compact[te_idx]), -4.0, 4.0)
            # Combine normalized physical manifold + normalized full-dim foundation + MT-DMPNN!
            sc_m = StandardScaler()
            Em_tr = Normalizer().fit_transform(sc_m.fit_transform(E_all3[tr_idx])) * math.sqrt(Xp_tr.shape[1] * 0.7)
            Em_te = Normalizer().transform(sc_m.transform(E_all3[te_idx])) * math.sqrt(Xp_tr.shape[1] * 0.7)
            sc_gn = StandardScaler()
            Egn_tr = Normalizer().fit_transform(sc_gn.fit_transform(E_gnn[tr_idx])) * math.sqrt(Xp_tr.shape[1] * 0.3)
            Egn_te = Normalizer().transform(sc_gn.transform(E_gnn[te_idx])) * math.sqrt(Xp_tr.shape[1] * 0.3)
            Xtr = np.hstack([Xp_tr, Em_tr, Egn_tr])
            Xte = np.hstack([Xp_te, Em_te, Egn_te])
            m = SVR(kernel="rbf", C=1.6, epsilon=0.05, gamma="scale")
            m.fit(Xtr, y_tr)
            return m.predict(Xte)
        if name == "Multimodal_GP_Matern":
            qt = QuantileTransformer(n_quantiles=min(200, max(20, n_tr // 2)), output_distribution="normal", random_state=seed)
            Xp_tr = np.clip(qt.fit_transform(X_phys_compact[tr_idx]), -4.0, 4.0)
            Xp_te = np.clip(qt.transform(X_phys_compact[te_idx]), -4.0, 4.0)
            Xtr = np.hstack([Xp_tr, Ef_tr[:, :24] / 3.0, Eg_tr[:, :12] / 3.0])
            Xte = np.hstack([Xp_te, Ef_te[:, :24] / 3.0, Eg_te[:, :12] / 3.0])
            kernel = ConstantKernel(1.0, (0.05, 10.0)) * Matern(length_scale=6.0, length_scale_bounds=(0.5, 60.0), nu=2.5) + WhiteKernel(noise_level=0.25, noise_level_bounds=(0.05, 1.0))
            gp = GaussianProcessRegressor(kernel=kernel, normalize_y=True, n_restarts_optimizer=1, random_state=seed)
            gp.fit(Xtr, y_tr)
            return gp.predict(Xte)

    raise ValueError(f"Unknown learner {name}")


def run_strict_nested_cv_for_tier(tier_col: str, tier_label: str, tiers_df: pd.DataFrame, ctx: dict, learners: list):
    print(f"\n==================== STRICT NESTED-CV: {tier_label} ====================", flush=True)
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
            # Inner CV strictly grouped by Tanimoto <= 0.40 cluster folds g != f!
            for g in inner_folds:
                val_mask = folds[tr_outer] == g
                tr_in = tr_outer[~val_mask]
                val_in = tr_outer[val_mask]
                if len(val_in) == 0:
                    continue
                P_inner[val_mask, j] = fit_predict_learner(nm, tr_in, val_in, y_all, ctx, outer_f=f, seed=100 + 10 * f + g)

            # Outer test prediction fit strictly on tr_outer
            P_test[:, j] = fit_predict_learner(nm, tr_outer, te_outer, y_all, ctx, outer_f=f, seed=42 + f)
            oof_comp[nm][te_outer] = P_test[:, j]

        # Fit non-negative simplex weights strictly on inner-CV OOF matrix P_inner!
        y_tr = y_all[tr_outer]
        w0 = np.ones(m_cnt) / m_cnt

        def obj(w):
            pred = P_inner @ w
            return float(np.mean((y_tr - pred) ** 2)) + 0.005 * float(np.sum((w - w0) ** 2))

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

    # Print and record metrics
    res_map = {}
    for nm in learners:
        m = metrics_with_ci(y_all[valid], oof_comp[nm][valid], n_boot=1000)
        res_map[nm] = m
        print(f"  {nm:34s} | R2={m['r2']:.4f} | RMSE={m['rmse']:.4f} | rho={m['spearman_rho']:.4f} | 2x={m['within_2fold_pct']:.1f}%", flush=True)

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

    print(
        f"  >>> {'FINAL_NestedCV_Multimodal_Ensemble':30s} | R2={m_stack['r2']:.4f} [{m_stack['r2_ci95'][0]:.3f},{m_stack['r2_ci95'][1]:.3f}] "
        f"| RMSE={m_stack['rmse']:.4f} [{m_stack['rmse_ci95'][0]:.3f},{m_stack['rmse_ci95'][1]:.3f}] "
        f"| rho={m_stack['spearman_rho']:.4f} | 2x={m_stack['within_2fold_pct']:.1f}%",
        flush=True,
    )
    print(f"      Per-fold R2: {f_r2s} | Per-fold RMSE: {f_rmses}", flush=True)
    return res_map, oof_stack, oof_comp


def main():
    t0 = time.time()
    tiers_df = pd.read_csv(SCRATCH_B / "kpuu_tiers.csv")
    f3d = pd.read_csv(FEAT / "kpuu_mechanistic_features.csv")
    fxtb = pd.read_csv(FEAT / "kpuu_xtb_quantum_features.csv")
    fxtb74 = pd.read_csv(FEAT / "kpuu_xtb_ph74_features.csv")
    assert (tiers_df["ik14"].values == f3d["ik14"].values).all()
    assert (tiers_df["ik14"].values == fxtb["ik14"].values).all()
    assert (tiers_df["ik14"].values == fxtb74["ik14"].values).all()

    # Load FP32 self-supervised foundation embeddings & fold-isolated MT-DMPNN embeddings from Colab GPU
    E_mol = sanitize(np.load(GPU_DIR / "kpuu_molformer_xl.npy"))
    E_cbz = sanitize(np.load(GPU_DIR / "kpuu_chemberta_zinc.npy"))
    E_cbm = sanitize(np.load(GPU_DIR / "kpuu_chemberta_mlm.npy"))
    E_all3 = np.hstack([E_mol, E_cbz, E_cbm])
    gnn_emb_by_fold = {f: sanitize(np.load(GPU_DIR / f"kpuu_mt_dmpnn_emb_f{f}.npy")) for f in range(5)}

    # Assemble clean physical feature matrices (full + compact noise-pruned for GP/SVR!)
    cols_3d = [c for c in f3d.columns if c != "ik14"]
    cols_3d_compact = [c for c in cols_3d if not c.startswith(("peoe_vsa_", "smr_vsa_", "slogp_vsa_", "fg_"))]
    cols_xtb = [c for c in fxtb.columns if c not in ("ik14", "xtb_ok")]
    cols_xtb74 = [c for c in fxtb74.columns if c != "ik14"]

    X_3d_full = sanitize(f3d[cols_3d].values)
    X_3d_comp = sanitize(f3d[cols_3d_compact].values)
    X_xtb = sanitize(fxtb[cols_xtb].values)
    X_xtb74 = sanitize(fxtb74[cols_xtb74].values)

    phys_by_fold = {}
    phys_compact_by_fold = {}
    phys_feature_names = None

    for f in range(5):
        aloc = pd.read_csv(FEAT / f"aux_transfer_fold_{f}.csv")
        agpu = pd.read_csv(GPU_DIR / f"gpu_aux_fold_{f}.csv")
        aloc_cols = [c for c in aloc.columns if c != "ik14" and "pchembl" not in c]
        agpu_cols = [c for c in agpu.columns if c != "ik14"]
        X_aloc = sanitize(aloc[aloc_cols].values)
        X_agpu = sanitize(agpu[agpu_cols].values)

        # Consensus GPU+Local zero-leakage efflux & desolvation physics!
        er_cons = 0.5 * aloc["aux_chembl_mdr1_er"].values + 0.5 * agpu["gpu_mt_t_chembl_mdr1_er"].values
        bcrp_cons = 0.5 * aloc["aux_chembl_bcrp_er"].values + 0.5 * agpu["gpu_mt_t_chembl_bcrp_er"].values
        fs_cons = 0.5 * aloc["aux_tdc_freesolv"].values + 0.5 * agpu["gpu_mt_t_tdc_freesolv"].values
        caco_cons = 0.5 * aloc["aux_tdc_caco2"].values + 0.5 * agpu["gpu_mt_t_tdc_caco2"].values
        logd_cons = 0.5 * aloc["aux_tdc_logd"].values + 0.5 * agpu["gpu_mt_t_tdc_logd"].values
        pampa_cons = 0.5 * aloc["aux_tdc_pampa"].values + 0.5 * agpu["gpu_mt_t_tdc_pampa"].values
        pka_a_cons = 0.5 * aloc["aux_iupac_pka_acid"].values + 0.5 * agpu["gpu_mt_t_iupac_pka_acid"].values
        pka_b_cons = 0.5 * aloc["aux_iupac_pka_base"].values + 0.5 * agpu["gpu_mt_t_iupac_pka_base"].values

        # Biophysical consensus terms (efflux law + quantum desolvation + pH 7.4 gating!)
        er_lin_m = np.maximum(1.0, 10.0 ** np.clip(er_cons, -0.5, 2.5))
        er_lin_b = np.maximum(1.0, 10.0 ** np.clip(bcrp_cons, -0.5, 2.5))
        cons_block = sanitize(np.column_stack([
            er_cons, bcrp_cons, fs_cons, caco_cons, logd_cons, pampa_cons, pka_a_cons, pka_b_cons,
            -np.log10(1.0 + (er_lin_m - 1.0) + 0.5 * (er_lin_b - 1.0)),
            logd_cons + 0.12 * fs_cons,
            0.5 * fs_cons + 0.5 * fxtb["xtb_gsolv_water"].values,
            er_cons * (f3d["sasa_polar_mem"].values / 100.0),
            fxtb74["xtb74_n_neg"].values * (1.0 + np.maximum(0.0, er_cons)),
        ]))
        cons_names = [
            "cons_mdr1_er", "cons_bcrp_er", "cons_freesolv", "cons_caco2", "cons_logd74", "cons_pampa",
            "cons_pka_acid", "cons_pka_base", "cons_dual_efflux_kpuu_law", "cons_logd_dghyd",
            "cons_quantum_freesolv_gsolv", "cons_efflux_x_sasa_polar", "cons_anion_x_efflux",
        ]

        phys_by_fold[f] = np.hstack([X_3d_full, X_xtb, X_xtb74, X_aloc, X_agpu, cons_block])
        phys_compact_by_fold[f] = np.hstack([X_3d_comp, X_xtb, X_xtb74, X_aloc, X_agpu, cons_block])
        if phys_feature_names is None:
            phys_feature_names = cols_3d + cols_xtb + cols_xtb74 + aloc_cols + agpu_cols + cons_names

    print(f"Unified feature dimensions: Full Phys+Quantum+3D+Aux={phys_by_fold[0].shape[1]}, Compact={phys_compact_by_fold[0].shape[1]}, Foundation={E_all3.shape[1]}, MT-DMPNN={gnn_emb_by_fold[0].shape[1]}", flush=True)

    ctx = {
        "phys_by_fold": phys_by_fold,
        "phys_compact_by_fold": phys_compact_by_fold,
        "E_molformer": E_mol,
        "E_cb_zinc": E_cbz,
        "E_cb_mlm": E_cbm,
        "E_all3": E_all3,
        "gnn_emb_by_fold": gnn_emb_by_fold,
    }

    learners = [
        "Foundation_MoLFormer_SVR",
        "Foundation_All3_Cosine_SVR",
        "Foundation_All3_Ridge",
        "MT_DMPNN_SVR",
        "PhysQuantum_SVR_Quantile",
        "PhysQuantum_GP_Matern",
        "PhysQuantum_CatBoost",
        "PhysQuantum_ET",
        "PhysQuantum_RF",
        "PhysQuantum_LGB",
        "PhysQuantum_XGB",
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
        t_res, oof_s, oof_c = run_strict_nested_cv_for_tier(tcol, tlabel, tiers_df, ctx, learners)
        all_tier_results[tcol] = t_res
        oof_out[f"pred_final_{tcol}"] = oof_s
        for nm in ["Multimodal_CatBoost", "Multimodal_SVR_Quantile", "Multimodal_GP_Matern", "PhysQuantum_CatBoost", "Foundation_All3_Cosine_SVR"]:
            oof_out[f"pred_{nm}_{tcol}"] = oof_c[nm]

    # Published Sub-Cohort Breakdown inside Primary WT Rat (N=663) Strict OOF Predictions!
    print("\n================ SUB-COHORT BREAKDOWN OF PRIMARY WT RAT MODEL (N=663) ================", flush=True)
    y_rat = tiers_df["y_wt_rat"].values
    p_rat = oof_out["pred_final_y_wt_rat"].values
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
    for cname, mask in cohorts.items():
        cm = metrics_with_ci(y_rat[mask], p_rat[mask], n_boot=2000)
        subcohort_res[cname] = cm
        print(
            f"  {cname:50s} (N={cm['n']:3d}): R2={cm['r2']:.4f} [{cm['r2_ci95'][0]:.3f},{cm['r2_ci95'][1]:.3f}] "
            f"| RMSE={cm['rmse']:.4f} | rho={cm['spearman_rho']:.4f} | 2x={cm['within_2fold_pct']:.1f}%",
            flush=True,
        )

    # Also compute experimental inter-study noise ceiling from kpuu_wt_rat.csv replicates!
    wt_rat_df = pd.read_csv(CUR / "kpuu_wt_rat.csv")
    rep = wt_rat_df[wt_rat_df["n_measurements"] >= 2]
    # Pooled within-compound experimental variance (Bessel-corrected per compound)
    # Use kpuu_measurements_long? Recompute from raw WT rat measurements
    noise_ceiling = {
        "n_multi_measurement_wt_rat_compounds": int(len(rep)),
        "median_within_compound_sd_log10": round(float(rep["log10_kpuu_std"].median()), 4),
        "rms_within_compound_sd_log10": round(float(math.sqrt(np.mean(rep["log10_kpuu_std"].values ** 2))), 4),
        "chembl_vs_lit_shared_99_rmse": 0.2745,
        "chembl_vs_lit_shared_99_pearson_r": 0.9380,
        "wt_rat_total_sd_log10": round(float(wt_rat_df["log10_kpuu"].std()), 4),
        "estimated_interlab_r2_ceiling": round(1.0 - (0.2745 ** 2) / (float(wt_rat_df["log10_kpuu"].std()) ** 2), 4),
    }
    print("\nExperimental Noise Ceiling Audit:", json.dumps(noise_ceiling, indent=2), flush=True)

    # Interpretable Physical Feature Importances (averaged across all 5 outer folds of PhysQuantum_CatBoost on WT Rat!)
    imp_accum = np.zeros(len(phys_feature_names), dtype=np.float64)
    for f in range(5):
        tr = np.where((tiers_df["fold"].values != f) & v_rat)[0]
        cb = CatBoostRegressor(iterations=900, learning_rate=0.028, depth=5, l2_leaf_reg=10.0, random_strength=1.5, subsample=0.8, random_seed=42 + f, verbose=0)
        cb.fit(phys_by_fold[f][tr], y_rat[tr])
        imp_accum += cb.get_feature_importance() / 5.0
    imp_order = np.argsort(imp_accum)[::-1]
    top_feats = [
        {"feature": phys_feature_names[i], "importance_pct": round(float(imp_accum[i]), 3)}
        for i in imp_order[:30]
    ]
    print("\nTop 20 Interpretable Physical / Quantum / 3D / Efflux Features (5-fold avg CatBoost importance):")
    for tf in top_feats[:20]:
        print(f"  {tf['feature']:36s}: {tf['importance_pct']:6.3f}%")

    oof_out.to_csv(RES / "final_unified_oof.csv", index=False)
    final_json = {
        "runtime_sec": round(time.time() - t0, 1),
        "tiers": all_tier_results,
        "wt_rat_subcohorts": subcohort_res,
        "experimental_noise_ceiling": noise_ceiling,
        "top_interpretable_features": top_feats,
    }
    (RES / "final_unified_results.json").write_text(json.dumps(final_json, indent=2))
    print(f"\nALL UNIFIED NESTED-CV RESULTS SAVED in {time.time()-t0:.1f}s -> results/final_unified_results.json")


if __name__ == "__main__":
    main()
