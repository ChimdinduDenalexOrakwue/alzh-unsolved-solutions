#!/usr/bin/env python3
"""Strict zero-leakage 5-fold (max ECFP4 Tanimoto <= 0.40) benchmark of 2D baselines vs 3D chameleonicity + pH 7.4 + zero-leakage efflux transfer models."""
import json
import math
import time
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
import xgboost as xgb
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import MACCSkeys, rdFingerprintGenerator
from scipy.optimize import minimize
from scipy.stats import pearsonr, spearmanr
from sklearn.ensemble import ExtraTreesRegressor, HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import ElasticNetCV, Ridge, RidgeCV
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import QuantileTransformer, RobustScaler, StandardScaler
from sklearn.svm import SVR

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT_DIR = ROOT / "data" / "features"
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

MFGEN_2048 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
MFGEN_COUNT = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)


def calc_metrics(y_true, y_pred, n_boot=2000, seed=42):
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    r2 = float(r2_score(y_true, y_pred))
    rmse = float(math.sqrt(mean_squared_error(y_true, y_pred)))
    mae = float(mean_absolute_error(y_true, y_pred))
    pr = float(pearsonr(y_true, y_pred)[0]) if np.std(y_pred) > 1e-12 else 0.0
    sr = float(spearmanr(y_true, y_pred)[0]) if np.std(y_pred) > 1e-12 else 0.0
    within_2x = float(np.mean(np.abs(y_true - y_pred) <= math.log10(2.0)))
    within_3x = float(np.mean(np.abs(y_true - y_pred) <= math.log10(3.0)))

    rng = np.random.default_rng(seed)
    n = len(y_true)
    b_r2, b_rmse, b_sr = [], [], []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yt, yp = y_true[idx], y_pred[idx]
        b_r2.append(r2_score(yt, yp))
        b_rmse.append(math.sqrt(mean_squared_error(yt, yp)))
        b_sr.append(spearmanr(yt, yp)[0] if np.std(yp) > 1e-12 else 0.0)

    return {
        "n": int(n),
        "r2": round(r2, 4),
        "r2_ci95": [round(float(np.percentile(b_r2, 2.5)), 4), round(float(np.percentile(b_r2, 97.5)), 4)],
        "rmse": round(rmse, 4),
        "rmse_ci95": [round(float(np.percentile(b_rmse, 2.5)), 4), round(float(np.percentile(b_rmse, 97.5)), 4)],
        "mae": round(mae, 4),
        "pearson_r": round(pr, 4),
        "spearman_rho": round(sr, 4),
        "spearman_ci95": [round(float(np.percentile(b_sr, 2.5)), 4), round(float(np.percentile(b_sr, 97.5)), 4)],
        "within_2fold_pct": round(100.0 * within_2x, 2),
        "within_3fold_pct": round(100.0 * within_3x, 2),
    }


def make_model(kind: str, seed: int = 42):
    if kind == "ridge":
        return Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("sc", StandardScaler()),
            ("m", RidgeCV(alphas=np.logspace(-1, 5, 25))),
        ])
    if kind == "enet":
        return Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("sc", StandardScaler()),
            ("m", ElasticNetCV(l1_ratio=[0.1, 0.3, 0.5, 0.8], alphas=np.logspace(-3, 1, 20), max_iter=3000, random_state=seed)),
        ])
    if kind == "svr":
        return Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("sc", RobustScaler()),
            ("m", SVR(kernel="rbf", C=1.5, epsilon=0.05, gamma="scale")),
        ])
    if kind == "svr_std":
        return Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("sc", StandardScaler()),
            ("m", SVR(kernel="rbf", C=1.5, epsilon=0.05, gamma="scale")),
        ])
    if kind == "rf":
        return RandomForestRegressor(n_estimators=400, max_features="sqrt", min_samples_leaf=2, random_state=seed, n_jobs=-1)
    if kind == "et":
        return ExtraTreesRegressor(n_estimators=500, max_features=0.5, min_samples_leaf=2, random_state=seed, n_jobs=-1)
    if kind == "lgb":
        return lgb.LGBMRegressor(
            n_estimators=350,
            learning_rate=0.03,
            num_leaves=15,
            min_child_samples=15,
            subsample=0.8,
            subsample_freq=1,
            colsample_bytree=0.55,
            reg_alpha=1.0,
            reg_lambda=5.0,
            random_state=seed,
            n_jobs=8,
            verbose=-1,
        )
    if kind == "xgb":
        return xgb.XGBRegressor(
            n_estimators=350,
            learning_rate=0.03,
            max_depth=4,
            min_child_weight=8,
            subsample=0.8,
            colsample_bytree=0.55,
            reg_alpha=1.0,
            reg_lambda=5.0,
            random_state=seed,
            n_jobs=8,
            verbosity=0,
        )
    if kind == "hgb":
        return HistGradientBoostingRegressor(
            max_iter=300,
            learning_rate=0.035,
            max_leaf_nodes=15,
            min_samples_leaf=18,
            l2_regularization=5.0,
            random_state=seed,
        )
    if kind == "mlp":
        return Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("sc", StandardScaler()),
            ("m", MLPRegressor(hidden_layer_sizes=(128, 64), alpha=1.5, learning_rate_init=1e-3, max_iter=500, early_stopping=True, validation_fraction=0.15, random_state=seed)),
        ])
    raise ValueError(kind)


def split_feature_groups(f3d_df: pd.DataFrame):
    cols = [c for c in f3d_df.columns if c != "ik14"]
    ph_cols = [c for c in cols if c.startswith("heur_") or c.startswith("fg_")]
    c3d_prefixes = (
        "conf_", "sasa_", "delta_sasa_", "tpsa_minus_", "dg_solv_", "ddg_",
        "imhb_", "effective_free_hbd", "dipole_", "delta_dipole_", "amphi_",
        "mol_vol_3d", "cs_area_", "bbox_", "rg_", "delta_rg_", "npr", "asphericity",
        "eccentricity", "spherocity", "pbf_", "seelig_", "abcb1_", "abcg2_",
    )
    cols_3d = [c for c in cols if c.startswith(c3d_prefixes)]
    cols_2d = [c for c in cols if c not in ph_cols and c not in cols_3d]
    return cols_2d, ph_cols, cols_3d


def eval_feature_set(get_X_for_fold, y, folds, model_kind: str, label: str):
    n = len(y)
    oof = np.zeros(n, dtype=np.float64)
    fold_r2s, fold_rmses = [], []
    for f in range(5):
        te = np.where(folds == f)[0]
        tr = np.where(folds != f)[0]
        X_f = get_X_for_fold(f)
        m = make_model(model_kind, seed=42 + f)
        m.fit(X_f[tr], y[tr])
        pred = m.predict(X_f[te])
        oof[te] = pred
        fold_r2s.append(float(r2_score(y[te], pred)))
        fold_rmses.append(float(math.sqrt(mean_squared_error(y[te], pred))))
    res = calc_metrics(y, oof)
    res["fold_r2_mean"] = round(float(np.mean(fold_r2s)), 4)
    res["fold_r2_std"] = round(float(np.std(fold_r2s)), 4)
    res["fold_rmse_mean"] = round(float(np.mean(fold_rmses)), 4)
    res["fold_rmse_std"] = round(float(np.std(fold_rmses)), 4)
    res["per_fold_r2"] = [round(x, 4) for x in fold_r2s]
    res["per_fold_rmse"] = [round(x, 4) for x in fold_rmses]
    print(
        f"  {label:52s} | R2={res['r2']:.4f} [{res['r2_ci95'][0]:.3f},{res['r2_ci95'][1]:.3f}] "
        f"| RMSE={res['rmse']:.4f} | rho={res['spearman_rho']:.4f} | 2x={res['within_2fold_pct']:.1f}%",
        flush=True,
    )
    return oof, res


def nested_cv_stack(get_X_map, y, folds, candidate_specs):
    """Strict nested-CV non-negative simplex stacking: meta-weights fit ONLY on inner-CV of each outer Train_f!"""
    n = len(y)
    m_cnt = len(candidate_specs)
    oof_final = np.zeros(n, dtype=np.float64)
    oof_components = {name: np.zeros(n, dtype=np.float64) for name, _, _ in candidate_specs}
    weights_per_fold = []

    for f in range(5):
        te_outer = np.where(folds == f)[0]
        tr_outer = np.where(folds != f)[0]
        inner_folds = [g for g in range(5) if g != f]

        # 1. Build inner-CV OOF matrix on tr_outer (size len(tr_outer) x m_cnt)
        P_inner = np.zeros((len(tr_outer), m_cnt), dtype=np.float64)
        P_test = np.zeros((len(te_outer), m_cnt), dtype=np.float64)

        for j, (name, feat_key, model_kind) in enumerate(candidate_specs):
            X_f = get_X_map[feat_key](f)
            # Inner CV strictly on tr_outer grouped by outer fold labels g != f (so inner splits ALSO obey Tanimoto <= 0.40!)
            for g in inner_folds:
                val_mask = folds[tr_outer] == g
                tr_in = tr_outer[~val_mask]
                val_in = tr_outer[val_mask]
                mod = make_model(model_kind, seed=100 + 10 * f + g)
                mod.fit(X_f[tr_in], y[tr_in])
                P_inner[val_mask, j] = mod.predict(X_f[val_in])

            # Fit full outer-train model for Test_f
            mod_full = make_model(model_kind, seed=42 + f)
            mod_full.fit(X_f[tr_outer], y[tr_outer])
            P_test[:, j] = mod_full.predict(X_f[te_outer])
            oof_components[name][te_outer] = P_test[:, j]

        # 2. Fit convex simplex weights w >= 0, sum(w) = 1 minimizing inner-CV MSE + light L2 entropy regularization
        y_tr = y[tr_outer]
        w0 = np.ones(m_cnt) / m_cnt

        def loss(w):
            pred = P_inner @ w
            return float(np.mean((y_tr - pred) ** 2)) + 0.002 * float(np.sum((w - w0) ** 2))

        res_opt = minimize(
            loss,
            w0,
            bounds=[(0.0, 1.0)] * m_cnt,
            constraints={"type": "eq", "fun": lambda w: np.sum(w) - 1.0},
            method="SLSQP",
        )
        w = res_opt.x / np.sum(res_opt.x)
        weights_per_fold.append({candidate_specs[j][0]: round(float(w[j]), 4) for j in range(m_cnt)})
        oof_final[te_outer] = P_test @ w

    return oof_final, oof_components, weights_per_fold


def main():
    t0 = time.time()
    master = pd.read_csv(CUR / "kpuu_master.csv")
    f3d_df = pd.read_csv(FEAT_DIR / "kpuu_mechanistic_features.csv")
    assert (master["ik14"].values == f3d_df["ik14"].values).all(), "Alignment mismatch!"

    y = master["log10_kpuu"].values.astype(np.float64)
    folds = master["fold"].values
    n = len(master)

    cols_2d, ph_cols, cols_3d = split_feature_groups(f3d_df)
    print(f"Feature groups: 2D={len(cols_2d)}, pH7.4/FG={len(ph_cols)}, 3D_Cham/CryoEM={len(cols_3d)}")

    # Compute 2D fingerprints (ECFP4 2048-bit + count 1024 + MACCS 167) for baseline comparison
    mols = [Chem.MolFromSmiles(s) for s in master["canonical_smiles"]]
    X_ecfp4 = np.vstack([MFGEN_2048.GetFingerprintAsNumPy(m).astype(np.float32) for m in mols])
    X_ecfp4_cnt = np.vstack([MFGEN_COUNT.GetCountFingerprintAsNumPy(m).astype(np.float32) for m in mols])
    X_maccs = np.zeros((n, 167), dtype=np.float32)
    for i, m in enumerate(mols):
        DataStructs.ConvertToNumpyArray(MACCSkeys.GenMACCSKeys(m), X_maccs[i])

    X_mpo = f3d_df[["cns_mpo"]].values.astype(np.float32)
    X_2d = f3d_df[cols_2d].values.astype(np.float32)
    X_2d_ph = f3d_df[cols_2d + ph_cols].values.astype(np.float32)
    X_2d_ph_3d = f3d_df[cols_2d + ph_cols + cols_3d].values.astype(np.float32)
    X_2d_fp = np.hstack([X_2d, X_maccs, X_ecfp4_cnt])

    # Load per-fold STRICT ZERO-LEAKAGE auxiliary transfer matrices
    aux_by_fold = {}
    aux_cols = None
    for f in range(5):
        adf = pd.read_csv(FEAT_DIR / f"aux_transfer_fold_{f}.csv")
        assert (adf["ik14"].values == master["ik14"].values).all()
        if aux_cols is None:
            aux_cols = [c for c in adf.columns if c != "ik14"]
        aux_by_fold[f] = adf[aux_cols].values.astype(np.float32)
    print(f"Zero-leakage Aux/Mechanistic transfer features: {len(aux_cols)}")

    # Feature accessor map (fold-indexed to keep strict zero-leakage isolation!)
    get_X_map = {
        "cns_mpo": lambda f: X_mpo,
        "ecfp4": lambda f: X_ecfp4,
        "2d_desc": lambda f: X_2d,
        "2d_fp": lambda f: X_2d_fp,
        "2d_ph": lambda f: X_2d_ph,
        "2d_ph_3d": lambda f: X_2d_ph_3d,
        "aux_only": lambda f: aux_by_fold[f],
        "mech_no_fp": lambda f: np.hstack([X_2d_ph_3d, aux_by_fold[f]]),
        "mech_plus_maccs": lambda f: np.hstack([X_2d_ph_3d, aux_by_fold[f], X_maccs]),
        "mech_plus_all_fp": lambda f: np.hstack([X_2d_ph_3d, aux_by_fold[f], X_maccs, X_ecfp4_cnt]),
    }

    print("\n================ 1. STRICT BASELINES (ECFP4 Tanimoto <= 0.40) ================")
    all_results = {}
    oof_store = {}
    for label, fkey, mkind in [
        ("Baseline: Pfizer CNS MPO (Linear)", "cns_mpo", "ridge"),
        ("Baseline: 2D ECFP4-2048 Ridge", "ecfp4", "ridge"),
        ("Baseline: 2D ECFP4-2048 RF", "ecfp4", "rf"),
        ("Baseline: 2D ECFP4-2048 LightGBM", "ecfp4", "lgb"),
        ("Baseline: 2D RDKit Descriptors RF", "2d_desc", "rf"),
        ("Baseline: 2D RDKit Descriptors LightGBM", "2d_desc", "lgb"),
        ("Baseline: 2D RDKit + ECFP4/MACCS LightGBM", "2d_fp", "lgb"),
        ("Baseline: 2D RDKit + ECFP4/MACCS RF", "2d_fp", "rf"),
    ]:
        oof, res = eval_feature_set(get_X_map[fkey], y, folds, mkind, label)
        all_results[label] = res
        oof_store[label] = oof

    print("\n================ 2. MECHANISTIC ABLATION LADDER (ECFP4 Tanimoto <= 0.40) ================")
    for label, fkey, mkind in [
        ("Ablation 1: 2D RDKit only (LGB)", "2d_desc", "lgb"),
        ("Ablation 2: + pH 7.4 Ionization & LeiCNS pH (LGB)", "2d_ph", "lgb"),
        ("Ablation 3: + 3D Chameleonicity/IMHB/CryoEM (LGB)", "2d_ph_3d", "lgb"),
        ("Ablation 4: Zero-Leakage Aux Efflux/ADME only (LGB)", "aux_only", "lgb"),
        ("Ablation 5: Full Mechanistic (2D+pH+3D+Aux) LGB", "mech_no_fp", "lgb"),
        ("Ablation 6: Full Mechanistic (2D+pH+3D+Aux) XGB", "mech_no_fp", "xgb"),
        ("Ablation 7: Full Mechanistic (2D+pH+3D+Aux) ET", "mech_no_fp", "et"),
        ("Ablation 8: Full Mechanistic (2D+pH+3D+Aux) RF", "mech_no_fp", "rf"),
        ("Ablation 9: Full Mechanistic (2D+pH+3D+Aux) HGB", "mech_no_fp", "hgb"),
        ("Ablation 10: Full Mechanistic (2D+pH+3D+Aux) SVR", "mech_no_fp", "svr_std"),
        ("Ablation 11: Full Mechanistic (2D+pH+3D+Aux) Ridge", "mech_no_fp", "ridge"),
        ("Ablation 12: Full Mechanistic + MACCS (LGB)", "mech_plus_maccs", "lgb"),
        ("Ablation 13: Full Mechanistic + MACCS (XGB)", "mech_plus_maccs", "xgb"),
        ("Ablation 14: Full Mechanistic + MACCS (ET)", "mech_plus_maccs", "et"),
        ("Ablation 15: Full Mechanistic + MACCS (SVR)", "mech_plus_maccs", "svr_std"),
        ("Ablation 16: Full Mechanistic + MACCS + ECFP4 (LGB)", "mech_plus_all_fp", "lgb"),
        ("Ablation 17: Full Mechanistic + MACCS + ECFP4 (ET)", "mech_plus_all_fp", "et"),
    ]:
        oof, res = eval_feature_set(get_X_map[fkey], y, folds, mkind, label)
        all_results[label] = res
        oof_store[label] = oof

    print("\n================ 3. NESTED-CV MECHANISTIC STACKED ENSEMBLE ================")
    stack_specs = [
        ("mech_lgb", "mech_no_fp", "lgb"),
        ("mech_xgb", "mech_no_fp", "xgb"),
        ("mech_et", "mech_no_fp", "et"),
        ("mech_svr", "mech_no_fp", "svr_std"),
        ("mech_maccs_lgb", "mech_plus_maccs", "lgb"),
        ("mech_maccs_xgb", "mech_plus_maccs", "xgb"),
        ("mech_maccs_et", "mech_plus_maccs", "et"),
        ("mech_maccs_svr", "mech_plus_maccs", "svr_std"),
        ("mech_allfp_et", "mech_plus_all_fp", "et"),
        ("aux_svr", "aux_only", "svr_std"),
    ]
    oof_stack, oof_comp, w_folds = nested_cv_stack(get_X_map, y, folds, stack_specs)
    res_stack = calc_metrics(y, oof_stack)
    f_r2s = [float(r2_score(y[folds == f], oof_stack[folds == f])) for f in range(5)]
    f_rmses = [float(math.sqrt(mean_squared_error(y[folds == f], oof_stack[folds == f]))) for f in range(5)]
    res_stack["fold_r2_mean"] = round(float(np.mean(f_r2s)), 4)
    res_stack["fold_r2_std"] = round(float(np.std(f_r2s)), 4)
    res_stack["fold_rmse_mean"] = round(float(np.mean(f_rmses)), 4)
    res_stack["fold_rmse_std"] = round(float(np.std(f_rmses)), 4)
    res_stack["per_fold_r2"] = [round(x, 4) for x in f_r2s]
    res_stack["per_fold_rmse"] = [round(x, 4) for x in f_rmses]
    res_stack["nested_weights_per_fold"] = w_folds
    all_results["Mechanistic Nested-CV Ensemble (Local Tabular)"] = res_stack
    oof_store["Mechanistic Nested-CV Ensemble (Local Tabular)"] = oof_stack
    print(
        f"  {'Mechanistic Nested-CV Ensemble (Local Tabular)':52s} | R2={res_stack['r2']:.4f} "
        f"[{res_stack['r2_ci95'][0]:.3f},{res_stack['r2_ci95'][1]:.3f}] | RMSE={res_stack['rmse']:.4f} "
        f"| rho={res_stack['spearman_rho']:.4f} | 2x={res_stack['within_2fold_pct']:.1f}%",
        flush=True,
    )
    print("  Per-fold R2:", res_stack["per_fold_r2"], "| Per-fold RMSE:", res_stack["per_fold_rmse"])

    # Sub-cohort breakdown for the Nested-CV Ensemble
    print("\n================ 4. SUB-COHORT BREAKDOWN (STRICT OOF) ================")
    cohorts = {
        "All Curated Kp,uu (N=932)": np.ones(n, dtype=bool),
        "Rat-Verified Subset": master["is_rat"].values == 1,
        "ChEMBL K(p,uu,brain) Subset": master["in_chembl"].values == 1,
        "Friden Rat Benchmark Subset": master["in_friden"].values == 1,
        "Lawrenz/Schrodinger Rat Subset": master["in_lawrenz"].values == 1,
        "Morales 2024 Rat Subset": master["in_morales"].values == 1,
        "Literature-Only (Friden U Lawrenz U Morales)": (master["in_friden"] | master["in_lawrenz"] | master["in_morales"]).values == 1,
    }
    cohort_res = {}
    for cname, mask in cohorts.items():
        cm = calc_metrics(y[mask], oof_stack[mask], n_boot=1000)
        cohort_res[cname] = cm
        print(f"  {cname:46s} (N={cm['n']:3d}): R2={cm['r2']:.4f}, RMSE={cm['rmse']:.4f}, rho={cm['spearman_rho']:.4f}")

    # Save OOF predictions and full benchmark JSON
    pred_df = master[["ik14", "canonical_smiles", "compound_id", "log10_kpuu", "fold", "cluster_id", "sources", "is_rat", "in_chembl", "in_friden", "in_lawrenz", "in_morales"]].copy()
    pred_df["pred_2d_baseline_lgb"] = oof_store["Baseline: 2D RDKit + ECFP4/MACCS LightGBM"]
    pred_df["pred_cns_mpo"] = oof_store["Baseline: Pfizer CNS MPO (Linear)"]
    pred_df["pred_mech_local_ensemble"] = oof_stack
    for name, arr in oof_comp.items():
        pred_df[f"comp_{name}"] = arr
    pred_df.to_csv(RES_DIR / "local_oof_predictions.csv", index=False)

    out_payload = {
        "runtime_sec": round(time.time() - t0, 1),
        "benchmarks": all_results,
        "cohorts": cohort_res,
    }
    (RES_DIR / "local_benchmark_results.json").write_text(json.dumps(out_payload, indent=2))
    print(f"\nSaved local benchmark results in {time.time()-t0:.1f}s -> results/local_benchmark_results.json")


if __name__ == "__main__":
    main()
