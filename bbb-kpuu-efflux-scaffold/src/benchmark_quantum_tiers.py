#!/usr/bin/env python3
"""Evaluate First-Principles Quantum GFN2-xTB + 3D Chameleonicity + Cryo-EM + pH 7.4 + Zero-Leakage Efflux Transfer across all 4 clean tiers."""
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
from sklearn.ensemble import ExtraTreesRegressor, RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.kernel_ridge import KernelRidge
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import RobustScaler, StandardScaler
from sklearn.svm import SVR

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"
RES = ROOT / "results"
SCRATCH = ROOT / "scratch" / "colab_bundle"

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


def make_reg(kind: str, seed: int = 42):
    if kind == "lgb":
        return lgb.LGBMRegressor(
            n_estimators=400, learning_rate=0.025, num_leaves=15, min_child_samples=12,
            subsample=0.8, subsample_freq=1, colsample_bytree=0.5, reg_alpha=1.0, reg_lambda=6.0,
            random_state=seed, n_jobs=8, verbose=-1,
        )
    if kind == "xgb":
        return xgb.XGBRegressor(
            n_estimators=400, learning_rate=0.025, max_depth=4, min_child_weight=8,
            subsample=0.8, colsample_bytree=0.5, reg_alpha=1.0, reg_lambda=6.0,
            random_state=seed, n_jobs=8, verbosity=0,
        )
    if kind == "et":
        return ExtraTreesRegressor(n_estimators=600, max_features=0.45, min_samples_leaf=2, random_state=seed, n_jobs=-1)
    if kind == "rf":
        return RandomForestRegressor(n_estimators=500, max_features=0.35, min_samples_leaf=2, random_state=seed, n_jobs=-1)
    if kind == "svr":
        return Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", RobustScaler()), ("m", SVR(kernel="rbf", C=1.2, epsilon=0.05))])
    if kind == "krr":
        return Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler()), ("m", KernelRidge(alpha=1.5, kernel="rbf"))])
    raise ValueError(kind)


def main():
    t0 = time.time()
    tiers = pd.read_csv(SCRATCH / "kpuu_tiers.csv")
    f3d = pd.read_csv(FEAT / "kpuu_mechanistic_features.csv")
    fxtb = pd.read_csv(FEAT / "kpuu_xtb_quantum_features.csv")
    aux_by_fold = {f: pd.read_csv(FEAT / f"aux_transfer_fold_{f}.csv") for f in range(5)}

    n = len(tiers)
    folds = tiers["fold"].values.astype(int)
    mols = [Chem.MolFromSmiles(s) for s in tiers["canonical_smiles"]]
    X_ecfp = np.vstack([MFGEN_2048.GetFingerprintAsNumPy(m).astype(np.float32) for m in mols])
    X_ecfp_c = np.vstack([MFGEN_1024.GetCountFingerprintAsNumPy(m).astype(np.float32) for m in mols])
    X_maccs = np.zeros((n, 167), dtype=np.float32)
    for i, m in enumerate(mols):
        DataStructs.ConvertToNumpyArray(MACCSkeys.GenMACCSKeys(m), X_maccs[i])

    # Compact curated high-signal physical features (eliminating noisy sparse VSA/SMARTS clutter!)
    cols_3d_all = [c for c in f3d.columns if c != "ik14"]
    cols_2d_core = [c for c in cols_3d_all if not c.startswith(("heur_", "fg_", "conf_", "sasa_", "delta_sasa_", "tpsa_minus_", "dg_solv_", "ddg_", "imhb_", "effective_free_hbd", "dipole_", "delta_dipole_", "amphi_", "mol_vol_3d", "cs_area_", "bbox_", "rg_", "delta_rg_", "npr", "asphericity", "eccentricity", "spherocity", "pbf_", "seelig_", "abcb1_", "abcg2_"))]
    cols_xtb = [c for c in fxtb.columns if c not in ("ik14", "xtb_ok")]

    # Exclude the zero-signal inhibitor pChEMBL columns from compact aux (keep active Efflux Ratio + Desolvation + Perm + LogD + pKa + mechanistic laws!)
    aux_cols_all = [c for c in aux_by_fold[0].columns if c != "ik14"]
    aux_cols_clean = [c for c in aux_cols_all if "pchembl" not in c]

    X_2d = f3d[cols_2d_core].values.astype(np.float32)
    X_2d_fp = np.hstack([X_2d, X_maccs, X_ecfp_c])
    X_3d_all = f3d[cols_3d_all].values.astype(np.float32)
    X_xtb = fxtb[cols_xtb].values.astype(np.float32)

    get_X = {
        "2d_rdkit": lambda f: X_2d,
        "2d_fp": lambda f: X_2d_fp,
        "3d_ph": lambda f: X_3d_all,
        "3d_ph_xtb": lambda f: np.hstack([X_3d_all, X_xtb]),
        "full_mech_xtb": lambda f: np.hstack([X_3d_all, X_xtb, aux_by_fold[f][aux_cols_clean].values.astype(np.float32)]),
        "full_mech_xtb_maccs": lambda f: np.hstack([X_3d_all, X_xtb, aux_by_fold[f][aux_cols_clean].values.astype(np.float32), X_maccs]),
        "xtb_only": lambda f: X_xtb,
    }

    summary = {}
    for tier_col, tier_label in [
        ("y_wt_rat", "WT Rat Curated (N=663)"),
        ("y_wt_all", "WT All-Species Curated (N=899)"),
        ("y_lit_rat", "Published Lit Rat Compendium (N=210)"),
        ("y_all932", "Unfiltered All Sources (N=932)"),
    ]:
        y_all = tiers[tier_col].values
        valid = ~np.isnan(y_all)
        print(f"\n==================== {tier_label} ====================", flush=True)
        t_res = {}
        oofs = {}
        for name, fkey, mkind in [
            ("Baseline: 2D RDKit (LGB)", "2d_rdkit", "lgb"),
            ("Baseline: 2D RDKit+ECFP4/MACCS (LGB)", "2d_fp", "lgb"),
            ("Baseline: 2D RDKit+ECFP4/MACCS (RF)", "2d_fp", "rf"),
            ("First-Principles GFN2-xTB Quantum only (ET)", "xtb_only", "et"),
            ("2D + pH 7.4 + 3D Cham/CryoEM (ET)", "3d_ph", "et"),
            ("2D + pH 7.4 + 3D + GFN2-xTB Quantum (ET)", "3d_ph_xtb", "et"),
            ("Full Quantum+3D+pH+ZeroLeakAux (LGB)", "full_mech_xtb", "lgb"),
            ("Full Quantum+3D+pH+ZeroLeakAux (XGB)", "full_mech_xtb", "xgb"),
            ("Full Quantum+3D+pH+ZeroLeakAux (ET)", "full_mech_xtb", "et"),
            ("Full Quantum+3D+pH+ZeroLeakAux (RF)", "full_mech_xtb", "rf"),
            ("Full Quantum+3D+pH+ZeroLeakAux (SVR)", "full_mech_xtb", "svr"),
            ("Full Quantum+3D+pH+ZeroLeakAux+MACCS (ET)", "full_mech_xtb_maccs", "et"),
            ("Full Quantum+3D+pH+ZeroLeakAux+MACCS (LGB)", "full_mech_xtb_maccs", "lgb"),
        ]:
            oof = np.full(n, np.nan)
            for f in range(5):
                te = np.where((folds == f) & valid)[0]
                tr = np.where((folds != f) & valid)[0]
                Xf = get_X[fkey](f)
                m = make_reg(mkind, seed=42 + f)
                m.fit(Xf[tr], y_all[tr])
                oof[te] = m.predict(Xf[te])
            res = metrics_with_ci(y_all[valid], oof[valid], n_boot=1000)
            t_res[name] = res
            oofs[name] = oof
            print(f"  {name:46s} | R2={res['r2']:.4f} | RMSE={res['rmse']:.4f} | rho={res['spearman_rho']:.4f} | 2x={res['within_2fold_pct']:.1f}%", flush=True)

        # Clean equal/nested blend of diverse quantum+3D+efflux tabular models
        blend_keys = [
            "Full Quantum+3D+pH+ZeroLeakAux (ET)",
            "Full Quantum+3D+pH+ZeroLeakAux (RF)",
            "Full Quantum+3D+pH+ZeroLeakAux (LGB)",
            "Full Quantum+3D+pH+ZeroLeakAux (XGB)",
            "Full Quantum+3D+pH+ZeroLeakAux (SVR)",
            "Full Quantum+3D+pH+ZeroLeakAux+MACCS (ET)",
        ]
        oof_b = np.mean([oofs[k] for k in blend_keys], axis=0)
        res_b = metrics_with_ci(y_all[valid], oof_b[valid], n_boot=2000)
        t_res["Quantum_3D_Efflux_Local_Ensemble"] = res_b
        print(f"  {'Quantum_3D_Efflux_Local_Ensemble':46s} | R2={res_b['r2']:.4f} [{res_b['r2_ci95'][0]:.3f},{res_b['r2_ci95'][1]:.3f}] | RMSE={res_b['rmse']:.4f} | rho={res_b['spearman_rho']:.4f} | 2x={res_b['within_2fold_pct']:.1f}%", flush=True)
        summary[tier_col] = t_res

    (RES / "quantum_local_tiers_results.json").write_text(json.dumps(summary, indent=2))
    print(f"\nDone local quantum tier benchmarks in {time.time()-t0:.1f}s!")


if __name__ == "__main__":
    main()
