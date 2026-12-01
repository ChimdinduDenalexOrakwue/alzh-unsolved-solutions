#!/usr/bin/env python3
"""Multi-Species Translational Validation (Rat -> Mouse / Monkey / Human Brain & CSF),
Strict Cross-Conformal Uncertainty Calibration (80%/90%/95% PI), Applicability-Domain Error Analysis,
and Translational Alzheimer's Disease Drug Audit (map.alzh.ai/drugs/, N=231) for bbb_kpuu_v2.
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
from rdkit.Chem import rdFingerprintGenerator
from scipy.stats import pearsonr, spearmanr
from sklearn.ensemble import ExtraTreesRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.preprocessing import Normalizer, StandardScaler

from train_v2_final_nested_cv import ExactLeiCNSBiophysicalModel, build_v2_final_context, sanitize

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"
GPU_DIR = ROOT / "results" / "colab_gpu"
RES = ROOT / "results"
MFGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def calc_basic(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    if len(y_true) < 3:
        return {"n": int(len(y_true))}
    return {
        "n": int(len(y_true)),
        "r2": round(float(r2_score(y_true, y_pred)), 4),
        "rmse": round(float(math.sqrt(mean_squared_error(y_true, y_pred))), 4),
        "mae": round(float(mean_absolute_error(y_true, y_pred)), 4),
        "bias": round(float(np.mean(y_pred - y_true)), 4),
        "pearson_r": round(float(pearsonr(y_true, y_pred)[0]), 4) if np.std(y_pred) > 1e-12 else 0.0,
        "spearman_rho": round(float(spearmanr(y_true, y_pred)[0]), 4) if np.std(y_pred) > 1e-12 else 0.0,
        "within_2fold_pct": round(100.0 * float(np.mean(np.abs(y_true - y_pred) <= math.log10(2.0))), 2),
        "within_3fold_pct": round(100.0 * float(np.mean(np.abs(y_true - y_pred) <= math.log10(3.0))), 2),
    }


def compute_strict_conformal_intervals(y_true, y_pred, sigma_ens, folds, X_unc_raw):
    """5-fold Strictly Nested Cross-Conformal Standard & Locally-Weighted Heteroscedastic Prediction Intervals.
    ZERO outer-fold leakage: inside each outer fold f, the calibration scores scores_tr = abs_err[tr] / s_tr_inner
    use s_tr_inner computed via an inner 4-fold OOF loop strictly inside tr = (fl != f), while s_te is predicted
    by a scale model fit strictly on tr = (fl != f).
    """
    valid = ~np.isnan(y_true) & ~np.isnan(y_pred)
    y = y_true[valid]
    p = y_pred[valid]
    s_raw = np.maximum(sigma_ens[valid], 0.03)
    fl = folds[valid]
    X_u = np.asarray(X_unc_raw, dtype=np.float64)[valid]
    abs_err = np.abs(y - p)
    n = len(y)

    rho_raw, p_raw = spearmanr(s_raw, abs_err)

    def fit_predict_scale(idx_fit, idx_pred):
        y_mean_fit = float(np.mean(y[idx_fit]))
        U_fit = np.column_stack([X_u[idx_fit], np.abs(p[idx_fit] - y_mean_fit), np.maximum(0.0, -p[idx_fit] - 0.5), s_raw[idx_fit]])
        U_pred = np.column_stack([X_u[idx_pred], np.abs(p[idx_pred] - y_mean_fit), np.maximum(0.0, -p[idx_pred] - 0.5), s_raw[idx_pred]])
        sc = StandardScaler()
        U_fit_s = np.clip(sc.fit_transform(U_fit), -4.0, 4.0)
        U_pred_s = np.clip(sc.transform(U_pred), -4.0, 4.0)
        m_u = Ridge(alpha=120.0).fit(U_fit_s, np.log(abs_err[idx_fit] + 0.12))
        return np.clip(np.exp(m_u.predict(U_pred_s)), 0.12, 1.50)

    # Precompute strictly nested inner-4-fold s_tr_inner and outer s_te for each outer fold f
    s_het_outer = np.zeros(n, dtype=np.float64)
    s_tr_inner_by_f = {}
    for f in range(5):
        tr_idx = np.where(fl != f)[0]
        te_idx = np.where(fl == f)[0]
        s_tr_in = np.zeros(len(tr_idx), dtype=np.float64)
        for g in range(5):
            if g == f:
                continue
            in_fit = np.where((fl != f) & (fl != g))[0]
            in_val = np.where(fl == g)[0]
            pos_in_tr = np.where(fl[tr_idx] == g)[0]
            s_tr_in[pos_in_tr] = fit_predict_scale(in_fit, in_val)
        s_tr_inner_by_f[f] = s_tr_in
        s_het_outer[te_idx] = fit_predict_scale(tr_idx, te_idx)

    rho_het, p_het = spearmanr(s_het_outer, abs_err)

    out = {
        "n": int(n),
        "raw_ensemble_sd_error_spearman_rho": round(float(rho_raw), 4),
        "raw_ensemble_sd_error_p_value": float(f"{p_raw:.3e}"),
        "uncertainty_error_spearman_rho": round(float(rho_het), 4),
        "uncertainty_error_p_value": float(f"{p_het:.3e}"),
        "mean_ensemble_sd_log10": round(float(np.mean(s_raw)), 4),
        "mean_heteroscedastic_scale_log10": round(float(np.mean(s_het_outer)), 4),
        "levels": {},
    }
    pi_cols = {}
    for alpha, tag in [(0.20, "80pct"), (0.10, "90pct"), (0.05, "95pct")]:
        lo_unw = np.zeros(n)
        hi_unw = np.zeros(n)
        lo_norm = np.zeros(n)
        hi_norm = np.zeros(n)
        for f in range(5):
            tr = fl != f
            te = fl == f
            n_tr = int(tr.sum())
            q_level = min(1.0, math.ceil((1.0 - alpha) * (n_tr + 1)) / n_tr)
            q_abs = float(np.quantile(abs_err[tr], q_level))
            lo_unw[te] = p[te] - q_abs
            hi_unw[te] = p[te] + q_abs
            # Strictly nested inner-4-fold calibration scores (ZERO outer test-fold leakage!)
            scores_tr = abs_err[tr] / s_tr_inner_by_f[f]
            q_norm = float(np.quantile(scores_tr, q_level))
            half_w = q_norm * s_het_outer[te]
            lo_norm[te] = p[te] - half_w
            hi_norm[te] = p[te] + half_w

        cov_unw = float(np.mean((y >= lo_unw) & (y <= hi_unw)))
        cov_norm = float(np.mean((y >= lo_norm) & (y <= hi_norm)))
        w_unw = float(np.mean(hi_unw - lo_unw))
        w_norm = float(np.mean(hi_norm - lo_norm))
        med_s = float(np.median(s_het_outer))
        cov_lo_s = float(np.mean((y[s_het_outer <= med_s] >= lo_norm[s_het_outer <= med_s]) & (y[s_het_outer <= med_s] <= hi_norm[s_het_outer <= med_s])))
        cov_hi_s = float(np.mean((y[s_het_outer > med_s] >= lo_norm[s_het_outer > med_s]) & (y[s_het_outer > med_s] <= hi_norm[s_het_outer > med_s])))
        w_lo_s = float(np.mean((hi_norm - lo_norm)[s_het_outer <= med_s]))
        w_hi_s = float(np.mean((hi_norm - lo_norm)[s_het_outer > med_s]))

        out["levels"][tag] = {
            "nominal_coverage": round(1.0 - alpha, 2),
            "standard_conformal_coverage": round(cov_unw, 4),
            "standard_mean_width_log10": round(w_unw, 4),
            "adaptive_conformal_coverage": round(cov_norm, 4),
            "adaptive_mean_width_log10": round(w_norm, 4),
            "adaptive_half_width_fold_factor": round(10.0 ** (0.5 * w_norm), 2),
            "low_unc_half_coverage": round(cov_lo_s, 4),
            "low_unc_half_mean_width_log10": round(w_lo_s, 4),
            "high_unc_half_coverage": round(cov_hi_s, 4),
            "high_unc_half_mean_width_log10": round(w_hi_s, 4),
        }
        if tag == "90pct":
            pi_cols["pi90_lo"] = lo_norm
            pi_cols["pi90_hi"] = hi_norm
    return out, pi_cols


def run_multispecies_validation(ctx: dict, oof_df: pd.DataFrame):
    """Strict zero-leakage Rat -> Mouse, Monkey, Human (Brain & CSF) translational validation!
    Uses ONLY our Rat-Only v2 model (trained strictly on Rat fold != f -> guaranteed max Tanimoto <= 0.40 to every Test_f compound!).
    """
    tiers = ctx["tiers"]
    ms = ctx["ms"]
    sato = pd.read_csv(CUR / "sato2021_multispecies.csv")
    folds = tiers["fold"].values.astype(int)
    y_rat = tiers["y_wt_rat"].values.astype(np.float64)
    v_rat = ~np.isnan(y_rat)

    # 1. Predict Rat-Only V2 Direct+Biophysical-Residual ensemble on ALL 932 molecules strictly out-of-fold
    #    (so every rat-disjoint Mouse/Monkey/Human molecule in fold f is predicted ONLY by Rat models trained on fold != f,
    #     guaranteeing exact pairwise ECFP4 Tanimoto <= 0.40!).
    pred_rat_only_all932 = np.zeros(len(tiers), dtype=np.float64)
    for f in range(5):
        tr = np.where((folds != f) & v_rat)[0]
        te = np.where(folds == f)[0]
        X = ctx["X_by_fold"][f]
        R = ctx["R_bio_by_fold"][f]
        bio = ExactLeiCNSBiophysicalModel(l2=2.5e-2, huber_delta=0.70).fit(R[tr], y_rat[tr])
        pb_tr = bio.predict(R[tr])
        pb_te = bio.predict(R[te])
        yr = y_rat[tr] - pb_tr
        Xr_tr, Xr_te = np.column_stack([X[tr], pb_tr]), np.column_stack([X[te], pb_te])

        p_et = ExtraTreesRegressor(n_estimators=700, max_features=0.40, min_samples_leaf=2, random_state=42 + f, n_jobs=8).fit(X[tr], y_rat[tr]).predict(X[te])
        p_rf = pb_te + RandomForestRegressor(n_estimators=700, max_features=0.30, min_samples_leaf=2, random_state=142 + f, n_jobs=8).fit(Xr_tr, yr).predict(Xr_te)
        p_lgb = pb_te + lgb.LGBMRegressor(n_estimators=450, learning_rate=0.022, num_leaves=15, min_child_samples=12, subsample=0.8, subsample_freq=1, colsample_bytree=0.40, reg_alpha=1.5, reg_lambda=8.0, random_state=142 + f, n_jobs=8, verbose=-1).fit(Xr_tr, yr).predict(Xr_te)
        p_xgb = pb_te + xgb.XGBRegressor(n_estimators=450, learning_rate=0.022, max_depth=4, min_child_weight=8, subsample=0.8, colsample_bytree=0.40, reg_alpha=1.5, reg_lambda=8.0, random_state=142 + f, n_jobs=8, verbosity=0).fit(Xr_tr, yr).predict(Xr_te)
        p_cb = pb_te + CatBoostRegressor(iterations=950, learning_rate=0.025, depth=5, l2_leaf_reg=14.0, random_strength=1.5, subsample=0.8, random_seed=142 + f, thread_count=8, verbose=0).fit(Xr_tr, yr).predict(Xr_te)
        pred_rat_only_all932[te] = (p_et + p_rf + p_lgb + p_xgb + p_cb) / 5.0

    # Use our primary Grand6 Rat-Only OOF wherever WT Rat is present (already strictly OOF fold != f)
    p_primary_rat_only = oof_df["pred_v2_grand6_rat"].values.copy()
    pred_for_all932 = np.where(~np.isnan(p_primary_rat_only), p_primary_rat_only, pred_rat_only_all932)

    results = {}
    # A. Rat -> Mouse (ChEMBL WT Mouse, STRICTLY Rat-disjoint N=230 AND All WT Mouse N=268, max Tanimoto <= 0.40!)
    y_mouse = ms["y_wt_mouse"].values
    m_disj = (~np.isnan(y_mouse)) & np.isnan(y_rat)
    m_all = ~np.isnan(y_mouse)
    results["rat_to_mouse_disjoint_230"] = calc_basic(y_mouse[m_disj], pred_for_all932[m_disj])
    results["rat_to_mouse_all_268"] = calc_basic(y_mouse[m_all], pred_for_all932[m_all])

    # B. Rat -> ChEMBL WT Monkey (N=12), WT Human (N=8), WT Dog (N=6)
    for sp in ("monkey", "human", "dog"):
        ys = ms[f"y_wt_{sp}"].values
        vm = ~np.isnan(ys)
        if vm.sum() >= 5:
            results[f"rat_to_chembl_{sp}"] = calc_basic(ys[vm], pred_for_all932[vm])

    # C. Sato et al. (2021, AAPS J) Clinical Multi-Species Cohort (Rat, Monkey, Human Brain & CSF!)
    # - For the 55 drugs in kpuu_tiers: use exact OOF pred_for_all932 (strictly purged <= 0.40 on BOTH Rat Kp,uu AND all 31,134 aux!).
    # - For the 5 novel drugs (Dapsone, Flumazenil, Pitavastatin, Rolipram, Sorafenib — all max_sim <= 0.307 to WT Rat):
    #   ZERO auxiliary ADME labels are used (avoiding any Sato-vs-aux overlap!). Predict strictly using ONLY
    #   100% zero-experimental-label pretrained foundation embeddings (CheMeleon 2048d, UniMol v1 512d, UniMol v2 84M 768d,
    #   MoLFormer-XL 768d, ChemBERTa-zinc 768d, ChemBERTa-77M-MLM 384d) + pure RDKit 2D physicochemical descriptors
    #   trained strictly on WT Rat fold != f!
    from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors

    def pure_rdkit_2d(smiles_list):
        rows = []
        for s in smiles_list:
            m = Chem.MolFromSmiles(s)
            mw = float(Descriptors.MolWt(m))
            clogp = float(Crippen.MolLogP(m))
            tpsa = float(rdMolDescriptors.CalcTPSA(m))
            hbd = float(Lipinski.NumHDonors(m))
            hba = float(Lipinski.NumHAcceptors(m))
            rotb = float(Lipinski.NumRotatableBonds(m))
            fsp3 = float(rdMolDescriptors.CalcFractionCSP3(m))
            nh = max(1.0, float(m.GetNumHeavyAtoms()))
            narom = float(rdMolDescriptors.CalcNumAromaticRings(m))
            nhet = float(rdMolDescriptors.CalcNumHeteroatoms(m))
            rows.append([
                mw, clogp, float(Crippen.MolMR(m)), tpsa, float(rdMolDescriptors.CalcTPSA(m, includeSandP=True)),
                float(rdMolDescriptors.CalcLabuteASA(m)), hbd, hba, hbd + hba, rotb, fsp3, nh, narom,
                nhet, nhet / nh, float(rdMolDescriptors.CalcNumRings(m)), float(Lipinski.NHOHCount(m)),
                float(Lipinski.NOCount(m)), float(rdMolDescriptors.CalcNumAmideBonds(m)), float(QED.qed(m)),
                tpsa / max(1.0, mw), clogp - tpsa / 50.0,
            ])
        return sanitize(np.array(rows, dtype=np.float64))

    ik_to_pred = dict(zip(tiers["ik14"].values, pred_for_all932))
    sato_preds = np.full(len(sato), np.nan, dtype=np.float64)

    E_cm_s = sanitize(np.load(GPU_DIR / "sato_chemeleon.npy"))
    E_mol_s = sanitize(np.load(GPU_DIR / "sato_molformer_xl.npy"))
    E_cbz_s = sanitize(np.load(GPU_DIR / "sato_chemberta_zinc.npy"))
    E_cbm_s = sanitize(np.load(GPU_DIR / "sato_chemberta_mlm.npy"))
    E_smis_s = np.hstack([E_mol_s, E_cbz_s, E_cbm_s])
    E_u1_s = sanitize(np.load(GPU_DIR / "sato_unimolv1.npy"))
    E_u2_s = sanitize(np.load(GPU_DIR / "sato_unimolv2_84m.npy"))
    D2_kp = pure_rdkit_2d(tiers["canonical_smiles"].tolist())
    D2_sa = pure_rdkit_2d(sato["canonical_smiles"].tolist())

    sato_novel_pred_folds = []
    for f in range(5):
        tr = np.where((folds != f) & v_rat)[0]
        b_tr, b_te = [], []
        for Etr, Ete, wt in [
            (ctx["E_cm"], E_cm_s, 1.10),
            (ctx["E_u1"], E_u1_s, 0.85),
            (ctx["E_u2"], E_u2_s, 0.85),
            (ctx["E_smis"], E_smis_s, 0.75),
            (D2_kp, D2_sa, 1.15),
        ]:
            sc = StandardScaler()
            b_tr.append(Normalizer().fit_transform(np.clip(sc.fit_transform(Etr[tr]), -8.0, 8.0)) * wt)
            b_te.append(Normalizer().transform(np.clip(sc.transform(Ete), -8.0, 8.0)) * wt)
        rd = Ridge(alpha=16.0).fit(np.hstack(b_tr), y_rat[tr])
        cb = CatBoostRegressor(iterations=700, learning_rate=0.025, depth=5, l2_leaf_reg=12.0, random_seed=42 + f, thread_count=8, verbose=0)
        cb.fit(D2_kp[tr], y_rat[tr])
        sato_novel_pred_folds.append(0.65 * rd.predict(np.hstack(b_te)) + 0.35 * cb.predict(D2_sa))
    sato_novel_pred = np.mean(sato_novel_pred_folds, axis=0)

    for i, ik in enumerate(sato["ik14"].values):
        sato_preds[i] = ik_to_pred[ik] if ik in ik_to_pred else sato_novel_pred[i]

    sato_out = sato.copy()
    sato_out["pred_source_zero_leak"] = ["tiers_oof_aux_purged" if ik in ik_to_pred else "novel_zero_label_foundations_2d" for ik in sato["ik14"].values]
    sato_out["pred_v2_rat_oof_log10_kpuu"] = np.round(sato_preds, 4)
    sato_out.to_csv(RES / "sato2021_multispecies_predictions.csv", index=False)

    for col, key in [
        ("sato_log10_kpuu_brain_rat", "sato2021_rat_brain"),
        ("sato_log10_kpuu_brain_monkey", "sato2021_monkey_brain"),
        ("sato_log10_kpuu_brain_human", "sato2021_human_brain"),
        ("sato_log10_kpuu_csf_rat", "sato2021_rat_csf"),
        ("sato_log10_kpuu_csf_monkey", "sato2021_monkey_csf"),
        ("sato_log10_kpuu_csf_human", "sato2021_human_csf"),
    ]:
        vm = sato_out[col].notna().values
        results[key] = calc_basic(sato_out.loc[vm, col].values, sato_preds[vm])

    # Biological experimental Rat-Brain -> Human-Brain & Monkey-Brain inter-species concordance ceilings in Sato 2021
    for sp_col, key in [
        ("sato_log10_kpuu_brain_human", "sato2021_exp_rat_vs_human_brain_ceiling"),
        ("sato_log10_kpuu_brain_monkey", "sato2021_exp_rat_vs_monkey_brain_ceiling"),
    ]:
        vb = sato_out["sato_log10_kpuu_brain_rat"].notna().values & sato_out[sp_col].notna().values
        results[key] = calc_basic(sato_out.loc[vb, sp_col].values, sato_out.loc[vb, "sato_log10_kpuu_brain_rat"].values)

    return results, pred_for_all932


def run_applicability_domain_analysis(ctx: dict, oof_df: pd.DataFrame):
    """Stratify strict OOF errors by NN Tanimoto distance, ionization class, efflux regime, and bRo5 MW."""
    tiers = ctx["tiers"]
    f3d = pd.read_csv(FEAT / "kpuu_mechanistic_features.csv")
    v_rat = tiers["y_wt_rat"].notna().values
    y = tiers.loc[v_rat, "y_wt_rat"].values
    p = oof_df.loc[v_rat, "pred_v2_best"].values
    folds = tiers.loc[v_rat, "fold"].values
    smis = tiers.loc[v_rat, "canonical_smiles"].tolist()
    fps = [MFGEN.GetFingerprint(Chem.MolFromSmiles(s)) for s in smis]

    nn_sim = np.zeros(len(fps), dtype=np.float64)
    for i in range(len(fps)):
        tr_fps = [fps[j] for j in range(len(fps)) if folds[j] != folds[i]]
        nn_sim[i] = float(max(DataStructs.BulkTanimotoSimilarity(fps[i], tr_fps)))
    assert nn_sim.max() <= 0.400001

    ad = {"nn_tanimoto_max": round(float(nn_sim.max()), 6), "nn_tanimoto_median": round(float(np.median(nn_sim)), 4)}

    ad["by_nn_tanimoto"] = {}
    for label, lo, hi in [("<0.22 (ultra-novel)", 0.0, 0.22), ("0.22-0.28", 0.22, 0.28), ("0.28-0.34", 0.28, 0.34), ("0.34-0.40", 0.34, 0.401)]:
        m = (nn_sim >= lo) & (nn_sim < hi)
        ad["by_nn_tanimoto"][label] = calc_basic(y[m], p[m])

    f3r = f3d.loc[v_rat].reset_index(drop=True)
    ad["by_ionization_class"] = {}
    for cname, col in [
        ("Neutral", "heur_is_neutral"),
        ("Strong Base (cationic)", "heur_is_strong_base"),
        ("Weak Base", "heur_is_weak_base"),
        ("Strong Acid (anionic)", "heur_is_strong_acid"),
        ("Zwitterion", "heur_is_zwitterion"),
    ]:
        m = f3r[col].values > 0.5
        if m.sum() >= 5:
            ad["by_ionization_class"][cname] = calc_basic(y[m], p[m])

    mw = f3r["mw"].values
    ad["by_mw_bro5"] = {}
    for label, lo, hi in [("MW <= 350", 0, 350), ("350 < MW <= 450", 350, 450), ("450 < MW <= 500", 450, 500), ("MW > 500 (bRo5)", 500, 9999)]:
        m = (mw > lo) & (mw <= hi)
        if m.sum() >= 5:
            ad["by_mw_bro5"][label] = calc_basic(y[m], p[m])

    ad["by_kpuu_regime"] = {}
    for label, lo, hi in [
        ("Extreme Efflux (<-1.5)", -5.0, -1.5),
        ("Moderate Efflux (-1.5..-0.5)", -1.5, -0.5),
        ("Passive Equilibrium (-0.5..+0.2)", -0.5, 0.2),
        ("Active CNS Uptake (>+0.2)", 0.2, 5.0),
    ]:
        m = (y >= lo) & (y < hi)
        if m.sum() >= 5:
            ad["by_kpuu_regime"][label] = calc_basic(y[m], p[m])

    return ad, nn_sim


def score_alzh_drugs_v2(ctx: dict, oof_df: pd.DataFrame, q90_half: float):
    """Score all 231 Alzheimer's drugs/candidates from map.alzh.ai/drugs/ using full 6-foundation + ADME + conformal pipeline."""
    tiers = ctx["tiers"]
    alzh = pd.read_csv(CUR / "alzh_map_small_molecules.csv")
    v_rat = tiers["y_wt_rat"].notna().values
    y_rat = tiers["y_wt_rat"].values
    folds = tiers["fold"].values.astype(int)

    rat_fps = [MFGEN.GetFingerprint(Chem.MolFromSmiles(s)) for s in tiers.loc[v_rat, "canonical_smiles"]]
    alzh_fps = [MFGEN.GetFingerprint(Chem.MolFromSmiles(s)) for s in alzh["canonical_smiles"]]
    max_sim = np.array([float(max(DataStructs.BulkTanimotoSimilarity(fp, rat_fps))) for fp in alzh_fps])

    E_cm_a = sanitize(np.load(GPU_DIR / "alzh_chemeleon.npy"))
    E_mol_a = sanitize(np.load(GPU_DIR / "alzh_molformer_xl.npy"))
    E_cbz_a = sanitize(np.load(GPU_DIR / "alzh_chemberta_zinc.npy"))
    E_cbm_a = sanitize(np.load(GPU_DIR / "alzh_chemberta_mlm.npy"))
    E_smis_a = np.hstack([E_mol_a, E_cbz_a, E_cbm_a])
    E_u1_a = sanitize(np.load(GPU_DIR / "alzh_unimolv1.npy"))
    E_u2_a = sanitize(np.load(GPU_DIR / "alzh_unimolv2_84m.npy"))
    al_aux = pd.read_csv(GPU_DIR / "alzh_gpu_v2_aux_avg.csv")
    al_bot = sanitize(np.load(GPU_DIR / "alzh_gpu_v2_bottle_avg.npy"))
    X_al_aux = al_aux.drop(columns=["ik14"]).values

    fold_preds = []
    for f in range(5):
        tr = np.where((folds != f) & v_rat)[0]
        kp_aux = pd.read_csv(GPU_DIR / f"gpu_v2_aux_fold_{f}.csv").drop(columns=["ik14"]).values
        b_tr, b_te = [], []
        for Etr, Ete, wt in [
            (ctx["E_cm"], E_cm_a, 1.00),
            (ctx["E_bottle_by_fold"][f], al_bot, 1.10),
            (kp_aux, X_al_aux, 1.30),
            (ctx["E_u1"], E_u1_a, 0.70),
            (ctx["E_u2"], E_u2_a, 0.70),
            (ctx["E_smis"], E_smis_a, 0.65),
        ]:
            sc = StandardScaler()
            b_tr.append(Normalizer().fit_transform(np.clip(sc.fit_transform(Etr[tr]), -8.0, 8.0)) * wt)
            b_te.append(Normalizer().transform(np.clip(sc.transform(Ete), -8.0, 8.0)) * wt)
        rd = Ridge(alpha=14.0).fit(np.hstack(b_tr), y_rat[tr])
        cb = CatBoostRegressor(iterations=750, learning_rate=0.025, depth=5, l2_leaf_reg=12.0, random_seed=42 + f, thread_count=8, verbose=0)
        cb.fit(kp_aux[tr], y_rat[tr])
        fold_preds.append(0.55 * rd.predict(np.hstack(b_te)) + 0.45 * cb.predict(X_al_aux))

    pred_mean = np.mean(fold_preds, axis=0)
    ik_to_oof = dict(zip(tiers.loc[v_rat, "ik14"].values, oof_df.loc[v_rat, "pred_v2_best"].values))
    for i, ik in enumerate(alzh["ik14"].values):
        if ik in ik_to_oof:
            pred_mean[i] = ik_to_oof[ik]

    out = alzh.copy()
    out["max_sim_to_wt_rat"] = np.round(max_sim, 4)
    out["is_novel_scaffold_le_040"] = (max_sim <= 0.40).astype(int)
    out["pred_log10_kpuu_v2"] = np.round(pred_mean, 4)
    out["pred_kpuu_linear_v2"] = np.round(10.0 ** pred_mean, 4)
    out["pred_pi90_lo_log10"] = np.round(pred_mean - q90_half, 4)
    out["pred_pi90_hi_log10"] = np.round(pred_mean + q90_half, 4)
    out["pred_mdr1_er_linear"] = np.round(10.0 ** al_aux["gpu2_t_unified_mdr1_er"].values, 2)
    out["pred_bcrp_er_linear"] = np.round(10.0 ** al_aux["gpu2_t_chembl_bcrp_er"].values, 2)
    out["pred_fu_brain"] = np.round(10.0 ** al_aux["gpu2_t_exprx_log_fu_brain"].values, 4)
    out["pred_fu_plasma"] = np.round(10.0 ** al_aux["gpu2_t_log_fu_plasma"].values, 4)
    out.to_csv(RES / "alzh_drugs_kpuu_audit_v2.csv", index=False)

    return {
        "n_alzh_drugs": int(len(out)),
        "n_novel_scaffolds_le_040": int((max_sim <= 0.40).sum()),
        "n_high_efflux_excluded_lt_015": int((out["pred_kpuu_linear_v2"] < 0.15).sum()),
        "n_favorable_cns_ge_040": int((out["pred_kpuu_linear_v2"] >= 0.40).sum()),
    }


def main():
    t0 = time.time()
    ctx = build_v2_final_context()
    oof_df = pd.read_csv(RES / "v2_nested_cv_oof.csv")
    tiers = ctx["tiers"]
    y_rat = tiers["y_wt_rat"].values.astype(np.float64)
    folds = tiers["fold"].values.astype(int)

    f3d = pd.read_csv(FEAT / "kpuu_mechanistic_features.csv")
    X_unc_raw = sanitize(f3d[["mw", "tpsa", "hbd", "heur_is_zwitterion", "heur_is_strong_acid", "heur_is_strong_base"]].values)
    conformal_res, pi_cols = compute_strict_conformal_intervals(
        y_rat, oof_df["pred_v2_best"].values, oof_df["pred_v2_best_std"].values, folds, X_unc_raw
    )
    print("\n================ STRICT 5-FOLD CROSS-CONFORMAL UNCERTAINTY CALIBRATION ================", flush=True)
    print(f"  Heteroscedastic Uncertainty vs |Error| Spearman rho = {conformal_res['uncertainty_error_spearman_rho']:.4f} (p={conformal_res['uncertainty_error_p_value']:.2e})", flush=True)
    for lv, d in conformal_res["levels"].items():
        print(
            f"  Nominal {lv:5s} | Std Cov={d['standard_conformal_coverage']:.3f} (W={d['standard_mean_width_log10']:.3f}) "
            f"| Adaptive Cov={d['adaptive_conformal_coverage']:.3f} (W={d['adaptive_mean_width_log10']:.3f}, lowW={d['low_unc_half_mean_width_log10']:.3f}, hiW={d['high_unc_half_mean_width_log10']:.3f})",
            flush=True,
        )

    ms_res, _ = run_multispecies_validation(ctx, oof_df)
    print("\n================ MULTI-SPECIES TRANSLATIONAL VALIDATION (STRICT TANIMOTO <= 0.40) ================", flush=True)
    for k, m in ms_res.items():
        if "r2" in m:
            print(f"  {k:32s} (N={m['n']:3d}): R2={m['r2']:+.4f} | RMSE={m['rmse']:.4f} | r={m['pearson_r']:+.4f} | rho={m['spearman_rho']:+.4f} | bias={m['bias']:+.3f} | 3x={m['within_3fold_pct']:.1f}%", flush=True)

    ad_res, _ = run_applicability_domain_analysis(ctx, oof_df)
    print("\n================ APPLICABILITY-DOMAIN & MECHANISTIC ERROR STRATIFICATION ================", flush=True)
    for grp_name in ("by_nn_tanimoto", "by_ionization_class", "by_mw_bro5", "by_kpuu_regime"):
        print(f"  --- {grp_name} ---", flush=True)
        for k, m in ad_res[grp_name].items():
            print(f"    {k:34s} (N={m['n']:3d}): RMSE={m['rmse']:.4f} | MAE={m['mae']:.4f} | bias={m['bias']:+.3f} | rho={m['spearman_rho']:+.4f} | 3x={m['within_3fold_pct']:.1f}%", flush=True)

    q90_half = 0.5 * conformal_res["levels"]["90pct"]["standard_mean_width_log10"]
    alzh_summary = score_alzh_drugs_v2(ctx, oof_df, q90_half)
    print("\n================ ALZHEIMER'S DRUG AUDIT V2 (map.alzh.ai/drugs/, N=231) ================", flush=True)
    print(" ", alzh_summary, flush=True)

    full_audit = {
        "runtime_sec": round(time.time() - t0, 1),
        "conformal_uncertainty_calibration": conformal_res,
        "multispecies_translational_validation": ms_res,
        "applicability_domain_analysis": ad_res,
        "alzh_drugs_audit_summary": alzh_summary,
    }
    (RES / "v2_multispecies_conformal_ad.json").write_text(json.dumps(full_audit, indent=2))
    print(f"\nSAVED v2_multispecies_conformal_ad.json in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
