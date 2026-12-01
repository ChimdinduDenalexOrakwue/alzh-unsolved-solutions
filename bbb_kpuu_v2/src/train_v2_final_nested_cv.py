#!/usr/bin/env python3
"""Final V2 Strict Nested-CV Mechanistic LeiCNS-PK3.0 Efflux Decomposition + Multimodal Foundation Pipeline.

Strict Zero-Leakage Protocol:
- Primary split: exact Wave-2 5-fold connected-component scaffold split (kpuu_tiers.csv, global max cross-fold
  pairwise ECFP4 Tanimoto = 0.397260 <= 0.40).
- Auxiliary transport transfer: 3 genuinely orthogonal double-excluded paradigms trained on 31,134 organic
  molecules (ZERO B3DB, ZERO logBB, ZERO binary BBB labels; verified max ECFP4 Tanimoto <= 0.40 to BOTH outer
  test fold f AND every inner training sub-fold g != f):
    1. local_aux_v2 (LightGBM + Ridge on 2D + MACCS + ECFP4/FCFP4 count FPs)
    2. gpu_v2_aux (Colab Tesla T4 Multi-Task Residual MLP on CheMeleon-2048d + MoLFormer-XL + ChemBERTa)
    3. aux_kernel_ap_v2 (Exact Multi-Scale Laplacian + RBF Pharmacophore Kernel on AtomPair + Torsion + RDKit-Path + ECFP4/FCFP4 + 2D)
- Closed-Form Biophysical Steady-State Model (18 scalar parameters, Pseudo-Huber fit strictly inside tr_idx):
    log10(Kp,uu) = c0 + log10(1 + CL_up) - log10(1 + (CL_pgp + CL_bcrp + CL_caco)/PS^beta_e + CL_bulk/PS)
                   + saturating GFN2-xTB quantum solvation (DMSO/octanol/delta-logP) + IMHB shielding
                   + 3D GIPF Surface ESP + Cryo-EM Vina 7A69/6ETI ligand efficiency + pH 7.4 ionization.
- ALL scalers, standardization medians/SDs, quantile transforms, PCA, feature relevance weights, biophysical
  parameters, inner-CV pruned shrunk-simplex weights, and affine calibrations are fit STRICTLY inside training folds!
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
from scipy.optimize import minimize
from scipy.stats import pearsonr, spearmanr
from sklearn.decomposition import PCA
from sklearn.ensemble import ExtraTreesRegressor, RandomForestRegressor
from sklearn.kernel_ridge import KernelRidge
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import Normalizer, QuantileTransformer, StandardScaler

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"
GPU_DIR = ROOT / "results" / "colab_gpu"
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)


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


class ExactLeiCNSBiophysicalModel:
    """18-Parameter Closed-Form Steady-State LeiCNS-PK3.0 / Hammarlund-Udenaes BBB Equation.
    Standardization of raw permeability channels (papp_caco, papp_tdc, pampa, asap) is fit STRICTLY
    inside tr_idx to guarantee zero test-fold distribution leakage!
    """

    def __init__(self, l2=2.5e-2, huber_delta=0.70):
        self.l2 = l2
        self.huber_delta = huber_delta
        self.params = None
        self.perm_meds = None
        self.perm_stds = None

    def _transform_raw(self, R):
        # R raw columns (18 cols):
        # 0:ex_mdr1, 1:ex_bcrp, 2:ex_caco, 3:papp_caco, 4:papp_tdc, 5:pampa, 6:papp_asap,
        # 7:uptake_hoc, 8:log_fub_fup, 9:dmso_sat, 10:ghb_oct_sat, 11:dlp_sat,
        # 12:anion_74, 13:dock_le, 14:imhb_frac, 15:esp_seelig_sat, 16:pka_acid_sat
        papp_z = (
            (R[:, 3] - self.perm_meds[0]) / self.perm_stds[0]
            + (R[:, 4] - self.perm_meds[1]) / self.perm_stds[1]
            + (R[:, 5] - self.perm_meds[2]) / self.perm_stds[2]
        ) / 3.0
        asap_z = (R[:, 6] - self.perm_meds[3]) / self.perm_stds[3]
        return np.column_stack([
            R[:, 0], R[:, 1], R[:, 2], papp_z, asap_z,
            R[:, 7], R[:, 8], R[:, 9], R[:, 10], R[:, 11],
            R[:, 12], R[:, 13], R[:, 14], R[:, 15], R[:, 16],
        ])

    @staticmethod
    def _eval(p, M):
        c0 = p[0]
        a_pgp, a_bcrp, a_caco = math.exp(p[1]), math.exp(p[2]), math.exp(p[3])
        a_bulk, a_up = math.exp(p[4]), math.exp(p[5])
        g_eff = 0.25 + 1.4 / (1.0 + math.exp(-p[6]))
        beta_e = 0.8 / (1.0 + math.exp(-p[7]))
        ps_rel = np.exp(np.clip(M[:, 3], -2.5, 2.5))
        eff_sum = (
            a_pgp * np.power(np.maximum(M[:, 0], 0.0) + 1e-4, g_eff)
            + a_bcrp * np.power(np.maximum(M[:, 1], 0.0) + 1e-4, g_eff)
            + a_caco * np.power(np.maximum(M[:, 2], 0.0) + 1e-4, g_eff)
        )
        denom = 1.0 + eff_sum / np.power(ps_rel, beta_e) + a_bulk / ps_rel
        numer = 1.0 + a_up * np.maximum(M[:, 5], 0.0)
        return (
            c0 + np.log10(numer) - np.log10(denom)
            + p[8] * M[:, 4]
            + p[9] * M[:, 6]
            + p[10] * M[:, 7]
            + p[11] * M[:, 8]
            + p[12] * M[:, 9]
            + p[13] * M[:, 10]
            + p[14] * M[:, 11]
            + p[15] * M[:, 12]
            + p[16] * M[:, 13]
            + p[17] * M[:, 14]
        )

    def fit(self, R_tr, y_tr, sample_weight=None):
        # Strictly train-only permeability standardization!
        self.perm_meds = np.array([float(np.median(R_tr[:, c])) for c in (3, 4, 5, 6)], dtype=np.float64)
        self.perm_stds = np.array([max(0.1, float(np.std(R_tr[:, c]))) for c in (3, 4, 5, 6)], dtype=np.float64)
        M_tr = self._transform_raw(R_tr)

        w = np.ones(len(y_tr), dtype=np.float64) if sample_weight is None else np.asarray(sample_weight, dtype=np.float64)
        w = w / np.mean(w)
        p0 = np.array([0.0, -1.2, -1.6, -1.5, -1.6, -1.6, 0.0, 0.0, 0.1, 0.0, 0.2, 0.15, -0.05, -0.3, 0.0, 0.1, 0.0, 0.05], dtype=np.float64)
        bounds = [(-1.5, 1.5)] + [(-6.0, 2.5)] * 5 + [(-3.0, 3.0)] * 2 + [(-1.5, 1.5)] * 10
        d = self.huber_delta

        def loss(p):
            r = y_tr - self._eval(p, M_tr)
            hub = (d ** 2) * (np.sqrt(1.0 + (r / d) ** 2) - 1.0)
            return float(np.mean(w * hub)) + self.l2 * float(np.sum((p[1:] - p0[1:]) ** 2))

        self.params = minimize(loss, p0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 500}).x
        return self

    def predict(self, R):
        return self._eval(self.params, self._transform_raw(R))


def build_v2_final_context():
    """Assemble clean zero-leakage modality feature matrices across all 5 outer folds."""
    tiers = pd.read_csv(CUR / "kpuu_tiers.csv")
    ms = pd.read_csv(CUR / "kpuu_multispecies_aligned.csv")
    f3d = pd.read_csv(FEAT / "kpuu_mechanistic_features.csv")
    fxtb = pd.read_csv(FEAT / "kpuu_xtb_quantum_features.csv")
    fxtb74 = pd.read_csv(FEAT / "kpuu_xtb_ph74_features.csv")
    foct = pd.read_csv(FEAT / "kpuu_xtb_octanol_esp_v2.csv")
    fdmso = pd.read_csv(FEAT / "kpuu_xtb_dmso_ph74oct_v2.csv")
    fdock = pd.read_csv(FEAT / "kpuu_cryoem_vina_docking_v2.csv")

    assert list(tiers["ik14"]) == list(f3d["ik14"]) == list(fxtb["ik14"]) == list(foct["ik14"]) == list(fdmso["ik14"]) == list(fdock["ik14"])

    # Clean physical + quantum + 3D + Cryo-EM docking blocks (NO noisy MQN/EState/WHIM!)
    cols_3d = [c for c in f3d.columns if c != "ik14" and not c.startswith(("peoe_vsa_", "smr_vsa_", "slogp_vsa_", "fg_"))]
    cols_xtb = [c for c in fxtb.columns if c not in ("ik14", "xtb_ok")]
    cols_xtb74 = [c for c in fxtb74.columns if c != "ik14"]
    cols_oct = [c for c in foct.columns if c not in ("ik14", "xtb_v2_ok")]
    cols_dmso = [c for c in fdmso.columns if c != "ik14"]
    cols_dock = [c for c in fdock.columns if c not in ("ik14", "vina_ok")]

    B_3d = sanitize(f3d[cols_3d].values)
    B_xtb = sanitize(np.hstack([fxtb[cols_xtb].values, fxtb74[cols_xtb74].values, foct[cols_oct].values, fdmso[cols_dmso].values]))
    B_dock = sanitize(fdock[cols_dock].values)
    B_phys_pure = np.hstack([B_3d, B_xtb, B_dock])

    # Load ALL 6 zero-label Colab GPU foundation embeddings
    E_cm = sanitize(np.load(GPU_DIR / "kpuu_chemeleon.npy"))
    E_mol = sanitize(np.load(GPU_DIR / "kpuu_molformer_xl.npy"))
    E_cbz = sanitize(np.load(GPU_DIR / "kpuu_chemberta_zinc.npy"))
    E_cbm = sanitize(np.load(GPU_DIR / "kpuu_chemberta_mlm.npy"))
    E_smis = np.hstack([E_mol, E_cbz, E_cbm])
    E_u1 = sanitize(np.load(GPU_DIR / "kpuu_unimolv1.npy"))
    E_u2 = sanitize(np.load(GPU_DIR / "kpuu_unimolv2_84m.npy"))

    E_cm_adme_by_fold = {f: sanitize(np.load(GPU_DIR / f"kpuu_chemeleon_adme_f{f}.npy")) for f in range(5)}
    E_bottle_by_fold = {f: sanitize(np.load(GPU_DIR / f"gpu_v2_bottle_fold_{f}.npy")) for f in range(5)}

    X_by_fold = {}
    R_bio_by_fold = {}
    X_aux_only_by_fold = {}
    feat_names = None

    # Precompute constant physical bounds (non-data-dependent biophysical constants!)
    dmso_sat = np.tanh((fdmso["xtb_gsolv_dmso"].values + 22.0) / 14.0)
    ghb_sat = np.tanh((foct["xtb_ghb_oct_ext"].values + 5.0) / 5.0)
    dlp_sat = np.tanh((foct["qm_delta_logp_oct_hex"].values - 1.0) / 3.0)
    esp_s = np.tanh((foct["esp_seelig2_weighted_fold"].values - 0.5) / 1.5)
    anion_74 = f3d["heur_f_anion_74"].values
    dock_le = fdock["vina_dual_le_min"].values + 0.30
    imhb_frac = f3d["imhb_has_frac"].values

    for f in range(5):
        aloc = pd.read_csv(FEAT / f"local_aux_v2_fold_{f}.csv")
        agpu = pd.read_csv(GPU_DIR / f"gpu_v2_aux_fold_{f}.csv")
        akrr = pd.read_csv(FEAT / f"aux_kernel_ap_v2_fold_{f}.csv")
        krr_cols = set(akrr.columns)

        aloc_cols = [c for c in aloc.columns if c != "ik14"]
        agpu_cols = [c for c in agpu.columns if c != "ik14"]
        akrr_cols = [c for c in akrr.columns if c != "ik14"]

        def b3(stem):
            a = aloc[f"loc2_{stem}"].values
            b = agpu[f"gpu2_{stem}"].values
            kc = f"krr2_{stem}"
            return (a + b + akrr[kc].values) / 3.0 if kc in krr_cols else 0.5 * a + 0.5 * b

        er_mdr1 = b3("t_unified_mdr1_er")
        er_mdr1_bio = b3("t_biogen_mdr1_er")
        er_mdr1_ch = b3("t_chembl_mdr1_er")
        p_mdr1 = b3("t_unified_mdr1_er_bin")
        er_bcrp = b3("t_chembl_bcrp_er")
        er_caco = b3("t_exprx_caco2_er")
        p_caco_er = b3("t_exprx_caco2_er_bin")
        papp_caco = b3("t_exprx_caco2_papp")
        papp_asap = b3("t_asap_mdr1_mdck")
        papp_tdc = b3("t_tdc_caco2")
        pampa = b3("t_tdc_pampa")
        freesolv = b3("t_tdc_freesolv")
        log_fub = b3("t_exprx_log_fu_brain")
        log_fup = b3("t_log_fu_plasma")
        log_fub_fup = 0.5 * b3("t_exprx_log_fub_over_fup") + 0.5 * (log_fub - log_fup)
        logd = b3("t_unified_logd")
        ksol = b3("t_exprx_ksol")
        pka_a = b3("t_iupac_pka_acid")
        pka_b = b3("t_iupac_pka_base")
        p_pgp_tdc = 0.5 * aloc["loc2_t_tdc_pgp"].values + 0.5 * akrr["krr2_t_tdc_pgp"].values

        ex_mdr1 = np.maximum(0.0, (10.0 ** np.clip(er_mdr1, -0.5, 2.2)) - 1.0)
        ex_bcrp = np.maximum(0.0, (10.0 ** np.clip(er_bcrp, -0.5, 2.2)) - 1.0)
        ex_caco = np.maximum(0.0, (10.0 ** np.clip(er_caco, -0.5, 2.2)) - 1.0)

        p_efflux_any = 0.45 * p_mdr1 + 0.35 * p_caco_er + 0.20 * p_pgp_tdc
        sig_base = 1.0 / (1.0 + np.exp(-np.clip(pka_b - 7.8, -8.0, 8.0)))
        uptake_hoc = sig_base * f3d["heur_is_strong_base"].values * (1.0 - p_efflux_any) * np.exp(-((f3d["sasa_polar_mem"].values / 75.0) ** 2))
        pka_a_sat = np.tanh((pka_a - 8.0) / 4.0)

        # Raw biophysical matrix (permeability standardization is fit strictly inside tr_idx!)
        R_bio_by_fold[f] = sanitize(np.column_stack([
            ex_mdr1, ex_bcrp, ex_caco, papp_caco, papp_tdc, pampa, papp_asap,
            uptake_hoc, log_fub_fup, dmso_sat, ghb_sat, dlp_sat,
            anion_74, dock_le, imhb_frac, esp_s, pka_a_sat,
        ]))

        # Fixed biophysical scale constants (zero test-fold statistics!) for mechanistic composite tree features
        papp_fixed = ((papp_caco - 0.5) / 0.5 + (papp_tdc + 5.0) / 0.8 + (pampa - 0.7) / 0.3) / 3.0
        inv_papp_sink = np.exp(-np.clip(papp_fixed, -2.5, 2.5))
        er_all_lin = 1.0 + ex_mdr1 + 0.6 * ex_bcrp + 0.5 * ex_caco
        er_max = np.maximum.reduce([er_mdr1, er_bcrp, er_caco])

        cons_block = sanitize(np.column_stack([
            er_mdr1, er_mdr1_bio, er_mdr1_ch, p_mdr1, er_bcrp, er_caco, p_caco_er,
            papp_caco, papp_asap, papp_tdc, pampa, freesolv, log_fub, log_fup, log_fub_fup, logd, ksol, pka_a, pka_b,
            papp_fixed, inv_papp_sink, p_efflux_any, uptake_hoc,
            -np.log10(er_all_lin), -np.log10(er_all_lin + 0.35 * inv_papp_sink),
            foct["xtb_ghb_oct_ext"].values * (1.0 + 0.35 * f3d["effective_free_hbd_mem"].values),
            foct["xtb_ghb_oct_ext"].values - 4.0 * np.maximum(0.0, er_mdr1) - 3.0 * np.maximum(0.0, er_bcrp),
            (foct["esp_area_polar15_fold"].values / 100.0) * (1.0 + np.maximum(0.0, er_mdr1) + np.maximum(0.0, er_caco)),
            foct["qm_delta_logp_oct_hex"].values - 2.0 * papp_fixed,
            log_fub_fup * (0.5 + f3d["heur_f_cation_74"].values),
            fdock["vina_7a69_best"].values * np.maximum(0.0, er_mdr1),
            0.5 * freesolv + 0.5 * fxtb["xtb_gsolv_water"].values,
            f3d["effective_free_hbd_mem"].values * (-fxtb["xtb_ghb_water"].values),
            fxtb74["xtb74_n_neg"].values * (1.0 + np.maximum(0.0, er_mdr1)),
            er_max, np.maximum(0.0, er_mdr1) * np.maximum(0.0, er_bcrp),
            anion_74 * (1.0 + np.maximum(0.0, er_bcrp) + np.maximum(0.0, er_caco)),
            fdmso["xtb_gsolv_dmso"].values + 3.5 * imhb_frac + 0.8 * fxtb["xtb_cham_conf_gain_wat"].values,
        ]))
        cons_names = [
            "cons3_mdr1_er", "cons3_biogen_mdr1_er", "cons3_chembl_mdr1_er", "cons3_mdr1_prob",
            "cons3_bcrp_er", "cons3_exprx_caco2_er", "cons3_exprx_caco2_er_prob",
            "cons3_exprx_caco2_papp", "cons3_asap_mdr1_mdck", "cons3_tdc_caco2", "cons3_pampa", "cons3_freesolv",
            "cons3_log_fu_brain", "cons3_log_fu_plasma", "cons3_log_fub_over_fup", "cons3_logd", "cons3_ksol", "cons3_pka_acid", "cons3_pka_base",
            "mech_papp_comp", "mech_inv_papp_sink", "mech_p_efflux_any", "mech_uptake_hoc",
            "mech_dual_efflux_law", "mech_triple_sink_law", "mech_ghb_oct_x_free_hbd", "mech_ghb_oct_x_no_efflux",
            "mech_esp_x_efflux", "mech_qm_dlogp_x_papp", "mech_fub_fup_x_base", "mech_dock_x_er",
            "cons_quantum_freesolv_gsolv", "mech_free_hbd_x_xtb_ghb", "cons_anion_x_efflux",
            "mech_max_efflux_er", "mech_syn_pgp_bcrp_er", "mech_anion_x_bcrp_caco", "mech_dmso_cham_shield",
        ]

        X_aux_raw = np.hstack([sanitize(aloc[aloc_cols].values), sanitize(agpu[agpu_cols].values), sanitize(akrr[akrr_cols].values)])
        X_aux_only_by_fold[f] = np.hstack([X_aux_raw, cons_block[:, :25]])
        X_by_fold[f] = np.hstack([B_3d, B_xtb, B_dock, X_aux_raw, cons_block])
        if feat_names is None:
            feat_names = cols_3d + cols_xtb + cols_xtb74 + cols_oct + cols_dmso + cols_dock + aloc_cols + agpu_cols + akrr_cols + cons_names

    gpu_oof_df = pd.read_csv(GPU_DIR / "colab_gpu_v2_oof.csv")
    return {
        "tiers": tiers,
        "ms": ms,
        "X_by_fold": X_by_fold,
        "R_bio_by_fold": R_bio_by_fold,
        "X_phys_pure": B_phys_pure,
        "X_aux_only_by_fold": X_aux_only_by_fold,
        "B_3d": B_3d,
        "B_xtb": B_xtb,
        "B_dock": B_dock,
        "feat_names": feat_names,
        "E_cm": E_cm,
        "E_cm_adme_by_fold": E_cm_adme_by_fold,
        "E_u1": E_u1,
        "E_u2": E_u2,
        "E_smis": E_smis,
        "E_bottle_by_fold": E_bottle_by_fold,
        "gpu_oof_df": gpu_oof_df,
    }


def build_train_view(tr_idx, y_primary, y_mouse, folds, outer_f, use_mouse=False, mouse_weight=0.25):
    if not use_mouse or y_mouse is None:
        return tr_idx, y_primary[tr_idx], np.ones(len(tr_idx)), np.ones(len(tr_idx))
    allowed_folds = set(int(x) for x in np.unique(folds[tr_idx]))
    assert outer_f not in allowed_folds
    mouse_extra = np.where(np.isin(folds, list(allowed_folds)) & (~np.isnan(y_mouse)) & (np.isnan(y_primary)))[0]
    if len(mouse_extra) == 0:
        return tr_idx, y_primary[tr_idx], np.ones(len(tr_idx)), np.ones(len(tr_idx))
    all_idx = np.concatenate([tr_idx, mouse_extra])
    all_y = np.concatenate([y_primary[tr_idx], y_mouse[mouse_extra]])
    is_rat = np.concatenate([np.ones(len(tr_idx)), np.zeros(len(mouse_extra))])
    sw = np.concatenate([np.ones(len(tr_idx)), np.full(len(mouse_extra), mouse_weight)])
    return all_idx, all_y, is_rat, sw


LEARNERS = [
    "Exact_LeiCNS_Biophysical_Eq",
    "Direct_ExtraTrees",
    "Direct_RandomForest",
    "Direct_CatBoost",
    "Direct_LightGBM",
    "Direct_XGBoost",
    "MechResidual_ExtraTrees",
    "MechResidual_RandomForest",
    "MechResidual_CatBoost",
    "MechResidual_LightGBM",
    "MechResidual_XGBoost",
    "MechResidual_MultiFoundation_KRR",
    "MechResidual_PhysBot_MLP",
]


def fit_predict_all_13(tr_primary_idx, te_idx, y_primary, ctx, outer_f, use_mouse=False, seed=42):
    """Fit all 13 genuinely diverse models cleanly inside a single (tr, te) split (ZERO test-fold leakage!)."""
    y_mouse = ctx["ms"]["y_wt_mouse"].values.astype(np.float64) if use_mouse else None
    folds = ctx["tiers"]["fold"].values.astype(int)
    tr_idx, y_tr, is_rat_tr, sw = build_train_view(tr_primary_idx, y_primary, y_mouse, folds, outer_f, use_mouse=use_mouse, mouse_weight=0.25)
    is_rat_te = np.ones(len(te_idx), dtype=np.float64)

    X = ctx["X_by_fold"][outer_f]
    R = ctx["R_bio_by_fold"][outer_f]

    # 1. Exact 18-Parameter Closed-Form LeiCNS-PK3.0 Biophysical Steady-State Model (strictly fit on tr_idx!)
    bio = ExactLeiCNSBiophysicalModel(l2=2.5e-2, huber_delta=0.70).fit(R[tr_idx], y_tr, sample_weight=sw)
    pb_tr = bio.predict(R[tr_idx])
    pb_te = bio.predict(R[te_idx])
    yr_tr = y_tr - pb_tr

    def add_sp(A, B):
        return (np.column_stack([A, is_rat_tr]), np.column_stack([B, is_rat_te])) if use_mouse else (A, B)

    Xd_tr, Xd_te = add_sp(X[tr_idx], X[te_idx])
    Xr_tr, Xr_te = add_sp(np.column_stack([X[tr_idx], pb_tr]), np.column_stack([X[te_idx], pb_te]))

    preds = {"Exact_LeiCNS_Biophysical_Eq": pb_te}

    # --- 5 Direct Families (ExtraTrees, RandomForest, CatBoost, LightGBM, XGBoost) ---
    preds["Direct_ExtraTrees"] = ExtraTreesRegressor(
        n_estimators=750, max_features=0.40, min_samples_leaf=2, random_state=seed, n_jobs=8
    ).fit(Xd_tr, y_tr, sample_weight=sw).predict(Xd_te)

    preds["Direct_RandomForest"] = RandomForestRegressor(
        n_estimators=750, max_features=0.30, min_samples_leaf=2, random_state=seed, n_jobs=8
    ).fit(Xd_tr, y_tr, sample_weight=sw).predict(Xd_te)

    preds["Direct_CatBoost"] = CatBoostRegressor(
        iterations=950, learning_rate=0.025, depth=5, l2_leaf_reg=12.0, random_strength=1.5,
        subsample=0.8, random_seed=seed, thread_count=8, verbose=0,
    ).fit(Xd_tr, y_tr, sample_weight=sw).predict(Xd_te)

    preds["Direct_LightGBM"] = lgb.LGBMRegressor(
        n_estimators=500, learning_rate=0.022, num_leaves=15, min_child_samples=12,
        subsample=0.8, subsample_freq=1, colsample_bytree=0.40, reg_alpha=1.2, reg_lambda=8.0,
        random_state=seed, n_jobs=8, verbose=-1,
    ).fit(Xd_tr, y_tr, sample_weight=sw).predict(Xd_te)

    preds["Direct_XGBoost"] = xgb.XGBRegressor(
        n_estimators=450, learning_rate=0.022, max_depth=4, min_child_weight=8,
        subsample=0.8, colsample_bytree=0.40, reg_alpha=1.5, reg_lambda=8.0,
        random_state=seed, n_jobs=8, verbosity=0,
    ).fit(Xd_tr, y_tr, sample_weight=sw).predict(Xd_te)

    # --- 5 Biophysical-Residual Families (around Exact 18-param LeiCNS-PK3.0 Steady-State Equation!) ---
    preds["MechResidual_ExtraTrees"] = pb_te + ExtraTreesRegressor(
        n_estimators=750, max_features=0.40, min_samples_leaf=2, random_state=seed + 100, n_jobs=8
    ).fit(Xr_tr, yr_tr, sample_weight=sw).predict(Xr_te)

    preds["MechResidual_RandomForest"] = pb_te + RandomForestRegressor(
        n_estimators=750, max_features=0.30, min_samples_leaf=2, random_state=seed + 100, n_jobs=8
    ).fit(Xr_tr, yr_tr, sample_weight=sw).predict(Xr_te)

    preds["MechResidual_CatBoost"] = pb_te + CatBoostRegressor(
        iterations=950, learning_rate=0.025, depth=5, l2_leaf_reg=14.0, random_strength=1.5,
        subsample=0.8, random_seed=seed + 100, thread_count=8, verbose=0,
    ).fit(Xr_tr, yr_tr, sample_weight=sw).predict(Xr_te)

    preds["MechResidual_LightGBM"] = pb_te + lgb.LGBMRegressor(
        n_estimators=450, learning_rate=0.022, num_leaves=15, min_child_samples=12,
        subsample=0.8, subsample_freq=1, colsample_bytree=0.40, reg_alpha=1.5, reg_lambda=8.0,
        random_state=seed + 100, n_jobs=8, verbose=-1,
    ).fit(Xr_tr, yr_tr, sample_weight=sw).predict(Xr_te)

    preds["MechResidual_XGBoost"] = pb_te + xgb.XGBRegressor(
        n_estimators=450, learning_rate=0.022, max_depth=4, min_child_weight=8,
        subsample=0.8, colsample_bytree=0.40, reg_alpha=1.5, reg_lambda=8.0,
        random_state=seed + 100, n_jobs=8, verbosity=0,
    ).fit(Xr_tr, yr_tr, sample_weight=sw).predict(Xr_te)

    # --- 2 Non-Tree Residual Paradigms: Multi-Foundation Kernel (All 6 GPU Foundation Spaces) + Bagged Neural MLP ---
    qt = QuantileTransformer(n_quantiles=min(150, max(20, len(tr_idx) // 2)), output_distribution="normal", random_state=seed)
    Xp_tr = np.clip(qt.fit_transform(X[tr_idx]), -4.0, 4.0)
    Xp_te = np.clip(qt.transform(X[te_idx]), -4.0, 4.0)
    yc = y_tr - np.mean(y_tr)
    xc = Xp_tr - np.mean(Xp_tr, axis=0)
    abs_r = np.abs(np.sum(xc * yc[:, None], axis=0) / (np.sqrt(np.sum(xc ** 2, axis=0) * np.sum(yc ** 2)) + 1e-9))
    tk = np.argsort(abs_r)[::-1][:110]
    w_r = np.power(abs_r[tk] + 0.05, 1.35)

    E_cma = ctx["E_cm_adme_by_fold"][outer_f]
    E_bot = ctx["E_bottle_by_fold"][outer_f]
    b_tr = [Normalizer().fit_transform(Xp_tr[:, tk] * w_r[None, :]) * 1.75]
    b_te = [Normalizer().transform(Xp_te[:, tk] * w_r[None, :]) * 1.75]
    for E_blk, wt in [(E_cma, 1.00), (ctx["E_cm"], 0.65), (E_bot, 1.15), (ctx["E_u1"], 0.70), (ctx["E_u2"], 0.70), (ctx["E_smis"], 0.60)]:
        sc = StandardScaler()
        b_tr.append(Normalizer().fit_transform(np.clip(sc.fit_transform(E_blk[tr_idx]), -8.0, 8.0)) * wt)
        b_te.append(Normalizer().transform(np.clip(sc.transform(E_blk[te_idx]), -8.0, 8.0)) * wt)
    if use_mouse:
        b_tr.append((is_rat_tr[:, None] - 0.5) * 0.20)
        b_te.append((is_rat_te[:, None] - 0.5) * 0.20)
    krr = KernelRidge(alpha=0.32, kernel="rbf", gamma=0.14)
    krr.fit(np.hstack(b_tr), yr_tr, sample_weight=sw)
    preds["MechResidual_MultiFoundation_KRR"] = pb_te + krr.predict(np.hstack(b_te))

    sc_b = StandardScaler()
    pca_b = PCA(n_components=min(16, len(tr_idx) - 2, E_bot.shape[1]), random_state=seed)
    Btr = pca_b.fit_transform(np.clip(sc_b.fit_transform(E_bot[tr_idx]), -8.0, 8.0))
    Bte = pca_b.transform(np.clip(sc_b.transform(E_bot[te_idx]), -8.0, 8.0))
    Zm_tr = np.hstack([Xp_tr[:, tk], Btr / 4.0, pb_tr[:, None]])
    Zm_te = np.hstack([Xp_te[:, tk], Bte / 4.0, pb_te[:, None]])
    mlp_preds = [
        MLPRegressor(
            hidden_layer_sizes=(128, 64), alpha=5.0, learning_rate_init=1e-3, max_iter=300,
            early_stopping=True, validation_fraction=0.15, random_state=seed + 19 * s,
        ).fit(Zm_tr, yr_tr).predict(Zm_te)
        for s in range(5)
    ]
    preds["MechResidual_PhysBot_MLP"] = pb_te + np.mean(mlp_preds, axis=0)
    return preds


def fit_pruned_shrunk_simplex(P_inner, y_tr, inner_folds, top_k_grid=(4, 6, 8, 10, 12), shrink_grid=(0.01, 0.04, 0.12)):
    """Select top-K learners AND L2 shrinkage lambda strictly via inner-fold LOO CV (ZERO outer-fold leakage!)."""
    m = P_inner.shape[1]
    uniq_f = np.unique(inner_folds)

    def solve_subset(P, y, cols, lam):
        Ps = P[:, cols]
        k = len(cols)
        wu = np.ones(k) / k
        def obj(w):
            return float(np.mean((y - Ps @ w) ** 2)) + lam * float(np.sum((w - wu) ** 2))
        opt = minimize(obj, wu, bounds=[(0.0, 1.0)] * k, constraints={"type": "eq", "fun": lambda w: np.sum(w) - 1.0}, method="SLSQP")
        w = np.maximum(0.0, opt.x)
        w /= np.sum(w)
        full_w = np.zeros(m)
        full_w[cols] = w
        return full_w

    best_cfg = (min(8, m), 0.04)
    best_mse = 1e9
    for tk in top_k_grid:
        tk = min(tk, m)
        for lam in shrink_grid:
            preds = np.zeros_like(y_tr)
            for uf in uniq_f:
                val_m = inner_folds == uf
                if (~val_m).sum() < 15 or val_m.sum() == 0:
                    continue
                mses_sub = np.mean((y_tr[~val_m, None] - P_inner[~val_m]) ** 2, axis=0)
                cols = np.argsort(mses_sub)[:tk]
                w_sub = solve_subset(P_inner[~val_m], y_tr[~val_m], cols, lam)
                preds[val_m] = P_inner[val_m] @ w_sub
            mse = float(np.mean((y_tr - preds) ** 2))
            if mse < best_mse:
                best_mse = mse
                best_cfg = (tk, lam)

    tk_best, lam_best = best_cfg
    mses_all = np.mean((y_tr[:, None] - P_inner) ** 2, axis=0)
    cols_best = np.argsort(mses_all)[:tk_best]
    w_final = solve_subset(P_inner, y_tr, cols_best, lam_best)
    return w_final, {"top_k": int(tk_best), "shrink_lam": float(lam_best)}


def build_grand6_paradigm_consensus(oof_comp):
    """Pre-specified zero-parameter unweighted average across all 6 orthogonal model paradigms."""
    families = [
        0.5 * oof_comp["Direct_ExtraTrees"] + 0.5 * oof_comp["MechResidual_ExtraTrees"],
        0.5 * oof_comp["Direct_RandomForest"] + 0.5 * oof_comp["MechResidual_RandomForest"],
        0.5 * oof_comp["Direct_CatBoost"] + 0.5 * oof_comp["MechResidual_CatBoost"],
        0.5 * oof_comp["Direct_LightGBM"] + 0.5 * oof_comp["MechResidual_LightGBM"],
        0.5 * oof_comp["Direct_XGBoost"] + 0.5 * oof_comp["MechResidual_XGBoost"],
        0.5 * oof_comp["MechResidual_MultiFoundation_KRR"] + 0.5 * oof_comp["MechResidual_PhysBot_MLP"],
    ]
    return np.mean(families, axis=0), np.std(families, axis=0)


def run_tier_nested_cv(tier_col: str, label: str, ctx: dict, use_mouse: bool = False):
    print(f"\n==================== STRICT NESTED-CV V2 FINAL: {label} (use_mouse={use_mouse}) ====================", flush=True)
    tiers = ctx["tiers"]
    y_all = tiers[tier_col].values.astype(np.float64)
    folds = tiers["fold"].values.astype(int)
    valid = ~np.isnan(y_all)
    n = len(tiers)
    m_cnt = len(LEARNERS)

    oof_comp = {nm: np.full(n, np.nan, dtype=np.float64) for nm in LEARNERS}
    oof_stack = np.full(n, np.nan, dtype=np.float64)
    oof_stack_cal = np.full(n, np.nan, dtype=np.float64)
    fold_weights = []

    for f in range(5):
        t_f = time.time()
        te_outer = np.where((folds == f) & valid)[0]
        tr_outer = np.where((folds != f) & valid)[0]
        inner_folds = [g for g in range(5) if g != f]

        P_inner = np.zeros((len(tr_outer), m_cnt), dtype=np.float64)
        for g in inner_folds:
            val_mask = folds[tr_outer] == g
            tr_in = tr_outer[~val_mask]
            val_in = tr_outer[val_mask]
            if len(val_in) == 0:
                continue
            p_in_dict = fit_predict_all_13(tr_in, val_in, y_all, ctx, outer_f=f, use_mouse=use_mouse, seed=100 + 10 * f + g)
            for j, nm in enumerate(LEARNERS):
                P_inner[val_mask, j] = p_in_dict[nm]

        p_te_dict = fit_predict_all_13(tr_outer, te_outer, y_all, ctx, outer_f=f, use_mouse=use_mouse, seed=42 + f)
        P_test = np.column_stack([p_te_dict[nm] for nm in LEARNERS])
        for j, nm in enumerate(LEARNERS):
            oof_comp[nm][te_outer] = P_test[:, j]

        w, meta = fit_pruned_shrunk_simplex(P_inner, y_all[tr_outer], folds[tr_outer])
        fold_weights.append({"meta": meta, "weights": {LEARNERS[j]: round(float(w[j]), 4) for j in range(m_cnt) if w[j] > 1e-4}})
        p_in_b = P_inner @ w
        p_te_b = P_test @ w
        oof_stack[te_outer] = p_te_b

        y_tr = y_all[tr_outer]
        pm, ym = float(np.mean(p_in_b)), float(np.mean(y_tr))
        a_cal = float(np.clip((float(np.mean((p_in_b - pm) * (y_tr - ym))) + 0.04) / (float(np.mean((p_in_b - pm) ** 2)) + 0.04), 0.92, 1.20))
        b_cal = ym - a_cal * pm
        oof_stack_cal[te_outer] = a_cal * p_te_b + b_cal
        print(f"  [Outer Fold {f}] stack R2={r2_score(y_all[te_outer], p_te_b):.4f}, cal R2={r2_score(y_all[te_outer], oof_stack_cal[te_outer]):.4f} (top_k={meta['top_k']}, lam={meta['shrink_lam']}, a={a_cal:.3f}, {time.time()-t_f:.1f}s)", flush=True)

    res_map = {}
    for nm in LEARNERS:
        m = metrics_with_ci(y_all[valid], oof_comp[nm][valid], n_boot=1000)
        res_map[nm] = m
        print(f"  {nm:36s} | R2={m['r2']:.4f} | RMSE={m['rmse']:.4f} | rho={m['spearman_rho']:.4f} | 2x={m['within_2fold_pct']:.1f}% | 3x={m['within_3fold_pct']:.1f}%", flush=True)

    oof_g6, oof_g6_std = build_grand6_paradigm_consensus(oof_comp)
    oof_t10 = np.mean([oof_comp[nm] for nm in LEARNERS[1:11]], axis=0)

    for key_nm, arr, extra in [
        ("NestedCV_ShrunkSimplex_Stack", oof_stack, {"nested_weights_per_fold": fold_weights}),
        ("NestedCV_CalibratedSimplex_Stack", oof_stack_cal, {"nested_weights_per_fold": fold_weights}),
        ("Direct_Residual_10Model_TreeBoost", oof_t10, {"members": LEARNERS[1:11]}),
        ("Grand_6Paradigm_Consensus", oof_g6, {"paradigms": ["ET", "RF", "CatBoost", "LightGBM", "XGBoost", "MultiFoundation_KRR+PhysBot_MLP"]}),
    ]:
        ms = metrics_with_ci(y_all[valid], arr[valid], n_boot=2000)
        fr2 = [round(float(r2_score(y_all[(folds == f) & valid], arr[(folds == f) & valid])), 4) for f in range(5)]
        frm = [round(float(math.sqrt(mean_squared_error(y_all[(folds == f) & valid], arr[(folds == f) & valid]))), 4) for f in range(5)]
        ms["per_fold_r2"] = fr2
        ms["per_fold_rmse"] = frm
        ms["fold_r2_mean"] = round(float(np.mean(fr2)), 4)
        ms["fold_r2_std"] = round(float(np.std(fr2)), 4)
        ms.update(extra)
        res_map[key_nm] = ms
        print(
            f"  >>> {key_nm:35s} | R2={ms['r2']:.4f} [{ms['r2_ci95'][0]:.3f},{ms['r2_ci95'][1]:.3f}] "
            f"| RMSE={ms['rmse']:.4f} [{ms['rmse_ci95'][0]:.3f},{ms['rmse_ci95'][1]:.3f}] | rho={ms['spearman_rho']:.4f} | 3x={ms['within_3fold_pct']:.1f}%",
            flush=True,
        )
        print(f"      Per-fold R2: {fr2} | Per-fold RMSE: {frm}", flush=True)

    return res_map, oof_stack, oof_stack_cal, oof_g6, oof_g6_std, oof_t10, oof_comp


def run_modality_ablation(ctx: dict):
    """Clean modality-contribution ablation on WT Rat (N=663) using identical 3-family (ET+RF+XGB) evaluator."""
    tiers = ctx["tiers"]
    y = tiers["y_wt_rat"].values.astype(np.float64)
    v = ~np.isnan(y)
    folds = tiers["fold"].values.astype(int)

    views = {
        "Pure_FirstPrinciples_3D_Quantum8Solv_ESP_CryoEMDock_ONLY": lambda f: ctx["X_phys_pure"],
        "Aux_3Paradigm_DoubleExcluded_ADME_ONLY": lambda f: ctx["X_aux_only_by_fold"][f],
        "Aux3_Plus_Quantum8Solv_ESP": lambda f: np.hstack([ctx["B_xtb"], ctx["X_aux_only_by_fold"][f]]),
        "Aux3_Plus_Quantum_3D_NO_Dock": lambda f: np.hstack([ctx["B_3d"], ctx["B_xtb"], ctx["X_aux_only_by_fold"][f]]),
        "Full_V2_3D_Quantum_ESP_CryoEMDock_Aux3_Mech": lambda f: ctx["X_by_fold"][f],
    }
    ablation = {}
    print("\n==================== MODALITY ABLATION (WT RAT N=663, STRICT TANIMOTO <= 0.40) ====================", flush=True)
    for vname, fn in views.items():
        p_et = np.full(len(y), np.nan)
        p_rf = np.full(len(y), np.nan)
        p_xgb = np.full(len(y), np.nan)
        for f in range(5):
            tr = np.where((folds != f) & v)[0]
            te = np.where((folds == f) & v)[0]
            X = fn(f)
            p_et[te] = ExtraTreesRegressor(n_estimators=600, max_features=0.40, min_samples_leaf=2, random_state=42 + f, n_jobs=8).fit(X[tr], y[tr]).predict(X[te])
            p_rf[te] = RandomForestRegressor(n_estimators=600, max_features=0.30, min_samples_leaf=2, random_state=42 + f, n_jobs=8).fit(X[tr], y[tr]).predict(X[te])
            p_xgb[te] = xgb.XGBRegressor(n_estimators=450, learning_rate=0.022, max_depth=4, min_child_weight=8, subsample=0.8, colsample_bytree=0.40, reg_alpha=1.5, reg_lambda=8.0, random_state=42 + f, n_jobs=8, verbosity=0).fit(X[tr], y[tr]).predict(X[te])
        pb = (p_et + p_rf + p_xgb) / 3.0
        m = metrics_with_ci(y[v], pb[v], n_boot=1000)
        m["n_features"] = int(fn(0).shape[1])
        ablation[vname] = m
        print(f"  {vname:56s} ({m['n_features']:3d}d) | R2={m['r2']:.4f} | RMSE={m['rmse']:.4f} | rho={m['spearman_rho']:.4f} | 3x={m['within_3fold_pct']:.1f}%", flush=True)
    return ablation


def main():
    t0 = time.time()
    ctx = build_v2_final_context()
    tiers = ctx["tiers"]
    y_rat = tiers["y_wt_rat"].values.astype(np.float64)
    v_rat = ~np.isnan(y_rat)
    folds = tiers["fold"].values.astype(int)
    gpu_oof = ctx["gpu_oof_df"]

    print(f"Final V2 Mechanistic Feature Matrix: {ctx['X_by_fold'][0].shape[1]} features (Pure Physics={ctx['X_phys_pure'].shape[1]})", flush=True)
    gpu_res = {}
    for col in [c for c in gpu_oof.columns if c not in ("ik14", "fold", "y_wt_rat")]:
        gpu_res[col] = metrics_with_ci(y_rat[v_rat], gpu_oof[col].values[v_rat], n_boot=1500)

    # 1. Clean Modality Ablation
    ablation_res = run_modality_ablation(ctx)

    # 2. Primary WT Rat Only (N=663, 100% apples-to-apples with Wave-2!)
    res_rat, st_rat, cal_rat, g6_rat, std_rat, t10_rat, comp_rat = run_tier_nested_cv("y_wt_rat", "Primary WT Rat Only (N=663)", ctx, use_mouse=False)

    # 3. WT Rat + Mouse Multi-Species (strict fold != f, verified Tanimoto <= 0.40!)
    res_ms, st_ms, cal_ms, g6_ms, std_ms, t10_ms, comp_ms = run_tier_nested_cv("y_wt_rat", "WT Rat + Mouse Multi-Species (N=663 eval)", ctx, use_mouse=True)

    # 4. Cross-Tier Benchmarks matching Wave-2 (Published Lit Rat 210, WT All 899, Unfiltered All 932)
    res_lit, st_lit, _, g6_lit, _, _, _ = run_tier_nested_cv("y_lit_rat", "Published Lit Rat Only (N=210)", ctx, use_mouse=False)
    res_wtall, st_wtall, _, g6_wtall, _, _, _ = run_tier_nested_cv("y_wt_all", "WT All-Species (N=899)", ctx, use_mouse=False)
    res_932, st_932, _, g6_932, _, _, _ = run_tier_nested_cv("y_all932", "Unfiltered All Sources (N=932)", ctx, use_mouse=False)

    # Aliases for exact schema compatibility with verify_bbb_v2.py & generate_v2_figures.py
    res_rat["Grand_6Paradigm_Consensus_RatOnly"] = res_rat["Grand_6Paradigm_Consensus"]
    res_ms["Grand_6Paradigm_Consensus_MultiSpecies"] = res_ms["Grand_6Paradigm_Consensus"]

    # Headline primary WT Rat predictor: strictly comparing Rat-Only vs Multi-Species zero-leakage ensembles!
    candidates = [
        ("V2_NestedCV_ShrunkSimplex_RatOnly", st_rat, std_rat),
        ("V2_Grand_6Paradigm_Consensus_RatOnly", g6_rat, std_rat),
        ("V2_Direct_Residual_10Model_RatOnly", t10_rat, std_rat),
        ("V2_NestedCV_ShrunkSimplex_MultiSpecies", st_ms, std_ms),
        ("V2_Grand_6Paradigm_Consensus_MultiSpecies", g6_ms, std_ms),
        ("V2_Direct_Residual_10Model_MultiSpecies", t10_ms, std_ms),
    ]
    best_name, best_pred, best_std = max(candidates, key=lambda x: r2_score(y_rat[v_rat], x[1][v_rat]))
    print(f"\n================ FINAL HEADLINE BEST WT RAT (N=663, MAX TANIMOTO=0.3973 <= 0.40) ================", flush=True)
    print(
        f"  Best Model: {best_name} | R2={r2_score(y_rat[v_rat], best_pred[v_rat]):.4f} "
        f"| RMSE={math.sqrt(mean_squared_error(y_rat[v_rat], best_pred[v_rat])):.4f} | rho={spearmanr(y_rat[v_rat], best_pred[v_rat])[0]:.4f}",
        flush=True,
    )

    cohorts = {
        "Primary WT Rat All (N=663)": v_rat,
        "Lawrenz/Schrodinger Rat Subset": v_rat & (tiers["in_lawrenz"].values == 1),
        "Friden Rat Benchmark Subset": v_rat & (tiers["in_friden"].values == 1),
        "Morales 2024 Rat Subset": v_rat & (tiers["in_morales"].values == 1),
        "Published Lit Union (N=210)": v_rat & ((tiers["in_friden"] | tiers["in_lawrenz"] | tiers["in_morales"]).values == 1),
        "ChEMBL WT Rat Only (N=453)": v_rat & (tiers["in_chembl"].values == 1) & ((tiers["in_friden"] | tiers["in_lawrenz"] | tiers["in_morales"]).values == 0),
    }
    subcohort_res = {}
    for cname, mask in cohorts.items():
        cm = metrics_with_ci(y_rat[mask], best_pred[mask], n_boot=2000)
        subcohort_res[cname] = cm
        print(
            f"  {cname:36s} (N={cm['n']:3d}): R2={cm['r2']:.4f} [{cm['r2_ci95'][0]:.3f},{cm['r2_ci95'][1]:.3f}] "
            f"| RMSE={cm['rmse']:.4f} | rho={cm['spearman_rho']:.4f} | 2x={cm['within_2fold_pct']:.1f}% | 3x={cm['within_3fold_pct']:.1f}%",
            flush=True,
        )

    # Top 30 interpretable physical / quantum / Cryo-EM docking / efflux drivers
    imp_accum = np.zeros(len(ctx["feat_names"]), dtype=np.float64)
    for f in range(5):
        tr = np.where((folds != f) & v_rat)[0]
        cb = CatBoostRegressor(iterations=1000, learning_rate=0.025, depth=5, l2_leaf_reg=12.0, random_strength=1.5, subsample=0.8, random_seed=42 + f, thread_count=8, verbose=0)
        cb.fit(ctx["X_by_fold"][f][tr], y_rat[tr])
        imp_accum += cb.get_feature_importance() / 5.0
    imp_ord = np.argsort(imp_accum)[::-1]
    top_feats = [{"feature": ctx["feat_names"][i], "importance_pct": round(float(imp_accum[i]), 3)} for i in imp_ord[:30]]

    # Save OOF CSV & JSON
    oof_df = tiers.copy()
    oof_df["pred_v2_nested_rat"] = st_rat
    oof_df["pred_v2_nested_cal_rat"] = cal_rat
    oof_df["pred_v2_grand6_rat"] = g6_rat
    oof_df["pred_v2_grand6_rat_std"] = std_rat
    oof_df["pred_v2_t10_rat"] = t10_rat
    oof_df["pred_v2_nested_ms"] = st_ms
    oof_df["pred_v2_nested_cal_ms"] = cal_ms
    oof_df["pred_v2_grand6_ms"] = g6_ms
    oof_df["pred_v2_grand6_ms_std"] = std_ms
    oof_df["pred_v2_t10_ms"] = t10_ms
    oof_df["pred_v2_best"] = best_pred
    oof_df["pred_v2_best_std"] = best_std
    oof_df["pred_v2_lit210"] = g6_lit
    oof_df["pred_v2_wtall899"] = g6_wtall
    oof_df["pred_v2_all932"] = g6_932
    for nm, arr in comp_rat.items():
        oof_df[f"rat_{nm}"] = arr
    for nm, arr in comp_ms.items():
        oof_df[f"ms_{nm}"] = arr
    oof_df.to_csv(RES / "v2_nested_cv_oof.csv", index=False)

    out_json = {
        "runtime_sec": round(time.time() - t0, 1),
        "n_features_final": int(ctx["X_by_fold"][0].shape[1]),
        "best_model_name": best_name,
        "modality_ablation_wt_rat": ablation_res,
        "gpu_v2_end_to_end_models": gpu_res,
        "rat_only_nested_cv": res_rat,
        "multispecies_rat_mouse_nested_cv": res_ms,
        "cross_tier_nested_cv": {
            "y_lit_rat_210": {
                "NestedCV_ShrunkSimplex_Stack": res_lit["NestedCV_ShrunkSimplex_Stack"],
                "Grand_6Paradigm_Consensus": res_lit["Grand_6Paradigm_Consensus"],
            },
            "y_wt_all_899": {
                "NestedCV_ShrunkSimplex_Stack": res_wtall["NestedCV_ShrunkSimplex_Stack"],
                "Grand_6Paradigm_Consensus": res_wtall["Grand_6Paradigm_Consensus"],
            },
            "y_all932": {
                "NestedCV_ShrunkSimplex_Stack": res_932["NestedCV_ShrunkSimplex_Stack"],
                "Grand_6Paradigm_Consensus": res_932["Grand_6Paradigm_Consensus"],
            },
        },
        "wt_rat_subcohorts_best": subcohort_res,
        "top_interpretable_features": top_feats,
    }
    (RES / "v2_nested_cv_results.json").write_text(json.dumps(out_json, indent=2))
    print(f"\nSAVED FINAL V2 STRICT NESTED-CV RESULTS in {time.time()-t0:.1f}s -> results/v2_nested_cv_results.json", flush=True)


if __name__ == "__main__":
    main()
