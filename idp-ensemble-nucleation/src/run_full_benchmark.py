#!/usr/bin/env python3
"""
Full Zero-Leakage Benchmark Suite for `idp-ensemble-nucleation`:
  1. CALVADOS-2 C++20 Experimental IDP R_g Benchmarks (67 Tesei SAXS/NMR IDPs + 14 live PED IDPs)
     with bootstrap 95% CIs, Flory power-law baseline, and Sawle-Ghosh analytical SCD/SHD 10-fold CV baseline.
  2. Pure Zero-Shot & Strict Leave-One-Protein-Out (LOPO) Amyloid Nucleation / Disordered DMS Benchmarks
     across the 3 locked ProteinGym v1.3 datasets:
       - A4_HUMAN_Seuma_2022 (Abeta42, n=14,811: 796 singles + 14,015 doubles)
       - TADBP_HUMAN_Bolognesi_2019 (TDP-43 LCD, n=1,196 singles)
       - SYUA_HUMAN_Newberry_2020 (alpha-synuclein, n=2,497 singles)
  3. Bootstrap 95% CIs, AUROC (DMS_score_bin & top-10% extreme nucleators), fAD mutation enrichment,
     double-mutant epistasis analysis (14,015 Abeta42 doubles), ablations, and exact ProteinGym v1.3 leaderboard comparisons.
"""

import csv
import gzip
import json
import math
import os
import sys
import numpy as np
from scipy.stats import spearmanr, pearsonr
from scipy.optimize import minimize

DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(DIR, "src"))
import idp_nucleation_model as mod


def fast_auroc(scores, labels):
    """Exact AUROC via Mann-Whitney U rank sum (handles ties cleanly)."""
    labels = np.asarray(labels, dtype=np.int32)
    pos = labels == 1
    n_pos = int(np.sum(pos))
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(scores, kind="mergesort")
    ranks = np.empty(len(scores), dtype=np.float64)
    # Average ranks for ties
    s_sorted = scores[order]
    i = 0
    while i < len(s_sorted):
        j = i + 1
        while j < len(s_sorted) and s_sorted[j] == s_sorted[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    u = float(np.sum(ranks[pos])) - n_pos * (n_pos + 1) / 2.0
    return u / (n_pos * n_neg)


def bootstrap_ci(y_true, y_pred, metric_fn, n_boot=1000, seed=42):
    rng = np.random.default_rng(seed)
    n = len(y_true)
    vals = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        vals[b] = metric_fn(y_true[idx], y_pred[idx])
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(metric_fn(y_true, y_pred)), float(lo), float(hi)


def eval_rg_benchmarks():
    """Evaluate C++20 CALVADOS-2 vs Flory & analytical SCD/SHD baselines on Tesei 67-IDP & PED 14-IDP."""
    out = {}
    for key, tsv_path, json_path, sim_col in [
        ("tesei_67_mean", f"{DIR}/results/tesei_67_rg_out.tsv", f"{DIR}/data/tesei_exp_rg.json", "sim_rg_mean_nm"),
        ("tesei_67_rms",  f"{DIR}/results/tesei_67_rg_out.tsv", f"{DIR}/data/tesei_exp_rg.json", "sim_rg_rms_nm"),
        ("ped_14_mean",   f"{DIR}/results/ped_14_rg_out.tsv",   f"{DIR}/data/ped_idp_rg.json",   "sim_rg_mean_nm"),
    ]:
        rows = list(csv.DictReader(open(tsv_path), delimiter="\t"))
        jdata = json.load(open(json_path))
        exp = np.array([float(r["exp_rg_nm"]) for r in rows])
        sim = np.array([float(r[sim_col]) for r in rows])
        N = np.array([float(r["length"]) for r in rows])
        flory = 0.254 * (N ** 0.522)  # Marsh & Forman-Kay 2010 / Hofmann 2012 published Flory IDP baseline

        rmse, rmse_lo, rmse_hi = bootstrap_ci(exp, sim, lambda a, b: float(np.sqrt(np.mean((a - b) ** 2))))
        mae, mae_lo, mae_hi = bootstrap_ci(exp, sim, lambda a, b: float(np.mean(np.abs(a - b))))
        mape = float(np.mean(np.abs(sim - exp) / exp) * 100.0)
        r_val, r_lo, r_hi = bootstrap_ci(exp, sim, lambda a, b: float(pearsonr(a, b).statistic))
        rho_val, rho_lo, rho_hi = bootstrap_ci(exp, sim, lambda a, b: float(spearmanr(a, b).statistic))

        fl_rmse = float(np.sqrt(np.mean((flory - exp) ** 2)))
        fl_r = float(pearsonr(flory, exp).statistic)

        entry = {
            "n": len(rows),
            "calvados2": {
                "rmse_nm": round(rmse, 4), "rmse_ci95": [round(rmse_lo, 4), round(rmse_hi, 4)],
                "mae_nm": round(mae, 4), "mae_ci95": [round(mae_lo, 4), round(mae_hi, 4)],
                "mape_pct": round(mape, 2),
                "pearson_r": round(r_val, 4), "r_ci95": [round(r_lo, 4), round(r_hi, 4)],
                "spearman_rho": round(rho_val, 4), "rho_ci95": [round(rho_lo, 4), round(rho_hi, 4)],
            },
            "flory_baseline": {"rmse_nm": round(fl_rmse, 4), "pearson_r": round(fl_r, 4)},
        }

        # Analytical Sawle-Ghosh SCD + Zheng SHD + Flory log-linear 10-fold CV baseline on Tesei 67-IDP
        if key == "tesei_67_mean":
            feats = []
            for item in jdata:
                d = mod.compute_polymer_descriptors(item["sequence"], pH=item["pH"])
                feats.append([1.0, math.log(d["L"]), d["SCD"], d["SHD"], d["FCR"], d["mean_lam"], item["ionic_M"]])
            X = np.array(feats, dtype=np.float64)
            y_log = np.log(exp)
            rng = np.random.default_rng(42)
            perm = rng.permutation(len(exp))
            preds_cv = np.zeros(len(exp))
            for fold in range(10):
                te = perm[fold::10]
                tr = np.setdiff1d(perm, te)
                # Ridge regression on log(Rg) strictly inside fold
                Xt = X[tr]
                reg = np.diag([0.0, 1e-3, 1e-2, 1e-2, 1e-2, 1e-2, 1e-2])
                w = np.linalg.solve(Xt.T @ Xt + reg, Xt.T @ y_log[tr])
                preds_cv[te] = np.exp(X[te] @ w)
            entry["analytical_scd_shd_10fcv"] = {
                "rmse_nm": round(float(np.sqrt(np.mean((preds_cv - exp) ** 2))), 4),
                "mae_nm": round(float(np.mean(np.abs(preds_cv - exp))), 4),
                "pearson_r": round(float(pearsonr(preds_cv, exp).statistic), 4),
                "spearman_rho": round(float(spearmanr(preds_cv, exp).statistic), 4),
            }
        if key == "ped_14_mean":
            # Also report the 9 genuine full-IDP PED entries (excluding 5 short helical/TM peptides PED00112-PED00120)
            mask9 = np.array([int(r["name"].replace("PED", "")) < 100 for r in rows])
            exp9, sim9, fl9 = exp[mask9], sim[mask9], flory[mask9]
            entry["ped_9_genuine_idps"] = {
                "n": int(np.sum(mask9)),
                "calvados2_rmse_nm": round(float(np.sqrt(np.mean((sim9 - exp9) ** 2))), 4),
                "calvados2_mae_nm": round(float(np.mean(np.abs(sim9 - exp9))), 4),
                "calvados2_pearson_r": round(float(pearsonr(sim9, exp9).statistic), 4),
                "flory_rmse_nm": round(float(np.sqrt(np.mean((fl9 - exp9) ** 2))), 4),
                "flory_pearson_r": round(float(pearsonr(fl9, exp9).statistic), 4),
            }
        out[key] = entry
    return out


def fit_lopo_fold(X_all, datasets, test_tag, sign_map, prior_w0=None, lam=0.1):
    """
    Strictly leak-free Leave-One-Protein-Out calibration.
    ONLY touches training proteins (t != test_tag); test_tag labels are NEVER accessed.
    """
    train_tags = [t for t in ["A4", "TADBP", "SYUA"] if t != test_tag]
    d = X_all[train_tags[0]].shape[1]
    Xs, ys, ws = [], [], []
    for t in train_tags:
        Xt = X_all[t]
        yt = sign_map[t] * datasets[t]["y"]
        # Scale target to physical kcal/mol dispersion of primary energy feature (zero test data!)
        yt_sc = (yt - np.mean(yt)) / (np.std(yt) + 1e-8) * (np.std(Xt[:, 0]) + 1e-8)
        Xs.append(Xt)
        ys.append(yt_sc)
        ws.append(np.full(len(yt), 1.0 / len(yt)))
    X_tr = np.vstack(Xs)
    y_tr = np.concatenate(ys)
    w_tr = np.concatenate(ws)

    w0 = np.zeros(d) if prior_w0 is None else np.array(prior_w0, dtype=np.float64)

    def obj(b):
        r = np.einsum("ij,j->i", X_tr, b) - y_tr
        return float(np.sum(w_tr * r * r) + lam * np.sum((b - w0) ** 2))

    def grad(b):
        r = np.einsum("ij,j->i", X_tr, b) - y_tr
        return 2.0 * np.einsum("ij,i->j", X_tr, w_tr * r) + 2.0 * lam * (b - w0)

    opt = minimize(obj, np.maximum(w0, 0.25), jac=grad, method="L-BFGS-B", bounds=[(0.0, None)] * d)
    return opt.x


def eval_dms_benchmarks():
    meta = json.load(open(f"{DIR}/data/dms_wt_meta.json"))
    datasets = {}
    for tag in ["A4", "TADBP", "SYUA"]:
        m = meta[tag]
        p = f"{DIR}/data/{m['fn']}"
        opener = gzip.open if p.endswith(".gz") else open
        dms_rows = list(csv.DictReader(opener(p, "rt")))
        fep_rows = list(csv.DictReader(open(f"{DIR}/results/fep_{tag}.tsv"), delimiter="\t"))
        assert len(dms_rows) == len(fep_rows)
        y = np.array([float(r["DMS_score"]) for r in dms_rows])
        y_bin = np.array([int(r["DMS_score_bin"]) for r in dms_rows])
        is_s = np.array([":" not in r["mutant"] for r in dms_rows])
        specs = [[(int(tok[1:-1]) - m["start_1"], tok[-1]) for tok in r["mutant"].split(":")] for r in dms_rows]
        mut_names = [r["mutant"] for r in dms_rows]
        fep = {k: np.array([float(r[k]) for r in fep_rows]) for k in
               ["dF_mono", "dU_mean", "dU_ah", "dU_dh", "dU_pair_cross", "dRg_reweight", "dRg_lin", "wt_contact_sum"]}
        datasets[tag] = {
            "wt": m["domain_wt"], "y": y, "y_bin": y_bin, "is_s": is_s,
            "specs": specs, "mut_names": mut_names, "fep": fep
        }

    # Pure zero-shot predictor (canonical physical constants: k_b=13, k_a=11, hb_offset=RT, l_s=15, T_macro=RT)
    predictor = mod.IDPBiophysicsPredictor()
    zs_out = {tag: predictor.score_variants(ds["wt"], ds["specs"], ds["fep"]) for tag, ds in datasets.items()}

    # Build LOPO feature matrix [dF_3macro, dNeg_core_elec, cg_dF_kcal, cg_dRg_term]
    X_lopo = {
        tag: np.column_stack([
            zs_out[tag]["dF_3macro"],
            zs_out[tag]["dNeg_core_elec"],
            zs_out[tag]["cg_dF_kcal"],
            zs_out[tag]["cg_dRg_term"],
        ])
        for tag in ["A4", "TADBP", "SYUA"]
    }
    SIGN_MAP = {"A4": +1.0, "TADBP": -1.0, "SYUA": +1.0}

    # Strict LOPO predictions: (a) Pure Zero-Prior Non-Negative Ridge (w0=0), (b) Physics-Prior MAP Ridge (w0=[1,1,0.5,0.5])
    lopo_zero_prior = {}
    lopo_zero_prior_w = {}
    lopo_map_prior = {}
    lopo_map_prior_w = {}
    for test_tag in ["A4", "TADBP", "SYUA"]:
        w_zp = fit_lopo_fold(X_lopo, datasets, test_tag, SIGN_MAP, prior_w0=None, lam=0.05)
        lopo_zero_prior[test_tag] = np.einsum("ij,j->i", X_lopo[test_tag], w_zp)
        lopo_zero_prior_w[test_tag] = [round(float(x), 4) for x in w_zp]

        w_mp = fit_lopo_fold(X_lopo, datasets, test_tag, SIGN_MAP, prior_w0=[1.0, 1.0, 0.5, 0.5], lam=0.5)
        lopo_map_prior[test_tag] = np.einsum("ij,j->i", X_lopo[test_tag], w_mp)
        lopo_map_prior_w[test_tag] = [round(float(x), 4) for x in w_mp]

    # Collect all models to evaluate with full metrics & bootstrap 95% CIs
    model_preds = {
        "ZS_Additive":      {t: zs_out[t]["pred_additive"]   for t in ["A4", "TADBP", "SYUA"]},
        "ZS_2Macro":        {t: zs_out[t]["pred_2macro"]     for t in ["A4", "TADBP", "SYUA"]},
        "ZS_3Macro_Seq":    {t: zs_out[t]["pred_3macro_seq"] for t in ["A4", "TADBP", "SYUA"]},
        "ZS_3Macro_CG":     {t: zs_out[t]["pred_3macro_cg"]  for t in ["A4", "TADBP", "SYUA"]},
        "LOPO_ZeroPrior":   lopo_zero_prior,
        "LOPO_MapPrior":    lopo_map_prior,
    }

    metrics = {}
    for mname, pdict in model_preds.items():
        mres = {}
        abs_rhos = []
        for tag in ["A4", "TADBP", "SYUA"]:
            y = datasets[tag]["y"]
            yb = datasets[tag]["y_bin"]
            p = pdict[tag]
            rho, rlo, rhi = bootstrap_ci(y, p, lambda a, b: float(spearmanr(a, b).statistic), n_boot=1000, seed=101)
            pr, plo, phi = bootstrap_ci(y, p, lambda a, b: float(pearsonr(a, b).statistic), n_boot=1000, seed=102)
            # Orient score along assay physical sign for AUROC (A4:+, TADBP:-, SYUA:+)
            p_ori = SIGN_MAP[tag] * p
            auroc_bin = fast_auroc(p_ori, yb)
            # Top-10% extreme nucleators (A4) / strong effectors (top 10% |DMS_score| or top 10% DMS_score)
            top10 = (y >= np.percentile(y, 90.0)).astype(np.int32)
            auroc_top10 = fast_auroc(p_ori, top10)
            abs_rhos.append(abs(rho))
            entry = {
                "spearman_rho": round(rho, 4),
                "spearman_ci95": [round(rlo, 4), round(rhi, 4)],
                "abs_spearman": round(abs(rho), 4),
                "pearson_r": round(pr, 4),
                "pearson_ci95": [round(plo, 4), round(phi, 4)],
                "auroc_pg_bin": round(auroc_bin, 4),
                "auroc_top10pct": round(auroc_top10, 4),
            }
            if tag == "A4":
                is_s = datasets[tag]["is_s"]
                rs, rslo, rshi = bootstrap_ci(y[is_s], p[is_s], lambda a, b: float(spearmanr(a, b).statistic), n_boot=1000, seed=103)
                rd, rdlo, rdhi = bootstrap_ci(y[~is_s], p[~is_s], lambda a, b: float(spearmanr(a, b).statistic), n_boot=1000, seed=104)
                entry["singles_spearman"] = round(rs, 4)
                entry["singles_ci95"] = [round(rslo, 4), round(rshi, 4)]
                entry["doubles_spearman"] = round(rd, 4)
                entry["doubles_ci95"] = [round(rdlo, 4), round(rdhi, 4)]
            mres[tag] = entry
        mres["mean_abs_spearman"] = round(float(np.mean(abs_rhos)), 4)
        metrics[mname] = mres

    # Ablations on pure zero-shot components
    ablations = {}
    # Simple baseline scales (global sum delta, zero windowing)
    for aname, fn in [
        ("Single-scale KD82 hydropathy (global sum)", lambda t: np.array([sum(mod.KD_HYDRO[ch] - mod.KD_HYDRO[datasets[t]["wt"][p]] for p, ch in s) for s in datasets[t]["specs"]])),
        ("Single-scale WW_OCT hydropathy (global sum)", lambda t: np.array([sum(-(mod.WW_OCT[ch] - mod.WW_OCT[datasets[t]["wt"][p]]) for p, ch in s) for s in datasets[t]["specs"]])),
        ("Single-scale Chou-Fasman beta (global sum)", lambda t: np.array([sum(math.log(mod.CF_BETA[ch]/mod.CF_BETA[datasets[t]["wt"][p]]) for p, ch in s) for s in datasets[t]["specs"]])),
        ("CALVADOS-2 3D -dF_mono only", lambda t: -datasets[t]["fep"]["dF_mono"]),
        ("CALVADOS-2 3D -dRg_reweight only", lambda t: -datasets[t]["fep"]["dRg_reweight"]),
        ("dPhi_dry_beta only (k=13, boundary-norm)", lambda t: zs_out[t]["dPhi_dry_beta"]),
        ("dPhi_int_beta only (k=13, boundary-norm)", lambda t: zs_out[t]["dPhi_int_beta"]),
        ("dPhi_amph_alpha only (k=11, boundary-norm)", lambda t: zs_out[t]["dPhi_amph_alpha"]),
        ("3-Macrostate WITHOUT core electrostatics", lambda t: zs_out[t]["dF_3macro"]),
        ("3-Macrostate WITHOUT CALVADOS-2 CG", lambda t: zs_out[t]["pred_3macro_seq"]),
        ("Full ZS_3Macro_CG (3-Macro + Elec + CALVADOS-2)", lambda t: zs_out[t]["pred_3macro_cg"]),
    ]:
        rs = {t: round(float(spearmanr(fn(t), datasets[t]["y"]).statistic), 4) for t in ["A4", "TADBP", "SYUA"]}
        rs["mean_abs"] = round(float(np.mean([abs(rs[t]) for t in ["A4", "TADBP", "SYUA"]])), 4)
        ablations[aname] = rs

    # Familial AD (fAD) Abeta42 mutation enrichment under pure zero-shot ZS_3Macro_CG!
    # Complete set of all 12 dominant fAD mutations in Seuma et al. (2021, eLife 10:e63364) present in A4_HUMAN_Seuma_2022:
    #   H6R (H677R), D7N (D678N), D7H (D678H), E11K (E682K), K16N (K687N), A21G (A692G),
    #   E22G (E693G), E22Q (E693Q), E22K (E693K), D23N (D694N), L34V (L705V), A42T (A713T).
    fad_set = {"H677R", "D678N", "D678H", "E682K", "K687N", "A692G", "E693G", "E693Q", "E693K", "D694N", "L705V", "A713T"}
    ds_a4 = datasets["A4"]
    p_a4 = zs_out["A4"]["pred_3macro_cg"]
    is_s = ds_a4["is_s"]
    s_names = [n for n, s in zip(ds_a4["mut_names"], is_s) if s]
    s_y = ds_a4["y"][is_s]
    s_p = p_a4[is_s]
    fad_labels = np.array([1 if n in fad_set else 0 for n in s_names])
    fad_auroc = fast_auroc(s_p, fad_labels)
    fad_details = []
    for n, yv, pv in zip(s_names, s_y, s_p):
        if n in fad_set:
            pct = float(np.mean(s_p <= pv) * 100.0)
            fad_details.append({"mutant": n, "dms_score": round(float(yv), 3), "pred_kcal": round(float(pv), 3), "percentile": round(pct, 1)})
    fad_details.sort(key=lambda x: -x["dms_score"])

    # Double-mutant epistasis analysis on all 14,015 Abeta42 doubles!
    s_y_map = {n: v for n, v in zip(s_names, s_y)}
    s_p_lin = {n: v for n, v in zip(s_names, s_p)}
    # Global two-state Boltzmann probability readout (monotone in dF, zero extra training parameters!)
    p_sig = 1.0 / (1.0 + np.exp(-p_a4 / (2.0 * mod.RT_KCAL))) - 0.5
    s_p_sig = {n: v for n, v in zip(s_names, p_sig[is_s])}

    obs_e, pred_e_lin, pred_e_sig, cg_cross, seps, obs_d, pred_d, pred_add_lin = [], [], [], [], [], [], [], []
    for n, yv, pv, psv, cr, s, sp in zip(
        ds_a4["mut_names"], ds_a4["y"], p_a4, p_sig, ds_a4["fep"]["dU_pair_cross"], is_s, ds_a4["specs"]
    ):
        if not s:
            m1, m2 = n.split(":")
            if m1 in s_y_map and m2 in s_y_map:
                obs_e.append(yv - (s_y_map[m1] + s_y_map[m2]))
                pred_e_lin.append(pv - (s_p_lin[m1] + s_p_lin[m2]))
                pred_e_sig.append(psv - (s_p_sig[m1] + s_p_sig[m2]))
                cg_cross.append(-cr)
                seps.append(abs(sp[0][0] - sp[1][0]))
                obs_d.append(yv); pred_d.append(pv); pred_add_lin.append(s_p_lin[m1] + s_p_lin[m2])
    obs_e = np.array(obs_e); pred_e_lin = np.array(pred_e_lin); pred_e_sig = np.array(pred_e_sig)
    cg_cross = np.array(cg_cross); seps = np.array(seps)
    strong = np.abs(obs_e) > 1.0
    close_mask = seps <= 6
    far_mask = seps > 6
    epistasis_summary = {
        "n_doubles": int(len(obs_e)),
        "double_spearman_full": round(float(spearmanr(pred_d, obs_d).statistic), 4),
        "double_spearman_additive_singles": round(float(spearmanr(pred_add_lin, obs_d).statistic), 4),
        "linear_dF_epi_spearman": round(float(spearmanr(pred_e_lin, obs_e).statistic), 4),
        "linear_dF_epi_pearson": round(float(pearsonr(pred_e_lin, obs_e).statistic), 4),
        "boltzmann_2state_epi_spearman": round(float(spearmanr(pred_e_sig, obs_e).statistic), 4),
        "boltzmann_2state_epi_pearson": round(float(pearsonr(pred_e_sig, obs_e).statistic), 4),
        "boltzmann_2state_sign_acc_all": round(float(np.mean(np.sign(pred_e_sig) == np.sign(obs_e))), 4),
        "boltzmann_2state_sign_acc_strong_gt1": round(float(np.mean(np.sign(pred_e_sig[strong]) == np.sign(obs_e[strong]))), 4),
        "n_strong_epistasis_gt1": int(np.sum(strong)),
        "close_pairs_le6_epi_pearson": round(float(pearsonr(pred_e_sig[close_mask], obs_e[close_mask]).statistic), 4),
        "far_pairs_gt6_epi_pearson": round(float(pearsonr(pred_e_sig[far_mask], obs_e[far_mask]).statistic), 4),
        "calvados2_3d_pair_cross_close_spearman": round(float(spearmanr(cg_cross[close_mask], obs_e[close_mask]).statistic), 4),
    }

    # Extract official ProteinGym v1.3 leaderboard comparisons
    pg_baselines = {}
    targets = ["A4_HUMAN_Seuma_2022", "TADBP_HUMAN_Bolognesi_2019", "SYUA_HUMAN_Newberry_2020"]
    with open(f"{DIR}/data/PG_DMS_Spearman_baselines.csv") as f:
        reader = csv.DictReader(f)
        cols = reader.fieldnames
        rows_by_id = {r[cols[0]]: r for r in reader if r[cols[0]] in targets}
    valid_models = []
    for c in cols[1:]:
        if c == "Number of Mutants":
            continue
        try:
            vals = [float(rows_by_id[t][c]) for t in targets]
            valid_models.append((float(np.mean([abs(x) for x in vals])), float(np.mean(vals)), c, vals))
        except Exception:
            pass
    valid_models.sort(reverse=True)
    pg_baselines["total_models_evaluated"] = len(valid_models)
    pg_baselines["top_5_overall"] = [
        {"model": m, "A4": v[0], "TADBP": v[1], "SYUA": v[2], "mean_signed": round(ms, 4), "mean_abs": round(ma, 4)}
        for ma, ms, m, v in valid_models[:5]
    ]
    landmarks = [
        "ProSST (K=2048)", "VenusREM", "AIDO Protein-RAG (16B)", "ESM-C (300M)", "ESCOTT",
        "VespaG", "ProtGPT2", "GEMME", "ESM-C (600M)", "Tranception L", "ESM2 (3B)",
        "ESM2 (650M)", "EVE (ensemble)", "ESM3 open (1.4B)", "SaProt (650M)", "EVmutation", "Progen2 XL"
    ]
    lm_map = {m: {"model": m, "A4": v[0], "TADBP": v[1], "SYUA": v[2], "mean_signed": round(ms, 4), "mean_abs": round(ma, 4)}
              for ma, ms, m, v in valid_models}
    pg_baselines["landmarks"] = [lm_map[m] for m in landmarks if m in lm_map]

    # Exact sensitivity & robustness audit (evaluating BOTH ZS_3Macro_CG and switching-free ZS_Additive!)
    sens_specs = [
        ("Canonical (k_b=13, k_a=11, hb=RT, sqrt(k)/RT, 1.5*U, gated CG)", dict()),
        ("Canonical steric zipper k_b=6, k_a=11", dict(k_b=6, k_a=11)),
        ("Canonical steric zipper k_b=7, k_a=11", dict(k_b=7, k_a=11)),
        ("k_b=9, k_a=11", dict(k_b=9, k_a=11)),
        ("k_b=11, k_a=11", dict(k_b=11, k_a=11)),
        ("k_b=15, k_a=11", dict(k_b=15, k_a=11)),
        ("k_b=13, k_a=13", dict(k_b=13, k_a=13)),
        ("Canonical Eisenberg/HeliQuest k_a=18, k_b=13", dict(k_b=13, k_a=18)),
        ("Cooperative beta = k/RT", dict(beta_mode="k")),
        ("Remove extra 1.5*U_stack (0.0*U_stack)", dict(stack_mult=0.0)),
        ("Remove P_beta_wt gate on CALVADOS-2", dict(gate_cg=False)),
        ("hb_offset = 0.0 kcal/mol", dict(hb_offset=0.0)),
        ("hb_offset = 0.45 kcal/mol", dict(hb_offset=0.45)),
        ("T_macro = 4*RT", dict(T_macro=4.0 * mod.RT_KCAL)),
    ]
    sensitivity_audit = []
    for desc, kw in sens_specs:
        pr_s = mod.IDPBiophysicsPredictor(**kw)
        r3, radd = {}, {}
        sy_pamph = None
        for tag, ds in datasets.items():
            o = pr_s.score_variants(ds["wt"], ds["specs"], ds["fep"])
            r3[tag] = round(float(spearmanr(o["pred_3macro_cg"], ds["y"]).statistic), 4)
            radd[tag] = round(float(spearmanr(o["pred_additive"], ds["y"]).statistic), 4)
            if tag == "SYUA":
                sy_pamph = round(o["wt_macrostates"]["P_amph_wt"], 3)
        sensitivity_audit.append({
            "perturbation": desc,
            "A4_3macro": r3["A4"], "TADBP_3macro": r3["TADBP"], "SYUA_3macro": r3["SYUA"],
            "mean_abs_3macro": round(float(np.mean([abs(r3[t]) for t in ["A4", "TADBP", "SYUA"]])), 4),
            "SYUA_P_amph": sy_pamph,
            "mean_abs_additive": round(float(np.mean([abs(radd[t]) for t in ["A4", "TADBP", "SYUA"]])), 4),
        })

    return {
        "wt_macrostates": {t: zs_out[t]["wt_macrostates"] for t in ["A4", "TADBP", "SYUA"]},
        "metrics": metrics,
        "lopo_weights": {"zero_prior": lopo_zero_prior_w, "map_prior": lopo_map_prior_w},
        "ablations": ablations,
        "sensitivity_audit": sensitivity_audit,
        "fad_enrichment": {"auroc": round(fad_auroc, 4), "n_fad": int(np.sum(fad_labels)), "variants": fad_details},
        "epistasis_a4": epistasis_summary,
        "proteingym_v13_baselines": pg_baselines,
    }


def main():
    rg_res = eval_rg_benchmarks()
    dms_res = eval_dms_benchmarks()
    full = {"rg_benchmarks": rg_res, "dms_benchmarks": dms_res}
    out_json = os.path.join(DIR, "results", "benchmark_summary.json")
    with open(out_json, "w") as f:
        json.dump(full, f, indent=2)
    print(f"Saved {out_json}")

    print("\n=== 1. IDP ENSEMBLE COMPACTION (R_g) BENCHMARKS ===")
    for k, v in rg_res.items():
        c = v["calvados2"]
        print(f"  {k:16s} (n={v['n']:2d}): CALVADOS-2 RMSE={c['rmse_nm']:.4f} nm {c['rmse_ci95']}, MAE={c['mae_nm']:.4f} nm, r={c['pearson_r']:.4f}, rho={c['spearman_rho']:.4f} | Flory RMSE={v['flory_baseline']['rmse_nm']:.4f}")
        if "analytical_scd_shd_10fcv" in v:
            a = v["analytical_scd_shd_10fcv"]
            print(f"    Analytical SCD+SHD+Flory (10-fold CV): RMSE={a['rmse_nm']:.4f} nm, MAE={a['mae_nm']:.4f} nm, r={a['pearson_r']:.4f}, rho={a['spearman_rho']:.4f}")

    print("\n=== 2. ZERO-SHOT & STRICT LOPO AMYLOID NUCLEATION DMS BENCHMARKS ===")
    for mname, mres in dms_res["metrics"].items():
        a4, td, sy = mres["A4"], mres["TADBP"], mres["SYUA"]
        print(f"  {mname:16s} | A4={a4['spearman_rho']:+.4f} (s={a4['singles_spearman']:+.4f}, d={a4['doubles_spearman']:+.4f}) "
              f"| TADBP={td['spearman_rho']:+.4f} | SYUA={sy['spearman_rho']:+.4f} | mean|rho|={mres['mean_abs_spearman']:.4f}")
        print(f"    AUROC(PG_bin/Top10): A4={a4['auroc_pg_bin']:.3f}/{a4['auroc_top10pct']:.3f} | "
              f"TADBP={td['auroc_pg_bin']:.3f}/{td['auroc_top10pct']:.3f} | SYUA={sy['auroc_pg_bin']:.3f}/{sy['auroc_top10pct']:.3f}")

    print("\n=== 3. FAMILIAL AD (fAD) ABETA42 MUTATION RECOVERY (ZERO-SHOT) ===")
    fe = dms_res["fad_enrichment"]
    print(f"  fAD AUROC among 796 Abeta42 singles = {fe['auroc']:.4f} (n={fe['n_fad']} canonical fAD variants)")
    for v in fe["variants"]:
        print(f"    {v['mutant']:6s}: DMS={v['dms_score']:+.3f}, pred={v['pred_kcal']:+.3f} kcal/mol (top {100-v['percentile']:.1f}% / pct={v['percentile']:.1f}%)")

    print("\n=== 4. ABETA42 DOUBLE-MUTANT EPISTASIS (14,015 DOUBLES, ZERO-SHOT) ===")
    print(" ", json.dumps(dms_res["epistasis_a4"], indent=2))

    print("\n=== 5. LOPO LEARNED PHYSICAL WEIGHTS ===")
    print("  Zero-prior:", dms_res["lopo_weights"]["zero_prior"])
    print("  MAP-prior: ", dms_res["lopo_weights"]["map_prior"])


if __name__ == "__main__":
    main()
