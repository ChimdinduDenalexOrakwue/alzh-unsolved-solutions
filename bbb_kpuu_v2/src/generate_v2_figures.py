#!/usr/bin/env python3
"""Generate publication-grade summary figures for bbb_kpuu_v2 (saved to results/figures/)."""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FIG = RES / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def make_main_summary_figure():
    res = json.loads((RES / "v2_nested_cv_results.json").read_text())
    audit = json.loads((RES / "v2_multispecies_conformal_ad.json").read_text())
    oof = pd.read_csv(RES / "v2_nested_cv_oof.csv")
    v = oof["y_wt_rat"].notna().values
    y = oof.loc[v, "y_wt_rat"].values
    p = oof.loc[v, "pred_v2_best"].values
    s = oof.loc[v, "pred_v2_best_std"].values

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.9,
    })

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 9.6), dpi=220)
    fig.patch.set_facecolor("white")

    # Panel A: Strict Out-of-Scaffold Progression (Wave-2 Baselines -> V2 Upgrades)
    ax = axes[0, 0]
    rat_m = res["rat_only_nested_cv"]
    ms_m = res["multispecies_rat_mouse_nested_cv"]
    abl = res["modality_ablation_wt_rat"]
    best_sc = res["wt_rat_subcohorts_best"]["Primary WT Rat All (N=663)"]

    bars = [
        ("2D D-MPNN\n(Wave-2 CUDA)", 0.2507, "#9AA5B1"),
        ("2D RDKit\n(LightGBM)", 0.3106, "#9AA5B1"),
        ("2D+ECFP4\n(LightGBM)", 0.3567, "#7B8794"),
        ("Pure First-Princ.\n(V2 Phys+QM+Dock)", abl["Pure_FirstPrinciples_3D_Quantum8Solv_ESP_CryoEMDock_ONLY"]["r2"], "#475569"),
        ("Wave-2 Best\n(5-Fam Cons.)", 0.4429, "#D97706"),
        ("18-Param LeiCNS\nBiophysical Eq.", rat_m["Exact_LeiCNS_Biophysical_Eq"]["r2"], "#2563EB"),
        ("V2 Nested-CV\n(Rat-Only Stack)", rat_m["NestedCV_ShrunkSimplex_Stack"]["r2"], "#0F766E"),
        ("V2 Multi-Species\n(Rat+Mouse 6-Fam)", ms_m["Grand_6Paradigm_Consensus_MultiSpecies"]["r2"], "#0D9488"),
        ("V2 Grand 6-Fam.\n(Rat-Only Best)", best_sc["r2"], "#047857"),
    ]
    labels = [b[0] for b in bars]
    vals = [b[1] for b in bars]
    cols = [b[2] for b in bars]
    y_pos = np.arange(len(bars))
    ax.barh(y_pos, vals, color=cols, height=0.65, edgecolor="none")
    ax.axvline(0.52, color="#DC2626", linestyle="--", linewidth=1.2, label="alzh.ai Target R² = 0.52")
    ax.axvline(0.4429, color="#D97706", linestyle=":", linewidth=1.1, label="Wave-2 Best (0.4429)")
    for i, val in enumerate(vals):
        ax.text(val + 0.008, i, f"{val:.4f}", va="center", fontsize=8.2, fontweight="bold" if i >= 5 else "normal")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(0.0, 0.64)
    ax.set_xlabel("Strict Out-of-Scaffold R² (WT Rat N=663, max Tanimoto = 0.3973)")
    ax.set_title("A. Ablation & Upgrade Progression (Tanimoto ≤ 0.40)", fontweight="bold", loc="left")
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.8)

    # Panel B: Predicted vs Observed WT Rat (N=663) with ±2x and ±3x bands
    ax = axes[0, 1]
    sc = ax.scatter(y, p, c=s, cmap="viridis", s=16, alpha=0.72, edgecolors="none", vmin=np.percentile(s, 5), vmax=np.percentile(s, 95))
    lo, hi = -2.85, 1.65
    xs = np.linspace(lo, hi, 100)
    ax.plot(xs, xs, color="#111827", linewidth=1.1, label="Identity")
    ax.fill_between(xs, xs - math.log10(3.0), xs + math.log10(3.0), color="#CBD5E1", alpha=0.28, label="±3-fold (±0.477 log₁₀)")
    ax.plot(xs, xs + math.log10(2.0), "--", color="#64748B", linewidth=0.7, alpha=0.7)
    ax.plot(xs, xs - math.log10(2.0), "--", color="#64748B", linewidth=0.7, alpha=0.7)
    cbar = fig.colorbar(sc, ax=ax, fraction=0.045, pad=0.02)
    cbar.set_label("6-Paradigm SD (log₁₀)", fontsize=8)
    ax.text(
        0.04, 0.95,
        f"R² = {best_sc['r2']:.4f} [{best_sc['r2_ci95'][0]:.3f}, {best_sc['r2_ci95'][1]:.3f}]\n"
        f"RMSE = {best_sc['rmse']:.4f} log₁₀ | ρ = {best_sc['spearman_rho']:.4f}\n"
        f"Within 2×: {best_sc['within_2fold_pct']:.1f}% | 3×: {best_sc['within_3fold_pct']:.1f}%",
        transform=ax.transAxes, va="top", fontsize=8.2,
        bbox=dict(boxstyle="square,pad=0.35", facecolor="white", edgecolor="#CBD5E1", alpha=0.92),
    )
    ax.set_xlim(lo, hi)
    ax.set_ylim(-2.4, 1.2)
    ax.set_xlabel("Observed log₁₀(Kp,uu,brain) — WT Rat")
    ax.set_ylabel("Strict OOF Predicted log₁₀(Kp,uu,brain)")
    ax.set_title("B. Out-of-Scaffold Parity & Ensemble Uncertainty (N=663)", fontweight="bold", loc="left")
    ax.legend(loc="lower right", frameon=False, fontsize=8)

    # Panel C: Top 12 Interpretable Physical / Quantum / Docking / Efflux Features
    ax = axes[1, 0]
    top12 = res["top_interpretable_features"][:12]
    f_names = [t["feature"] for t in top12]
    f_vals = [t["importance_pct"] for t in top12]
    f_cols = []
    for fn in f_names:
        if "xtb" in fn or "qm_" in fn or "esp_" in fn or "ghb" in fn or "dmso" in fn:
            f_cols.append("#0F766E")
        elif "vina" in fn or "seelig" in fn or "abcb1" in fn or "abcg2" in fn:
            f_cols.append("#7C3AED")
        elif any(tok in fn for tok in ("mdr1", "bcrp", "caco", "efflux", "pampa", "papp", "fub", "fu_", "gpu2_", "loc2_", "krr2_", "cons3_")):
            f_cols.append("#2563EB")
        else:
            f_cols.append("#475569")
    yp = np.arange(len(f_names))
    ax.barh(yp, f_vals, color=f_cols, height=0.65)
    for i, val in enumerate(f_vals):
        ax.text(val + 0.06, i, f"{val:.2f}%", va="center", fontsize=8)
    ax.set_yticks(yp)
    ax.set_yticklabels(f_names, fontsize=7.9)
    ax.invert_yaxis()
    ax.set_xlim(0, max(f_vals) * 1.20)
    ax.set_xlabel("5-Fold Mean CatBoost Feature Importance (%)")
    ax.set_title("C. Top Interpretable Quantum, Docking & Efflux Drivers", fontweight="bold", loc="left")

    # Panel D: Multi-Species Translational Performance (Rat -> Mouse / Monkey / Human Brain & CSF)
    ax = axes[1, 1]
    ms_val = audit["multispecies_translational_validation"]
    cohorts_plot = [
        ("WT Rat OOF\n(All N=663)", best_sc["spearman_rho"], best_sc["within_3fold_pct"]),
        ("Lawrenz Rat\n(N=82)", res["wt_rat_subcohorts_best"]["Lawrenz/Schrodinger Rat Subset"]["spearman_rho"], res["wt_rat_subcohorts_best"]["Lawrenz/Schrodinger Rat Subset"]["within_3fold_pct"]),
        ("Rat→Mouse\nDisj. (N=230)", ms_val["rat_to_mouse_disjoint_230"]["spearman_rho"], ms_val["rat_to_mouse_disjoint_230"]["within_3fold_pct"]),
        ("Rat→Monkey\nBrain (N=21)", ms_val["sato2021_monkey_brain"]["spearman_rho"], ms_val["sato2021_monkey_brain"]["within_3fold_pct"]),
        ("Rat→Human\nBrain (N=16)", ms_val["sato2021_human_brain"]["spearman_rho"], ms_val["sato2021_human_brain"]["within_3fold_pct"]),
        ("Rat→Human\nCSF (N=35)", ms_val["sato2021_human_csf"]["spearman_rho"], ms_val["sato2021_human_csf"]["within_3fold_pct"]),
    ]
    x_pos = np.arange(len(cohorts_plot))
    rhos = [c[1] for c in cohorts_plot]
    w3s = [c[2] / 100.0 for c in cohorts_plot]
    w_bar = 0.36
    ax.bar(x_pos - w_bar / 2, rhos, width=w_bar, color="#1D4ED8", label="Spearman ρ")
    ax.bar(x_pos + w_bar / 2, w3s, width=w_bar, color="#0D9488", alpha=0.85, label="Within 3-fold (frac)")
    for i, (r_v, w_v) in enumerate(zip(rhos, w3s)):
        ax.text(i - w_bar / 2, r_v + 0.018, f"{r_v:.2f}", ha="center", fontsize=7.5, fontweight="bold")
        ax.text(i + w_bar / 2, w_v + 0.018, f"{100 * w_v:.0f}%", ha="center", fontsize=7.5)
    ax.set_xticks(x_pos)
    ax.set_xticklabels([c[0] for c in cohorts_plot], fontsize=7.6)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Spearman ρ / Within-3× Fraction")
    ax.set_title("D. Multi-Species Rat→Mouse/NHP/Human Translation (≤0.40)", fontweight="bold", loc="left")
    ax.legend(loc="upper right", frameon=False, fontsize=8)

    fig.suptitle("bbb-kpuu-efflux-scaffold (v2): Quantum Solvation, Cryo-EM Docking, LeiCNS-PK3.0 & Foundation Transfer", fontsize=11.3, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(FIG / "bbb_kpuu_v2_summary.png", dpi=220)
    plt.close(fig)

    # Second figure: Conformal Uncertainty Calibration + Applicability Domain Stratification
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.7), dpi=220)
    fig.patch.set_facecolor("white")

    ax = axes[0]
    conf = audit["conformal_uncertainty_calibration"]["levels"]
    nom = [0.80, 0.90, 0.95]
    cov_std = [conf["80pct"]["standard_conformal_coverage"], conf["90pct"]["standard_conformal_coverage"], conf["95pct"]["standard_conformal_coverage"]]
    cov_adp = [conf["80pct"]["adaptive_conformal_coverage"], conf["90pct"]["adaptive_conformal_coverage"], conf["95pct"]["adaptive_conformal_coverage"]]
    ax.plot([0.75, 1.0], [0.75, 1.0], "--", color="#64748B", linewidth=1.0, label="Ideal calibration")
    ax.plot(nom, cov_std, "o-", color="#2563EB", linewidth=1.8, markersize=7, label="Standard Cross-Conformal")
    ax.plot(nom, cov_adp, "s-", color="#059669", linewidth=1.8, markersize=7, label="Adaptive (Heteroscedastic) Conformal")
    for xn, ya_ in zip(nom, cov_adp):
        ax.annotate(f"{ya_:.3f}", (xn, ya_), textcoords="offset points", xytext=(8, -14), ha="center", fontsize=8, color="#059669", fontweight="bold")
    ax.set_xlim(0.76, 0.98)
    ax.set_ylim(0.76, 0.99)
    ax.set_xlabel("Nominal Coverage (1 − α)")
    ax.set_ylabel("Strict OOF Empirical Coverage (WT Rat N=663)")
    ax.set_title("A. 5-Fold Cross-Conformal Coverage Calibration", fontweight="bold", loc="left")
    ax.legend(loc="lower right", frameon=False, fontsize=8.2)

    ax = axes[1]
    ad_sim = audit["applicability_domain_analysis"]["by_nn_tanimoto"]
    ad_ion = audit["applicability_domain_analysis"]["by_ionization_class"]
    keys = list(ad_sim.keys()) + ["---"] + list(ad_ion.keys())
    rmses = [ad_sim[k]["rmse"] for k in ad_sim] + [0.0] + [ad_ion[k]["rmse"] for k in ad_ion]
    ns = [ad_sim[k]["n"] for k in ad_sim] + [0] + [ad_ion[k]["n"] for k in ad_ion]
    colors = ["#2563EB"] * len(ad_sim) + ["white"] + ["#0F766E"] * len(ad_ion)
    yp = np.arange(len(keys))
    ax.barh(yp, rmses, color=colors, height=0.65)
    for i, (rv, nv) in enumerate(zip(rmses, ns)):
        if nv > 0:
            ax.text(rv + 0.012, i, f"{rv:.4f} (n={nv})", va="center", fontsize=7.9)
    ax.set_yticks(yp)
    ax.set_yticklabels([k if k != "---" else "" for k in keys], fontsize=8.2)
    ax.invert_yaxis()
    ax.set_xlim(0, max(rmses) * 1.34)
    ax.set_xlabel("Strict OOF RMSE (log₁₀ Kp,uu,brain)")
    ax.set_title("B. Applicability Domain (NN Tanimoto & Ionization)", fontweight="bold", loc="left")

    plt.tight_layout(w_pad=2.5)
    fig.savefig(FIG / "bbb_kpuu_v2_conformal_ad.png", dpi=220)
    plt.close(fig)
    print("Generated figures -> results/figures/bbb_kpuu_v2_summary.png & bbb_kpuu_v2_conformal_ad.png", flush=True)


if __name__ == "__main__":
    make_main_summary_figure()
