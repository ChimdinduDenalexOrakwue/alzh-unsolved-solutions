#!/usr/bin/env python3
"""Generate clean publication-styled figures (ablation ladder, parity plot, interpretable feature importance, AD drug audit) using cheminformatics-ml palette."""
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
FIG_DIR = RES / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Clean publication styling (colorblind-safe Okabe-Ito inspired palette, clean spines)
PALETTE = {
    "navy": "#1B365D",
    "teal": "#008080",
    "orange": "#D95F02",
    "purple": "#7570B3",
    "slate": "#5A6772",
    "red": "#C0392B",
    "green": "#2E7D32",
    "light_gray": "#E5E7EB",
}
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 180,
})


def main():
    final = json.loads((RES / "final_unified_results.json").read_text())
    gpu = json.loads((RES / "colab_gpu" / "colab_gpu_metrics.json").read_text())
    q_loc = json.loads((RES / "quantum_local_tiers_results.json").read_text())
    oof = pd.read_csv(RES / "final_unified_oof.csv")

    # =========================================================================
    # FIGURE 1: 4-Panel Summary (Ablation Ladder, Parity Plot, Top Features, Sub-Cohorts)
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.5))

    # Panel A: Strict Tanimoto <= 0.40 Ablation Ladder on Primary WT Rat (N=663)
    ax = axes[0, 0]
    rat_q = q_loc["y_wt_rat"]
    rat_f = final["tiers"]["y_wt_rat"]
    rat_g = gpu["tiers"]["y_wt_rat"]
    ablation_labels = [
        "2D D-MPNN\n(Colab CUDA)",
        "2D RDKit\n(LightGBM)",
        "2D RDKit+ECFP4\n(LightGBM)",
        "Pure GFN2-xTB\nQuantum Only",
        "2D+pH7.4+3D\nCham/CryoEM",
        "+ GFN2-xTB\nQuantum ALPB",
        "+ Zero-Leakage\nEfflux/ADME",
        "5-Family Multimodal\nConsensus",
    ]
    ablation_r2 = [
        rat_g["2D_DMPNN_Baseline"]["r2"],
        rat_q["Baseline: 2D RDKit (LGB)"]["r2"],
        rat_q["Baseline: 2D RDKit+ECFP4/MACCS (LGB)"]["r2"],
        rat_q["First-Principles GFN2-xTB Quantum only (ET)"]["r2"],
        rat_q["2D + pH 7.4 + 3D Cham/CryoEM (ET)"]["r2"],
        rat_q["2D + pH 7.4 + 3D + GFN2-xTB Quantum (ET)"]["r2"],
        rat_q["Full Quantum+3D+pH+ZeroLeakAux (RF)"]["r2"],
        rat_f["ZeroParam_5Family_Multimodal_Consensus"]["r2"],
    ]
    bar_colors = [PALETTE["slate"]] * 3 + [PALETTE["purple"], PALETTE["teal"], PALETTE["teal"], PALETTE["navy"], PALETTE["orange"]]
    y_pos = np.arange(len(ablation_labels))
    bars = ax.barh(y_pos, ablation_r2, color=bar_colors, height=0.68, edgecolor="none")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(ablation_labels, fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlabel(r"Out-of-Scaffold $R^2$ (Strict ECFP4 Tanimoto $\leq 0.40$)")
    ax.set_title("A. Mechanistic Ablation Ladder (WT Rat, N=663)")
    ax.set_xlim(0.0, 0.56)
    ax.axvline(0.52, color=PALETTE["red"], linestyle="--", linewidth=1.2, alpha=0.8, label="Target criterion (0.52)")
    for b, val in zip(bars, ablation_r2):
        ax.text(val + 0.008, b.get_y() + b.get_height() / 2, f"{val:.3f}", va="center", fontsize=8.5, fontweight="bold")
    ax.legend(loc="lower right", frameon=False, fontsize=8.5)
    ax.grid(axis="x", linestyle=":", alpha=0.5)

    # Panel B: Strict Out-of-Scaffold Parity Plot (WT Rat N=663, colored by source)
    ax = axes[0, 1]
    m_rat = oof["y_wt_rat"].notna()
    yt = oof.loc[m_rat, "y_wt_rat"].values
    yp = oof.loc[m_rat, "pred_consensus5_y_wt_rat"].values
    is_lit = (oof.loc[m_rat, "in_friden"] | oof.loc[m_rat, "in_lawrenz"] | oof.loc[m_rat, "in_morales"]).values == 1
    ax.scatter(yt[~is_lit], yp[~is_lit], s=18, alpha=0.55, color=PALETTE["navy"], label=f"ChEMBL WT Rat (N={(~is_lit).sum()})", edgecolors="none")
    ax.scatter(yt[is_lit], yp[is_lit], s=24, alpha=0.78, color=PALETTE["orange"], label=f"Published Lit Rat (N={is_lit.sum()})", edgecolors="white", linewidth=0.3)
    lims = [-2.9, 1.4]
    ax.plot(lims, lims, "k-", linewidth=1.2, label="Identity (y = x)")
    ax.plot(lims, [x + 0.477 for x in lims], "k--", linewidth=0.8, alpha=0.5, label="±3-fold (±0.477 log10)")
    ax.plot(lims, [x - 0.477 for x in lims], "k--", linewidth=0.8, alpha=0.5)
    m_fin = rat_f["ZeroParam_5Family_Multimodal_Consensus"]
    ax.text(
        0.04, 0.94,
        f"$R^2 = {m_fin['r2']:.3f}$ [{m_fin['r2_ci95'][0]:.3f}, {m_fin['r2_ci95'][1]:.3f}]\n"
        f"RMSE = {m_fin['rmse']:.3f} $\\log_{{10}}$\n"
        f"Spearman $\\rho = {m_fin['spearman_rho']:.3f}$\n"
        f"Within 3-fold = {m_fin['within_3fold_pct']:.1f}%",
        transform=ax.transAxes, va="top", fontsize=8.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CBD5E1", alpha=0.92),
    )
    ax.set_xlim(lims); ax.set_ylim(lims)
    ax.set_xlabel(r"Experimental $\log_{10} K_{p,uu,\mathrm{brain}}$")
    ax.set_ylabel(r"Predicted $\log_{10} K_{p,uu,\mathrm{brain}}$ (Strict OOF)")
    ax.set_title("B. Strict Out-of-Scaffold Parity Plot (max Tanimoto = 0.397)")
    ax.legend(loc="lower right", frameon=False, fontsize=8.2)
    ax.grid(linestyle=":", alpha=0.4)

    # Panel C: Top 12 Interpretable Biophysical & Quantum Feature Importances (Zero anonymous bits!)
    ax = axes[1, 0]
    top_f = final["top_interpretable_features"][:12]
    f_names = [x["feature"] for x in top_f]
    f_vals = [x["importance_pct"] for x in top_f]
    def f_color(name):
        if "xtb" in name or "quantum" in name or "freesolv" in name or "dghyd" in name:
            return PALETTE["purple"]
        if any(k in name for k in ["imhb", "sasa", "cs_area", "seelig", "rg_"]):
            return PALETTE["teal"]
        if any(k in name for k in ["efflux", "mdr1", "bcrp", "pampa", "caco2", "transport"]):
            return PALETTE["orange"]
        return PALETTE["navy"]
    yp2 = np.arange(len(f_names))
    ax.barh(yp2, f_vals, color=[f_color(nm) for nm in f_names], height=0.68)
    ax.set_yticks(yp2)
    ax.set_yticklabels(f_names, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("5-Fold Averaged Feature Importance (%)")
    ax.set_title("C. Top Physical, Quantum (GFN2-xTB), 3D & Efflux Drivers")
    ax.grid(axis="x", linestyle=":", alpha=0.5)

    # Panel D: Sub-Cohort Generalization & Experimental Inter-Lab Noise Ceiling
    ax = axes[1, 1]
    sc = final["wt_rat_subcohorts_consensus5"]
    c_names = [
        "Primary WT Rat\n(N=663)",
        "ChEMBL WT Rat\nOnly (N=453)",
        "Morales 2024\nRat (N=142)",
        "Friden Rat\n(N=84)",
        "Lawrenz/Schrod.\nRat (N=82)",
        "Lit Rat Union\n(N=210)",
    ]
    c_keys = [
        "Primary WT Rat All (N=663)",
        "ChEMBL WT Rat Only (excluding Lit)",
        "Morales 2024 Rat Subset",
        "Friden Rat Benchmark Subset",
        "Lawrenz/Schrodinger Rat Subset",
        "Published Lit Union (Friden U Lawrenz U Morales)",
    ]
    c_r2 = [sc[k]["r2"] for k in c_keys]
    c_rho = [sc[k]["spearman_rho"] for k in c_keys]
    x = np.arange(len(c_names))
    w = 0.36
    b1 = ax.bar(x - w/2, c_r2, width=w, color=PALETTE["navy"], label=r"$R^2$ (OOF)")
    b2 = ax.bar(x + w/2, c_rho, width=w, color=PALETTE["teal"], label=r"Spearman $\rho$ (OOF)")
    ax.axhline(0.52, color=PALETTE["red"], linestyle="--", linewidth=1.1, label="Target $R^2 = 0.52$")
    ax.axhline(final["experimental_noise_ceiling"]["estimated_interlab_r2_ceiling"], color=PALETTE["slate"], linestyle=":", linewidth=1.1, label=f"Inter-lab $R^2$ ceiling ({final['experimental_noise_ceiling']['estimated_interlab_r2_ceiling']:.2f})")
    ax.set_xticks(x)
    ax.set_xticklabels(c_names, fontsize=8.0)
    ax.set_ylim(0.0, 0.92)
    ax.set_ylabel("Metric Value")
    ax.set_title("D. Strict Out-of-Scaffold Sub-Cohort Generalization")
    for bar in list(b1) + list(b2):
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2, h + 0.015, f"{h:.2f}", ha="center", va="bottom", fontsize=7.8)
    ax.legend(loc="upper left", frameon=False, fontsize=7.8, ncol=2)
    ax.grid(axis="y", linestyle=":", alpha=0.4)

    plt.tight_layout()
    fig.savefig(FIG_DIR / "bbb_kpuu_mechanistic_summary.png", dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved publication summary figure -> {FIG_DIR / 'bbb_kpuu_mechanistic_summary.png'}")


if __name__ == "__main__":
    main()
