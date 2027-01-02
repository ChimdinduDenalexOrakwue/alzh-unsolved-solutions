# `bbb-kpuu` — Free Brain-Drug Entry & Physics Fusion

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25245313.svg)](https://doi.org/10.5281/zenodo.25245313)
[![Live Explorer](https://img.shields.io/badge/Live_Explorer-bbb--kpuu.pages.dev-16735B)](https://bbb-kpuu.pages.dev)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

> **Try it live in your browser:** **[bbb-kpuu.pages.dev](https://bbb-kpuu.pages.dev)** · **Preprint (Zenodo Concept DOI):** [`10.5281/zenodo.25245313`](https://doi.org/10.5281/zenodo.25245313).

## What `bbb-kpuu` Does

Most brain drugs fail because the blood-brain barrier blocks them. Tight vessel walls slow polar drugs down. Active pumps (`P-gp`, `BCRP`) throw many drugs right back into blood.

Old `logBB` sets mix free active drug with oily drug stuck in brain fat. **`bbb-kpuu`** instead predicts **free brain-to-blood ratio ($K_{p,uu,\text{brain}}$)**. That number tracks how much free drug can reach brain targets. It pairs charge chemistry, a **LeiCNS-PK3.0** brain flow model, and physics-guided ML blending.

---

## Core Tools Inside the Package

- **Brain entry tool (`predict_kpuu`):** Cleans any `SMILES` string with RDKit. It scores pH 7.4 charge states (`micro_pka_bundle.joblib`), predicts $\log_{10} K_{p,uu,\text{brain}}$, labels pump risk, and gives `90%` error bars (`v3_deploy_bundle.joblib`).
- **Charge & pH trapping (`bbb_kpuu.ionization`):** Computes exact neutral, plus, minus, and twin-charge shares at pH `7.4`. It also computes cell (`pH 7.0`) and lysosome (`pH 5.0`) trapping.
- **Brain flow model (`bbb_kpuu.leicns_pk`):** Runs **LeiCNS-PK3.0** rate equations for blood, brain fluid (`ECF`/`ICF`), spinal fluid (`CSF`), and target binding across IV and oral doses.
- **Zero-leak split tools (`bbb_kpuu.chemistry`):** Runs Morgan `ECFP4` overlap checks and `InChIKey` matching to keep train and test scaffolds `<= 0.40` apart.

---

## Key Verified Results (`Status: Partial`)

All main runs test wild-type rat $\log_{10} K_{p,uu,\text{brain}}$ (`N = 663`) under strict unseen-scaffold splits (`ECFP4 Tanimoto <= 0.40`, `max = 0.3973`). Zero `B3DB` or `logBB` rows enter training or features.

| Benchmark / Model | Key Metric | Honest Scope / Comparison |
|---|---:|---|
| **V3 Strictly Nested CV** (`N = 663` WT rat) | **`R² = 0.5141`** (`RMSE = 0.4719`, `ρ = 0.6711`) | `+0.0102 R²` over v2 (`0.5039`, 95% CI `[-0.0037, +0.0238]`, `p = 0.151`); `71.79%` within 3×; `0.00e+00` leak drift. |
| **21-Param Closed-Form LeiCNS-PK3.0 Law** | **`R² = 0.4684`** (`RMSE = 0.4936`, `ρ = 0.6514`) | Pure physics equation (`+0.0085` vs. v2 `0.4599`). |
| **Direct Rat-ML Human Check** (Sato 2021, `N = 16`) | `R² = 0.3557` (`RMSE = 0.4868`, `r = 0.6483`) | Direct rat ML (not routed through CNS ODE); `75.0%` within 3×, but drops to `R² = -0.3109` removing Cefotaxime. |
| **Standalone Portable Deploy Bundle** (`1.70 MB`) | `R² = 0.3681` (`RMSE = 0.5381`, `90.5%` cov.) | Pure-NumPy wheel (no LightGBM needed); historical V1 refs: 2D LightGBM (`0.3106`), D-MPNN (`0.2507`). |

### Honest Limits

- **Why status stays `Partial`:** Hitting `RMSE <= 0.42` needs `R² >= 0.6151`. Rat lab noise alone sits near `σ = 0.318` (`R²_max ≈ 0.79`). Strong pump outliers (`< -1.5`) still pull RMSE up to `0.4719`. V3 vs. V2 paired-bootstrap CIs also cross zero (`R² [-0.0037, +0.0238]`, `RMSE [-0.0117, +0.0017]`).
- **Human brain transfer limits (`N = 16` and `N = 13`):** The Sato 2021 `N = 16` check uses direct rat-trained ML predictions and never passes through the 5-compartment CNS ODE. Dropping one drug (Cefotaxime) collapses `R²` from `+0.3557` to `-0.3109`. On the paired wet-lab rat subset (`N = 13`), v3 hits `R² = -0.4973` (`69.23%` within 3×) and trails wet-lab rat on MAE and rank correlation.
- **Fallback mode:** Passing `use_bundle=False` runs the pure physics law without error bars (`interval_calibrated=False`).

---

## Quickstart (Python & CLI)

```python
from bbb_kpuu import predict_kpuu, simulate_leicns_pk, LeiCNSParameters

# Predict free brain entry for caffeine and loperamide
preds = predict_kpuu([
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",  # caffeine
    "CN(C)C(=O)C(CCN1CCC(O)(c2ccc(Cl)cc2)CC1)(c1ccccc1)c1ccccc1",  # loperamide
])
for p in preds:
    print(p.ik14, f"log10_kpuu={p.log10_kpuu:.2f}", f"kpuu={p.kpuu:.3f}", p.regime)

# Simulate 24h brain exposure & target occupancy
sim = simulate_leicns_pk(LeiCNSParameters(kpuu_brain=0.85, fu_plasma=0.10, fu_brain=0.05, target_ki_nm=15.0))
print(f"Steady-state Kp,uu,ECF = {sim.kpuu_ecf_ss:.3f}, Peak RO = {sim.peak_occupancy_pct:.1f}%")
```

```bash
bbb-kpuu predict "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
bbb-kpuu ionize "CC(=O)Oc1ccccc1C(=O)O" --ph 7.4
bbb-kpuu simulate --kpuu 0.05 --fup 0.05 --fub 0.02 --ki-nm 10.0 --hours 24
bbb-kpuu inspect
```

See [`RESULTS.md`](RESULTS.md) and `outputs_v3/` for full data tables and test scripts.

## Citation

Preprint (Zenodo Concept DOI): [`10.5281/zenodo.25245313`](https://doi.org/10.5281/zenodo.25245313).

> Chimdindu Denalex Orakwue (2026). *Mechanistic Blood–Brain Barrier Kp,uu,brain Prediction Under Strict Scaffold Isolation: Expanded Transporter Transfer, Micro-pKa Speciation, Tobit Left-Censored Calibration, and Inter-Laboratory Noise-Floor Decomposition*. Zenodo. https://doi.org/10.5281/zenodo.25245313
