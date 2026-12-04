# Huntington's Disease Somatic CAG Expansion Kinetics (`huntington-somatic-cag-kinetics`)

[![Interactive App](https://img.shields.io/badge/Live%20Explorer-huntington--kinetics.pages.dev-16735B)](https://huntington-kinetics.pages.dev)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24708715.svg)](https://doi.org/10.5281/zenodo.24708715)
[![Lean 4](https://img.shields.io/badge/Lean%204-36%20theorems%20%7C%200%20sorry-007A5E)](./lean/HuntingtonCAG.lean)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](../LICENSE)

> **Interactive Visual Explorer:** Try the live browser Markov-chain lab at **[huntington-kinetics.pages.dev](https://huntington-kinetics.pages.dev)** — drag the aliasing dial, test the 5-allele cohort paradox, add a second donor age to shatter it, and scrub the 5.7-hour cliff at 150 CAG.

## The Problem in Plain English

Huntington's disease comes from a three-letter DNA "stutter" (`CAG`) inside the `HTT` gene. Over decades, that stutter grows longer inside vulnerable brain cells. Once a brain cell passes about **150 repeats**, it dies quickly.

Doctors cannot take brain samples from living people over time. They can only measure repeat lengths once, in brain tissue donated after death. That raises a key question. From frozen autopsy snapshots, can we separate **how fast repeats grow** (`λ_k`) from **how fast neurons die** (`μ_k`)?

Our math gives a clear answer — and reveals two big surprises:

1. **The Huntington's Cohort Paradox:** One autopsy snapshot is never enough once any cells die. Even a full multi-patient autopsy cohort where people with longer inherited stutters die younger has a built-in blind spot. Different mixes of growth speed and cell death rate produce the **exact same autopsy snapshots** and survival counts across every group.
2. **A ~10-million-fold sample wall above 150 repeats:** We prove the exact design that breaks the blind spot. Sample the same inherited repeat length at two different ages, plus one survival count. Even then, cells speed past 150 repeats so fast that the timing gap shrinks to **5.7 hours** at 150 CAG. Single-repeat snapshots thus need roughly **10 million times more neurons** (`~9×10⁶–1.7×10⁷×`: `1.61×10⁹` vs. `1.80×10²` per age) than tracking cells over time. Smooth or parametric models are needed above the toxic cutoff.

All **36 core theorems** are checked by computer in **5,360 lines of Lean 4** (`v4.33.1`) with **zero unproven gaps (zero `sorry`)** and standard axioms only. All numerical scripts and cohort checks use **simulated illustrative cohorts (no new patient data)**.

---

## Four Core Results (Machine-Checked in Lean 4)

| Result | Plain-English Meaning | Exact Scope & Key Numbers |
|---|---|---|
| **Theorem 1: Single-Snapshot Split** | One autopsy snapshot pins down growth rates only if zero cells died (`S = 1`). Once any neuron dies (`S < 1`), an infinite family of distinct models fits the snapshot identically. | Exact `S = 1` rigidity (`theorem1a`) + continuous 1-parameter alias family (`theorem1b`, `theorem1c`). |
| **Theorem 2: Two-Age Recovery** | Measuring one inherited allele at two different ages recovers all growth speeds `λ_k` and relative death rates `μ_k − μ_{k0}` with zero survival counts. Adding one survival fraction pins down every rate uniquely. | Globally injective across confluent exit rates (`γ_i = γ_j`) and zero-death states via 1D bisection (`theorem2a`–`2c`). |
| **Theorem 3 & Corollary 3.1: Cohort Paradox** | A 2-snapshot design works **if and only if** it uses one allele at two ages, or adjacent alleles (`k_0`, `k_0 + 1`) with non-decreasing ages. Any clinical cohort with rising alleles and falling ages of death fails uniqueness. | Exact `↔` classification (`corollary3_1`) + explicit non-explosive alias construction for every cohort size `r ≥ 1` (`theorem3b1`). |
| **Theorems 4–5: Sample-Size Wall** | The two-age map has exact `2 × 2` log-Jacobian `-(m_k(T_2) − m_k(T_1))`. At high exit rates, that gap shrinks as `O(γ_k⁻²)` and forces huge neuron counts for unsmoothed single-repeat estimates. | `Δm_k = 5.7 h` at `k = 150` CAG on a calibrated Handsaker-2025 MSN model (`1.61×10⁹` vs. `1.80×10²` neurons/age; `~9×10⁶–1.7×10⁷×`). |

---

## Verify Everything Locally

Run these commands from `huntington-somatic-cag-kinetics/`:

```bash
# 1. Machine-verify all 36 theorems in Lean 4 (v4.33.1, 0 sorry, standard axioms only)
cd lean
lake exe cache get
lake build

# 2. Run the 60-to-100-digit mpmath analytical & simulated-cohort verification suite
cd ../analytical
python3 verify_proof.py
```

---

## Technical Details & Citation

<details>
<summary><strong>Directory Layout, Scope Notes &amp; Links</strong></summary>

- **Interactive Web App:** [`https://huntington-kinetics.pages.dev`](https://huntington-kinetics.pages.dev) · source in [`web/`](./web/).
- **Preprint (Concept DOI — Always Latest):** [`https://doi.org/10.5281/zenodo.24708715`](https://doi.org/10.5281/zenodo.24708715).
- **Lean 4 Theorem Index (Line-by-Line):** [`lean/README.md`](./lean/README.md) · [`lean/HuntingtonCAG.lean`](./lean/HuntingtonCAG.lean).
- **Analytical Monograph & Script:** [`analytical/PROOF.md`](./analytical/PROOF.md) · [`analytical/verify_proof.py`](./analytical/verify_proof.py).
- **Target Problem:** [`alzh.ai/unsolved/huntington-somatic-cag-kinetics`](https://alzh.ai/unsolved/huntington-somatic-cag-kinetics).

**Scope note:** The theorems model birth-with-killing Markov chains (`λ_k > 0`, `μ_k ≥ 0`) measured at autopsy snapshots. Studying repeat shrink events or live tracking needs direct time-series data. All cohort plots and script tests use **simulated illustrative cohorts** at example alleles and ages (no new patient data).

```text
huntington-somatic-cag-kinetics/
├── README.md                  # Plain-English guide & reproduction commands
├── web/                       # Live Vite + React + TypeScript CTMC visual explorer & parity tests
├── lean/
│   ├── HuntingtonCAG.lean     # 5,360-line Lean 4 + Mathlib v4.33.1 proof file (36 theorems, 0 sorry)
│   ├── README.md              # Theorem-by-theorem index with exact line links
│   ├── lakefile.toml          # Lake build config
│   └── lean-toolchain         # leanprover/lean4:v4.33.1
└── analytical/
    ├── PROOF.md               # Self-contained analytical monograph
    └── verify_proof.py        # 60–100-digit mpmath symbolic & simulated-cohort verifier
```

</details>

<details>
<summary><strong>BibTeX Citation (Concept DOI)</strong></summary>

```bibtex
@misc{orakwue_2026_huntington,
  author       = {Orakwue, Chimdindu Denalex},
  title        = {Joint Identifiability, Aliasing, and Statistical
                  Conditioning of Accelerating Somatic CAG Expansion
                  and Threshold Neuronal Loss from Cross-Sectional
                  Snapshots},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24708715},
  url          = {https://doi.org/10.5281/zenodo.24708715}
}
```

</details>

**Author:** Chimdindu Denalex Orakwue ([ORCID: 0009-0003-9851-042X](https://orcid.org/0009-0003-9851-042X)) · **License:** [MIT License](../LICENSE).
