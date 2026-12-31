# HuntingtonCAG: Lean 4 Proof Index (v2 & v3)

[![Interactive App](https://img.shields.io/badge/Live%20Explorer-huntington--kinetics.pages.dev-16735B)](https://huntington-kinetics.pages.dev)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24708715.svg)](https://doi.org/10.5281/zenodo.24708715)
[![Lean 4](https://img.shields.io/badge/Lean%204-v4.33.1%20%7C%200%20sorry-007A5E)](./HuntingtonCAGV3.lean)

> **Try the live tool:** **[huntington-kinetics.pages.dev](https://huntington-kinetics.pages.dev)**. Drag the slider to see two distinct disease models match the exact same brain snapshot.

## What This Folder Proves in Plain English

In Huntington's disease, a short three-letter DNA repeat (`CAG`) grows inside brain cells over decades until cells die. Doctors can inspect human brain tissue only once at autopsy. That gives just one snapshot in time per person.

This folder holds our **Lean 4** math proofs showing what snapshot data can and cannot separate. The code spans **11,081 lines** across **5 `.lean` files**. It proves **85 active theorems** (**83** full + **2** scope-caveated v3 algebraic lemmas) and **109 lemmas**, plus **2** `@[deprecated]` name aliases kept for compatibility. Every file has **zero `sorry`**, **zero custom axioms**, and **zero `native_decide`**.

- **Untouched v2 core ([`HuntingtonCAG.lean`](./HuntingtonCAG.lean)):** Holds `5,360` lines, `36` full theorems, and `92` lemmas. It proves single-snapshot aliasing, the Cohort Paradox, exact 2-snapshot rules, and the `O(γ_k⁻²)` time drop.
- **v3 extension files ([`HuntingtonCAGV3.lean`](./HuntingtonCAGV3.lean)):** Adds `5,721` lines, `49` active theorems (`47` full + `2` scope-caveated), and `17` lemmas across three files. They cover repeat shrinkage (`Contractions.lean`), best study ages and budgets (`OptimalDesign.lean`), and Fisher data-loss bounds (`GeneralDimDPI.lean`).

### Scope Caveats on 2 Renamed v3 Lemmas (`@[deprecated]` Aliases Kept)

After a code audit on December 30, 2026, two overstated v3 theorem names were renamed to match what they prove algebraically, while keeping `@[deprecated]` wrappers for old callers:

1. **`bdk_generator_matrix_determines_rates`** (replaces `@[deprecated] bdk_short_time_generator_identifiability` in `Contractions.lean`): extracts rates algebraically from equal generator matrices (`Q₁ = Q₂`), without a time variable `t` or derivative `q'(0⁺)`.
2. **`ctmc_path_fisher_diag_formula_posDef`** (replaces `@[deprecated] theorem5_ctmc_path_fisher_diagonal` in `GeneralDimDPI.lean`): proves positivity and `Matrix.PosDef` of a postulated diagonal formula (`ctmcPathFisherDiag`), not derived from CTMC trajectory measures or bridged to the `[Fintype Ω]` DPI.

| Module | Lines | Active `theorem` | `lemma` | Scope |
| :--- | ---: | ---: | ---: | :--- |
| [`HuntingtonCAG.lean`](./HuntingtonCAG.lean) *(v2 baseline)* | 5,360 | 36 *(full)* | 92 | Pure birth-with-killing CTMC identifiability (Lemmas 1–4, 6; Theorems 1–4; Cor. 3.1) |
| [`HuntingtonCAG/Contractions.lean`](./HuntingtonCAG/Contractions.lean) *(v3)* | 1,329 | 16 *(15 full + 1 scoped)* | 4 | Birth-death-killing (BDK) chain with contractions (`k → k - 1`) and aliasing gauges (+1 `@[deprecated]` alias) |
| [`HuntingtonCAG/OptimalDesign.lean`](./HuntingtonCAG/OptimalDesign.lean) *(v3)* | 1,938 | 17 *(full)* | 5 | Optimal study design (`D-/c-/A-optimal` budgets, exact Laguerre ages, peak bracketing) |
| [`HuntingtonCAG/GeneralDimDPI.lean`](./HuntingtonCAG/GeneralDimDPI.lean) *(v3)* | 2,429 | 16 *(15 full + 1 scoped)* | 8 | General-dimension Gap-`d` recovery (`Lemma 5`), Loewner Fisher DPI & Cramér–Rao (`Theorem 5`) (+1 `@[deprecated]` alias) |
| [`HuntingtonCAGV3.lean`](./HuntingtonCAGV3.lean) *(v3 umbrella)* | 25 | 0 | 0 | Top-level import combining v2 and all three v3 modules |
| **Total** | **11,081** | **85** *(83 full + 2 scoped)* | **109** | **Standard axioms only: `[propext, Classical.choice, Quot.sound]`** |

### Core Rate Law & Symbols

In the pure growth-and-loss chain, cell shares $q_{k_0, k}(t)$ obey:

$$\frac{dq_{k_0, k_0}}{dt} = -\gamma_{k_0} q_{k_0, k_0}(t), \qquad \frac{dq_{k_0, k}}{dt} = \lambda_{k-1} q_{k_0, k-1}(t) - \gamma_k q_{k_0, k}(t) \quad (k > k_0).$$

[`Contractions.lean`](./HuntingtonCAG/Contractions.lean) also adds repeat shrink rates (`c_k ≥ 0`, `k → k - 1`), growth rates (`b_k ≥ 0`), and cell loss rates (`d_k ≥ 0`).

| Symbol | Plain-English Meaning |
|---|---|
| `λ_k > 0` (or `b_k ≥ 0`) | Repeat growth rate (`k → k + 1`) |
| `c_k ≥ 0` | Repeat shrink rate (`k → k - 1`, in `Contractions.lean`) |
| `μ_k ≥ 0` (or `d_k ≥ 0`) | Cell death rate at repeat length `k` |
| `γ_k = λ_k + μ_k` | Total exit rate leaving length `k` |
| `S_{k0}(t)` | Share of living cells `Σ q_{k0,k}(t)` |
| `p_{k0,t}(k)` | Repeat histogram of living cells `q_{k0,k}(t) / S_{k0}(t)` |

---

## Theorem Index (83 Full + 2 Scope-Caveated Theorems)

<details>
<summary><strong>v2 Core Theorem Index (36 Theorems in <code>HuntingtonCAG.lean</code>)</strong></summary>

| Result | Lean 4 Theorem(s) | Location |
| :--- | :--- | :--- |
| **Forward & Backward ODEs (Lemma 1(2))** | `hasDerivAt_q_self`, `hasDerivAt_q_succ`, `q_backward_conv`, `hasDerivAt_q_backward` | [L461–L538](./HuntingtonCAG.lean#L461-L538) |
| **Survival Identity & Zero Death (Lemma 1(3))** | `survival_identity_nonExplosive`, `S_eq_one_iff_mu_zero` | [L714–L868](./HuntingtonCAG.lean#L714-L868) |
| **Strict Log-Concavity (Lemma 2)** | `q_logDeriv_antitone_and_strict`, `q_log_second_deriv_neg` | [L1020–L1078](./HuntingtonCAG.lean#L1020-L1078) |
| **MLR Monotonicity Laws A & B (Lemma 3)** | `lawA_general`, `lawA_q`, `lawB_q` | [L1577–L1674](./HuntingtonCAG.lean#L1577-L1674) |
| **Karlin–Proschan Convolution (Lemma 4)** | `karlin_proschan_conv` | [L1679–L1841](./HuntingtonCAG.lean#L1679-L1841) |
| **Affine Exit-Rate Closed Form (Lemma 6)** | `q_affine_gamma` | [L1879–L1941](./HuntingtonCAG.lean#L1879-L1941) |
| **Theorem 1(a–c): Single-Snapshot Rigidity & Aliasing** | `theorem1a_zero_death_rigidity`, `theorem1b_universal_aliasing`, `theorem1c_affine_death_aliasing` | [L2013–L2621](./HuntingtonCAG.lean#L2013-L2621) |
| **Theorem 2(a–c): Two-Age Gauge & Global Uniqueness** | `theorem2a_conditioned_gauge`, `theorem2b_single_survival_global_injectivity`, `theorem2c_survival_recovery` | [L2629–L2806](./HuntingtonCAG.lean#L2629-L2806) |
| **Theorem 3(a): Multi-Allele Sufficient Condition** | `theorem3a_adjacent_nondecreasing`, `backward_gap1_recovery`, `backward_gap2_recovery`, `theorem3a_general_seed_and_gaps` | [L2813–L3114](./HuntingtonCAG.lean#L2813-L3114) |
| **Theorem 3(b1–b4): Cohort Paradox & Gap Aliasing** | `theorem3b1_huntington_cohort_paradox`, `theorem3b2_allele_gap_aliasing`, `theorem3b4_missing_S2_aliasing` | [L3750–L5013](./HuntingtonCAG.lean#L3750-L5013) |
| **Corollary 3.1: Complete 2-Snapshot Classification** | `corollary3_1_two_snapshot_classification` | [L5020–L5065](./HuntingtonCAG.lean#L5020-L5065) |
| **Theorem 4: Log-Jacobian & High-Exit Collapse** | `theorem4_1_jacobian_det`, `theorem4_3a_constant_rate_residence_time`, `theorem4_3b_high_gamma_collapse` | [L5076–L5358](./HuntingtonCAG.lean#L5076-L5358) |

</details>

<details>
<summary><strong>v3 Extension Theorem Index (49 New Theorems Across 3 Files)</strong></summary>

| Module | Key Lean 4 Theorems | Lines |
| :--- | :--- | :--- |
| **`Contractions.lean`** (15 full + 1 scoped) | `bdk_generator_tridiagonal`, `bdk_master_eq_continuity`, `bdk_contraction_breaks_pure_birth_support`, `bdk_uniform_killing_shift_gauge`, `bdk_diagonal_similarity_gauge`, `bdk_single_age_flux_aliasing`, `bdk_two_age_edge_flux_identifiable_iff`, `bdk_generator_matrix_determines_rates` *(scoped; `@[deprecated]` alias kept)*, `bdk_two_state_explicit_solution` | [L111–L1329](./HuntingtonCAG/Contractions.lean#L111-L1329) |
| **`OptimalDesign.lean`** (17 full) | `oed_fim2_det_formula`, `oed_modelFIM2_posDef_iff`, `oed_D_optimal_allocation_half`, `oed_c_optimal_gamma_allocation`, `oed_A_optimal_allocation`, `laguerreDetKernel_global_max`, `oed_constant_rate_exact_global_opt`, `oed_general_model_existence`, `oed_general_model_peak_bracketing` | [L90–L1938](./HuntingtonCAG/OptimalDesign.lean#L90-L1938) |
| **`GeneralDimDPI.lean`** (15 full + 1 scoped) | `lemma5_1_ect_zero_bound`, `lemma5_1_ect_sign_matching`, `chapman_kolmogorov_gap_d`, `lemma5_2_general_gap_d_recovery`, `theorem5_fisher_dpi_loewner`, `loewner_inv_antitone`, `theorem5_cramer_rao_loewner_and_dpi`, `ctmc_path_fisher_diag_formula_posDef` *(scoped; `@[deprecated]` alias kept)*, `chebyshev_association_discrete`, `f_divergence_dpi` | [L79–L2429](./HuntingtonCAG/GeneralDimDPI.lean#L79-L2429) |

</details>

---

## Build & Verify Locally

```bash
# Toolchain: leanprover/lean4:v4.33.1 (Mathlib v4.33.1)
lake exe cache get
LEAN_NUM_THREADS=2 lake build
```

All **85 active theorems** (`83` full + `2` scope-caveated) and **109 lemmas** use standard Lean axioms only (`propext`, `Classical.choice`, `Quot.sound`), with zero `sorry`, zero `admit`, and zero `native_decide`.
