# HuntingtonCAG: Lean 4 Proof Index

[![Interactive App](https://img.shields.io/badge/Live%20Explorer-huntington--kinetics.pages.dev-16735B)](https://huntington-kinetics.pages.dev)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24708715.svg)](https://doi.org/10.5281/zenodo.24708715)
[![Lean 4](https://img.shields.io/badge/Lean%204-v4.33.1%20%7C%200%20sorry-007A5E)](./HuntingtonCAG.lean)

## Overview

Try the live visual explorer at **[huntington-kinetics.pages.dev](https://huntington-kinetics.pages.dev)** to drag the aliasing dial and watch two different disease models match the same autopsy snapshot.

This folder holds our computer-checked **Lean 4** proof file, [`HuntingtonCAG.lean`](./HuntingtonCAG.lean). The file spans **5,360 lines** and proves **36 main theorems**. Every proof compiles cleanly with **zero unproven gaps (zero `sorry`)**, zero custom axioms, and zero build warnings. All 36 theorems use only Lean's standard axioms.

The proofs study how DNA repeats grow and kill brain cells over time. We track surviving cells with a birth-with-killing Markov chain:

$$\frac{dq_{k_0, k_0}}{dt} = -\gamma_{k_0} q_{k_0, k_0}(t), \qquad \frac{dq_{k_0, k}}{dt} = \lambda_{k-1} q_{k_0, k-1}(t) - \gamma_k q_{k_0, k}(t) \quad (k > k_0).$$

| Symbol | Meaning |
|---|---|
| `λ_k > 0` | Repeat growth rate (`k → k + 1`) |
| `μ_k ≥ 0` | Neuron death rate at length `k` |
| `γ_k = λ_k + μ_k` | Total exit rate from length `k` |
| `S_{k0}(t)` | Surviving cell fraction `Σ q_{k0,k}(t)` |
| `p_{k0,t}(k)` | Survivor repeat histogram `q_{k0,k}(t) / S_{k0}(t)` |
| Toolchain & Preprint | `leanprover/lean4:v4.33.1` (Mathlib `v4.33.1`) · Concept DOI [`10.5281/zenodo.24708715`](https://doi.org/10.5281/zenodo.24708715) |

## Theorem Index (36 Axiom-Checked Theorems)

| Result | Scope | Lean 4 Theorem(s) | Location in [`HuntingtonCAG.lean`](./HuntingtonCAG.lean) |
| :--- | :--- | :--- | :--- |
| **CTMC Forward & Backward Kolmogorov ODEs (Lemma 1(2))** | All `Model` (`λ > 0`, `μ ≥ 0`), arbitrary confluent `γ_i = γ_j` | `hasDerivAt_q_self`, `hasDerivAt_q_succ`, `q_backward_conv`, `hasDerivAt_q_backward` | [L461–L538](./HuntingtonCAG.lean#L461-L538) |
| **Non-Explosive Survival Identity & Zero-Death Characterization (Lemma 1(3))** | All `m.NonExplosive` (`¬ Summable (fun k => (1 + μ_k) / γ_k)`) | `survival_identity_nonExplosive`, `S_eq_one_iff_mu_zero` | [L714–L868](./HuntingtonCAG.lean#L714-L868) |
| **Elementary Strict Log-Concavity (Lemma 2)** | All `Model`, `k > k₀`, `t > 0`: `(log q_{k₀,k})'' < 0` | `q_logDeriv_antitone_and_strict`, `q_log_second_deriv_neg` | [L1020–L1078](./HuntingtonCAG.lean#L1020-L1078) |
| **Strict MLR Monotonicity Laws A & B (Lemma 3)** | Age-ordering (`0 < T₁ < T₂`, strictly decreasing on `ℝ`) and allele-ordering (`k₀ < k₁ ≤ k`, `0 < T₁ ≤ T₂`, strictly increasing on `ℝ`) | `lawA_general`, `lawA_q`, `lawB_q` | [L1577–L1674](./HuntingtonCAG.lean#L1577-L1674) |
| **Self-Contained Karlin–Proschan MLR Convolution Preservation (Lemma 4)** | Strict MLR preserved under convolution with positive PF2 kernels | `karlin_proschan_conv` | [L1679–L1841](./HuntingtonCAG.lean#L1679-L1841) |
| **Exact Closed-Form Affine-Exit-Rate Identity (Lemma 6)** | Arbitrary `λ_k > 0` with `γ_k = γ₀ + c(k - k₀)` (including `c = 0`) | `q_affine_gamma` | [L1879–L1941](./HuntingtonCAG.lean#L1879-L1941) |
| **Theorem 1(a): Single-Snapshot Zero-Death Rigidity** | `m = 1` with `S_{k₀}(T) = 1` uniquely identifies `μ ≡ 0` and all `λ_k` on `NonExplosive` models | `theorem1a_zero_death_rigidity`, `theorem1a_zero_death_rigidity_pS` | [L2013–L2073](./HuntingtonCAG.lean#L2013-L2073) |
| **Theorem 1(b): Universal Single-Snapshot Aliasing (`S_{k₀}(T) < 1`)** | Every non-explosive model with `S_{k₀}(T) < 1` admits an injective 1-parameter family indexed by `s ∈ (0, 1]` of distinct non-explosive aliases matching `(p_{k₀,T}, S_{k₀}(T))` identically | `theorem1b_universal_aliasing` | [L2458–L2621](./HuntingtonCAG.lean#L2458-L2621) |
| **Theorem 1(c) & Theorem 3(b4)(1): Closed-Form Affine-Death Aliasing & Single-Age All-Allele Gauge** | Explicit linear-death family matching `(p_{k₀,T}, S_{k₀}(T))` AND matching conditioned `p_{a,T}` across **all** alleles `a ≥ k₀` simultaneously | `theorem1c_affine_death_aliasing` | [L2086–L2227](./HuntingtonCAG.lean#L2086-L2227) |
| **Theorem 2(a): Single-Allele Two-Age Conditioned-Only Exact Gauge** | `(p_{k₀,T₁}, p_{k₀,T₂})` (`0 < T₁ < T₂`) uniquely pins all `λ_k` and all `μ_k - μ_{k₀}`; constant shift `μ'_k = μ_k + c` is the **complete** equivalence class | `theorem2a_conditioned_gauge`, `theorem2a_expansion_and_relative_death_unique` | [L2629–L2747](./HuntingtonCAG.lean#L2629-L2747) |
| **Theorem 2(b)–(c): Single-Survival-Count Global Injectivity & Closed-Form `S_{k₀}(T₂)` Recovery** | Adding any single `S_{k₁}(T₃)` (`k₁ ≥ k₀, T₃ > 0`) renders the forward map globally injective across all `Model` (including confluent `γ_i = γ_j` and `μ_k = 0`) | `theorem2b_single_survival_global_injectivity`, `theorem2_unconditioned_global_uniqueness`, `theorem2c_survival_recovery` | [L2753–L2806](./HuntingtonCAG.lean#L2753-L2806) |
| **Theorem 3(a): Multi-Allele Sufficient Condition (Seed + Gaps `≤ 2`)** | Adjacent non-decreasing age uniqueness (`k₁ = k₀ + 1, T₁ ≤ T₂`), backward Gap-1 & Gap-2 recovery, and full chain uniqueness from any Type 1 or Type 2 seed | `theorem3a_adjacent_nondecreasing`, `backward_gap1_recovery`, `backward_gap2_recovery`, `theorem3a_general_seed_and_gaps` | [L2813–L3114](./HuntingtonCAG.lean#L2813-L3114) |
| **Theorem 3(b1) & 3(b3): The Huntington's Cohort Paradox & Leading Gap-`≥ 3` Permutation Aliasing** | For **every** `r ≥ 1`, **every** `a₀ < … < a_{r-1}`, and **every** strictly decreasing `T₀ > … > T_{r-1} > 0`, explicit non-asymptotic coupling (`Λ = log(6r+2)/T_{r-1}`) + `γ_{a_{r-1}+1} ↔ γ_{a_{r-1}+2}` swap produces distinct non-explosive aliases matching all `(p_{a_j,T_j}, S_{a_j}(T_j))` AND all tails `m_tail ≥ a_{r-1} + 3` for all `t` | `theorem3b1_huntington_cohort_paradox` | [L3750–L4193](./HuntingtonCAG.lean#L3750-L4193) |
| **Theorem 3(b2) & 3(b4)(2): Allele-Gap (`k₁ ≥ k₀ + 2`) & Missing-`S₂` Joint Inductive Aliasing** | Unified Watson's-Lemma inductive aliasing with `μ_k ≥ γ_k/2` (non-explosive) covering both `k₁ ≥ k₀ + 2` (`κ = 1`, all `T₁, T₂ > 0`) and adjacent `k₁ = k₀ + 1` missing `S_{k₀+1}(T₂)` (`κ ∈ (0, 1)`) | `theorem3b2_3b4_unified_aliasing`, `theorem3b2_allele_gap_aliasing`, `theorem3b4_missing_S2_aliasing` | [L4588–L5013](./HuntingtonCAG.lean#L4588-L5013) |
| **Corollary 3.1: Complete Necessary & Sufficient Classification of All 2-Snapshot Designs** | Exact `↔`: full observation on `{(k₀, T₁), (k₁, T₂)}` (`k₀ ≤ k₁`, distinct) is globally injective on `NonExplosive` models **iff** `(k₁ = k₀ ∧ T₁ ≠ T₂) ∨ (k₁ = k₀ + 1 ∧ T₁ ≤ T₂)` | `corollary3_1_two_snapshot_classification` | [L5020–L5065](./HuntingtonCAG.lean#L5020-L5065) |
| **Theorem 4: Exact Block-Triangular Log-Jacobian & Two-Regime Residence-Time Conditioning** | Augmented identity `m_k(T) = (e_{γ_k} ⋆ q_k)(T) / q_k(T)`, exact `2 × 2` log-Jacobian `det(J_k) = -(m_k(T₂) - m_k(T₁)) < 0`, constant-rate closed form `m_k(T) = T / (k - k₀ + 1)`, and exact high-exit-rate `O(γ_k⁻²)` collapse `γ² Δm_k → g'_{k-1}(T₁) - g'_{k-1}(T₂) > 0` | `theorem4_1_augmented_identity`, `theorem4_1_log_derivs`, `theorem4_1_jacobian_det`, `theorem4_3a_constant_rate_residence_time`, `theorem4_3b_high_gamma_collapse` | [L5076–L5358](./HuntingtonCAG.lean#L5076-L5358) |

## Build & Verify Locally

```bash
# Toolchain: leanprover/lean4:v4.33.1 (Mathlib v4.33.1)
lake exe cache get
lake build
```

All 36 theorems pass `#print axioms` with standard Lean axioms only (`propext`, `Classical.choice`, `Quot.sound`). Zero `sorry`, zero custom axioms, and zero build warnings exist.
