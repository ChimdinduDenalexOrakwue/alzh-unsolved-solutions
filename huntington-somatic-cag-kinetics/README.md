# `huntington-somatic-cag-kinetics`: Joint Identifiability, Aliasing, and Statistical Conditioning of Somatic CAG Expansion & Neuronal Loss

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24708716.svg)](https://doi.org/10.5281/zenodo.24708716)

- **Preprint (21 pp, PDF + LaTeX source + ancillary Lean 4 & verification bundle):** [`https://doi.org/10.5281/zenodo.24708716`](https://doi.org/10.5281/zenodo.24708716) ([Zenodo Record 24708716](https://zenodo.org/records/24708716))
- **Target Problem:** [`alzh.ai/unsolved/huntington-somatic-cag-kinetics`](https://alzh.ai/unsolved/huntington-somatic-cag-kinetics)
- **Lean 4 Formalization (5,360 lines, 36 axiom-checked theorems, `0 sorry`):** [`lean/HuntingtonCAG.lean`](./lean/HuntingtonCAG.lean) · [`lean/README.md`](./lean/README.md)
- **Analytical Monograph & 100-Digit Verification Suite:** [`analytical/PROOF.md`](./analytical/PROOF.md) · [`analytical/verify_proof.py`](./analytical/verify_proof.py)

---

## Overview

We establish a complete mathematical and statistical theory for reconstructing length-dependent somatic repeat expansion rates ($\lambda_k > 0$) and neuronal death hazards ($\mu_k \ge 0$) in pure birth-with-killing continuous-time Markov chains (CTMCs) from cross-sectional post-mortem snapshots $(k_0, T)$ comprising conditioned survivor repeat distributions $p_{k_0,T}(k)$ and surviving cell fractions $S_{k_0}(T)$:

1. **Single-Snapshot Dichotomy (Theorem 1):** From one full snapshot $(p_{k_0,T}, S_{k_0}(T))$, non-explosive kinetics are uniquely identifiable if and only if $S_{k_0}(T) = 1$ ($\mu_k \equiv 0$). Whenever $S_{k_0}(T) < 1$, a universal 1-parameter continuous family of distinct non-explosive models matches $(p_{k_0,T}, S_{k_0}(T))$ identically.
2. **Two-Age Global Uniqueness & Exact Shift Gauge (Theorem 2):** Observing any single inherited allele $k_0$ at two distinct donor ages $0 < T_1 < T_2$ uniquely identifies all expansion rates $(\lambda_k)_{k \ge k_0}$ and all relative death hazards $(\mu_k - \mu_{k_0})_{k \ge k_0}$ from conditioned histograms alone (zero survival counts). Adding any single absolute survival fraction $S_{k_1}(T_3)$ renders the forward map globally injective across all models (including confluent $\gamma_i = \gamma_j$ and $\mu_k = 0$) via a constructive 1D-bisection inversion algorithm.
3. **Multi-Allele Classification & The Huntington's Cohort Paradox (Theorem 3 & Corollary 3.1):** A 2-snapshot full-observation design $\{(k_0, T_1), (k_1, T_2)\}$ ($k_0 \le k_1$) is globally injective on non-explosive models **if and only if** $(k_1 = k_0 \text{ with } T_1 \neq T_2)$ or $(k_1 = k_0 + 1 \text{ with } T_1 \le T_2)$. Every clinical autopsy cohort with increasing inherited alleles $a_1 < \dots < a_r$ and strictly decreasing ages of death $T_1 > \dots > T_r > 0$ fails global injectivity, admitting explicit non-explosive aliases matching both $p_{a_j, T_j}$ and $S_{a_j}(T_j)$ across all $r$ cohorts.
4. **Residence-Time Conditioning & Loewner Data Processing Inequality (Theorems 4–5):** The two-age forward map is block lower-triangular with exact $2 \times 2$ log-Jacobian determinant $-\Delta m_k = -(m_k(T_2) - m_k(T_1)) < 0$. In the accelerating-expansion / threshold-toxicity regime, $\Delta m_k = O(\gamma_k^{-2})$ collapses to $5.7$ hours at $k = 150$ CAG on a calibrated Handsaker-2025 striatal MSN model, inflating single-repeat local snapshot sample complexity by $\sim 9\times 10^6\text{–}1.7\times 10^7\times$ over continuous-time longitudinal path bounds.

---

## Directory Layout & Local Reproduction

```text
huntington-somatic-cag-kinetics/
├── README.md                  # This overview and citation guide
├── lean/
│   ├── HuntingtonCAG.lean     # 5,360-line Lean 4 + Mathlib v4.33.1 formalization (36 theorems)
│   ├── README.md              # Theorem-by-theorem index with line numbers
│   ├── lakefile.toml          # Lake build configuration
│   └── lean-toolchain         # leanprover/lean4:v4.33.1
└── analytical/
    ├── PROOF.md               # Complete self-contained analytical monograph
    └── verify_proof.py        # 60–100-digit mpmath symbolic & numerical verification suite
```

```bash
# 1. Machine-checked Lean 4 verification (0 sorry, standard axioms only)
cd lean
lake exe cache get
lake build

# 2. 60–100-digit mpmath analytical & numerical verification suite
cd ../analytical
python3 verify_proof.py
```

---

## Citation

If you use the proofs, Lean 4 formalization, or verification code in this directory, please cite the Zenodo preprint:

```bibtex
@misc{orakwue_2026_24708716,
  author       = {Orakwue, Chimdindu Denalex},
  title        = {Joint Identifiability, Aliasing, and Statistical
                  Conditioning of Accelerating Somatic CAG Expansion
                  and Threshold Neuronal Loss from Cross-Sectional
                  Snapshots},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0},
  doi          = {10.5281/zenodo.24708716},
  url          = {https://doi.org/10.5281/zenodo.24708716}
}
```
