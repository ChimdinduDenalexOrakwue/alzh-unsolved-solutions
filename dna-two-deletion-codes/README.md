# `dna-two-deletion-codes`: Machine-Checkable Semidefinite Upper Bounds & Constructive Records for DNA Two-Deletion-Correcting Codes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24711885.svg)](https://doi.org/10.5281/zenodo.24711885)

- **Preprint (Version 2.0, 20 pp, PDF + LaTeX source & ancillary verification bundle):** [`https://doi.org/10.5281/zenodo.24711885`](https://doi.org/10.5281/zenodo.24711885) ([Zenodo Record 24711885](https://zenodo.org/records/24711885))
- **Replayable Binary Certificate Archive (all 129 Case-B `float64` dual factors + Case-A / $n=7$ `.npz` + SHA-256 manifest):** [GitHub Release `v0.2.0-comb-certificates`](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/v0.2.0-comb-certificates)
- **Target Problem:** [`alzh.ai/unsolved/dna-two-deletion-codes`](https://alzh.ai/unsolved/dna-two-deletion-codes)
- **Complete Quantitative & Proof Report:** [`RESULTS.md`](./RESULTS.md)
- **Companion Combinatorial Preprint Directory:** [`uhs-universal-hitting-sets/`](../uhs-universal-hitting-sets/)

---

## Overview

This directory contains independently replayable semidefinite upper bounds (with conservative IEEE-754 Higham forward-error roundoff envelopes) and verified constructive codebooks for quaternary two-deletion-correcting codes $D_4(n, 2)$ over $\Sigma_4 = \{A, C, G, T\}$ ($n = 5, 6, 7, 8, 9, 10$):

1. **Theorem 1 ($D_4(6, 2) \le 30$, narrowing `[28, 31]` $\to$ `[28, 30]`):** Exhaustive $2^{12} = 4{,}096$ branching over the 12-vertex $S_4 \times C_2$-invariant independent set $O_1 = \{a^3 b^3 : a \neq b\}$ on the lossless core graph $G_6^{\text{core}}$ ($|V| = 3{,}216$):
   - **Case A ($m \in \{0, 1, 2, 3\}$, 299 subsets):** 10-block real-orthogonal $S_4 \times C_2$ SDP certificates with $2{,}806$ verified 4-mer clique valid inequalities (`sdp_cert_n6_m{0..3}.npz`, canonicalized in a deterministic BLAS-independent Gram–Schmidt irrep basis) certify $\le 30.96019680 < 31$ with conservative Higham forward-error margin $\delta / \varepsilon_{\mathrm{PD}} \ge 5{,}178\times$ (dimension-scaled residual margin $\ge 27{,}461\times$).
   - **Case B ($m \in \{4, \dots, 12\}$, 3,797 subsets across 129 canonical classes):** All 129 replayable `float64` dual factor matrices (`cert_m*_mask*.npy`, 729 MB raw, archived in [`v0.2.0-comb-certificates`](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/v0.2.0-comb-certificates) as `case_b_129_dual_factors.tar.gz` with `SHA256SUMS.txt`) independently pass **both** conservative forward-error Cholesky–Gershgorin replay ($\delta / \varepsilon_{\mathrm{PD}} \ge 56\times$, dimension-scaled $\ge 724\times$, worst bound $30.95932224 < 31$) **and** zero-shift direct exact Gram-factor replay ($S_{\mathrm{exact}} = F_S F_S^T \succeq 0$, worst bound $30.95932184 < 31$) in `verify_n6_le30.py` (`0/129` failures).
2. **Theorem 2 ($D_4(7, 2) \le 86$, tightening $\le 87 \to \le 86$):** Canonical BLAS-independent 10-block real-orthogonal $S_4 \times C_2$ Schrijver $\vartheta'(G_7^{\text{core}})$ dual certificate on $G_7^{\text{core}}$ ($|V| = 15{,}084$, `sdp_cert_n7_theta.npz`), verified via `verify_n7_le86.py` with full all-entry $S_4 \times C_2$ basis-equivariance checks, matrix-multiplication reconstruction error, and conservative Higham forward-error Cholesky verification ($\delta / \varepsilon_{\mathrm{PD}} = 232\times$, dimension-scaled $1{,}778\times$ on Accelerate / $2{,}890\times$ on OpenBLAS; rigorous upper bound $86.60176600 < 87$, nominal $86.60176509$).
3. **Verified Constructive Codebook Records (`witness_n5.json`–`witness_n10.json`):**
   - $D_4(5, 2) = 12$ (exact), $D_4(6, 2) \ge 28$, $D_4(7, 2) \ge 64$ (minimal 5-mer footprint `628/1,020` via `TWIST4`),
   - **$D_4(8, 2) \ge 162$** (strictly beating prior `160` via `D4_diag2` $\to$ unrestricted `ID` relaxation),
   - **$D_4(9, 2) \ge 436$** (unrestricted hypergraph LP $\le 775.44 \implies D_4(9,2) \le 775$) and **$D_4(10, 2) \ge 1{,}148$** (first verified constructive records).

---

## Directory Layout & Local Verification

```text
dna-two-deletion-codes/
├── README.md                      # This overview and citation guide
├── RESULTS.md                     # Complete proof methodology, tables & solver notes
├── verify_n6_le30.py              # Forward-error Cholesky + Gram-factor verifier for all 133 n=6 certs
├── verify_n7_le86.py              # Forward-error Cholesky + equivariance verifier for D_4(7,2) <= 86
├── prove_n6_le30.cpp              # Self-contained C++20 LAPACK prover & .npy dual-factor exporter (129 classes)
├── sdp_cert_n6_m{0..3}.npz        # Canonical 10-block S_4 x C_2 dual SDP certificates (m = 0..3)
├── sdp_cert_n7_theta.npz          # Canonical 10-block S_4 x C_2 Schrijver theta' certificate (n = 7)
├── proof_n6_m*.json               # Certified residual Schrijver theta' transcripts + forward-error stats
└── witness_n{5..10}.json          # Constructive codebooks verified by alzh.ai/unsolved/verify.py
```

```bash
# 1. Verify all 6 constructive witnesses with the official alzh.ai verifier
curl -fsSL https://alzh.ai/unsolved/verify.py -o verify.py
for n in 5 6 7 8 9 10; do
  python3 verify.py deletion_code witness_n${n}.json
done

# 2. Download all 129 archived Case-B float64 dual factor matrices from Release v0.2.0-comb-certificates
curl -fsSL https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/download/v0.2.0-comb-certificates/case_b_129_dual_factors.tar.gz -o case_b_129_dual_factors.tar.gz
tar -xzf case_b_129_dual_factors.tar.gz

# 3. Full matrix/Cholesky + Gram-factor forward-error replay of Theorem 1: D_4(6, 2) <= 30 (all 133 certs, ~11s)
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 verify_n6_le30.py --case-b-dir case_b_certs --workers 4

# 4. Full forward-error Cholesky + basis-equivariance replay of Theorem 2: D_4(7, 2) <= 86 (~12s)
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 verify_n7_le86.py
```

---

## Citation

If you use these semidefinite certificates, verification scripts, or DNA two-deletion code witnesses, please cite the Zenodo preprint:

```bibtex
@misc{orakwue_2026_24711885,
  author       = {Orakwue, Chimdindu Denalex},
  title        = {Machine-Checkable Dual Bounds and Constructive
                  Records for DNA Two-Deletion Codes and Universal
                  Hitting Sets},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {2.0},
  doi          = {10.5281/zenodo.24711885},
  url          = {https://doi.org/10.5281/zenodo.24711885}
}
```
