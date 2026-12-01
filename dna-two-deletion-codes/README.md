# `dna-two-deletion-codes`: Machine-Certifiable Semidefinite Upper Bounds & Constructive Records for DNA Two-Deletion-Correcting Codes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24711885.svg)](https://doi.org/10.5281/zenodo.24711885)

- **Preprint (18 pp, PDF + LaTeX source & ancillary verification bundle):** [`https://doi.org/10.5281/zenodo.24711885`](https://doi.org/10.5281/zenodo.24711885) ([Zenodo Record 24711885](https://zenodo.org/records/24711885))
- **Target Problem:** [`alzh.ai/unsolved/dna-two-deletion-codes`](https://alzh.ai/unsolved/dna-two-deletion-codes)
- **Complete Quantitative & Proof Report:** [`RESULTS.md`](./RESULTS.md)
- **Companion Combinatorial Preprint Directory:** [`uhs-universal-hitting-sets/`](../uhs-universal-hitting-sets/)

---

## Overview

This directory contains zero-trust machine-certifiable semidefinite upper bounds and independently verified constructive codebooks for quaternary two-deletion-correcting codes $D_4(n, 2)$ over $\Sigma_4 = \{A, C, G, T\}$ ($n = 5, 6, 7, 8, 9, 10$):

1. **Theorem 1 ($D_4(6, 2) \le 30$, narrowing `[28, 31]` $\to$ `[28, 30]`):** Exhaustive $2^{12} = 4{,}096$ branching over the 12-vertex $S_4 \times C_2$-invariant independent set $O_1 = \{a^3 b^3 : a \neq b\}$ on the lossless core graph $G_6^{\text{core}}$ ($|V| = 3{,}216$). For $m = |C_{\text{core}} \cap O_1| \in \{0, 1, 2, 3\}$ ($299$ subsets), 10-block real-orthogonal $S_4 \times C_2$ SDP certificates with $2{,}806$ verified 4-mer clique valid inequalities (`sdp_cert_n6_m{0..3}.npz`) certify $\le 30.96019680 < 31$. For $m \in \{4, \dots, 12\}$ ($3{,}797$ subsets across $129$ canonical $S_4 \times C_2$ classes), exact residual Schrijver $\vartheta'(H_S)$ Cholesky + Gershgorin certificates (`proof_n6_m*.json`, `prove_n6_le30.cpp`) certify $\le 30.95932224 < 31$.
2. **Theorem 2 ($D_4(7, 2) \le 86$, tightening $\le 87 \to \le 86$):** Exact 10-block real-orthogonal $S_4 \times C_2$ Schrijver $\vartheta'(G_7^{\text{core}})$ dual certificate on the lossless core graph $G_7^{\text{core}}$ ($|V| = 15{,}084$, `sdp_cert_n7_theta.npz`), certified via `float64` Cholesky + Gershgorin PD verification (`verify_n7_le86.py`) at $86.60176509 < 87$.
3. **Verified Constructive Codebook Records (`witness_n5.json`–`witness_n10.json`):**
   - $D_4(5, 2) = 12$ (exact), $D_4(6, 2) \ge 28$, $D_4(7, 2) \ge 64$ (minimal 5-mer footprint `628/1,020` via `TWIST4`),
   - **$D_4(8, 2) \ge 162$** (strictly beating prior `160` via `D4_diag2` $\to$ unrestricted `ID` relaxation),
   - **$D_4(9, 2) \ge 436$** and **$D_4(10, 2) \ge 1{,}148$** (first verified constructive records).

---

## Directory Layout & Local Verification

```text
dna-two-deletion-codes/
├── README.md                      # This overview and citation guide
├── RESULTS.md                     # Complete proof methodology, tables & solver notes
├── verify_n6_le30.py              # Zero-trust Cholesky + Gershgorin verifier for D_4(6,2) <= 30
├── verify_n7_le86.py              # Zero-trust Cholesky + Gershgorin verifier for D_4(7,2) <= 86
├── prove_n6_le30.cpp              # Self-contained C++20 LAPACK prover for all 129 m>=4 classes
├── sdp_cert_n6_m{0..3}.npz        # 10-block S_4 x C_2 dual SDP certificates (m = 0..3)
├── sdp_cert_n7_theta.npz          # 10-block S_4 x C_2 Schrijver theta' certificate (n = 7)
├── proof_n6_m*.json               # Certified residual Schrijver theta' transcripts (m = 4..12)
└── witness_n{5..10}.json          # Constructive codebooks verified by alzh.ai/unsolved/verify.py
```

```bash
# 1. Verify all 6 constructive witnesses with the official alzh.ai verifier
curl -fsSL https://alzh.ai/unsolved/verify.py -o verify.py
for n in 5 6 7 8 9 10; do
  python3 verify.py deletion_code witness_n${n}.json
done

# 2. Zero-trust verification of Theorem 1: D_4(6, 2) <= 30 (~5s)
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 verify_n6_le30.py

# 3. Zero-trust verification of Theorem 2: D_4(7, 2) <= 86 (~7.5s)
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 verify_n7_le86.py
```

---

## Citation

If you use these semidefinite certificates, verification scripts, or DNA two-deletion code witnesses, please cite the Zenodo preprint:

```bibtex
@misc{orakwue_2026_24711885,
  author       = {Orakwue, Chimdindu Denalex},
  title        = {Machine-Certifiable Dual Bounds and Constructive
                  Records for DNA Two-Deletion Codes and Universal
                  Hitting Sets},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0},
  doi          = {10.5281/zenodo.24711885},
  url          = {https://doi.org/10.5281/zenodo.24711885}
}
```
