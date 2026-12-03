# DNA Two-Deletion Codes (`dna-two-deletion-codes`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24711884.svg)](https://doi.org/10.5281/zenodo.24711884)
[![Release](https://img.shields.io/badge/release-v0.2.0--comb--certificates-007A5E)](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/v0.2.0-comb-certificates)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](../LICENSE)

## What Problem This Solves (In Plain English)

DNA can pack huge digital libraries into a drop of liquid and keep them safe for millennia. Yet writing and reading DNA often drops letters (`A`, `C`, `G`, `T`) by mistake. When two letters vanish, every letter after them shifts left and breaks standard error codes.

A **two-deletion DNA code** fixes this by picking a safe set of strands (a codebook). No two strands in the set can match after losing any two letters. Finding the largest codebook of length `n` — written `D₄(n, 2)` — is a classic open math puzzle.

This folder provides **checkable math proofs** that shrink the best known upper limits for `n = 6` and `n = 7`. It also includes new verified codebooks for lengths `5` through `10`.

---

## Key Verified Results

| Length `n` | Proven Upper Limit | Verified Codebook Size | Notes & Artifacts |
|---:|---|---|---|
| `n = 5` | `12` (exact) | **`12`** | [`witness_n5.json`](./witness_n5.json) |
| `n = 6` | **`D₄(6, 2) ≤ 30`** *(narrowed `[28, 31] → [28, 30]`)* | **`28`** | **`133/133` SDP proofs** (`4` Case-A + `129` Case-B; worst bound `30.9602 < 31`; [`verify_n6_le30.py`](./verify_n6_le30.py)) |
| `n = 7` | **`D₄(7, 2) ≤ 86`** *(tightened `≤ 87 → ≤ 86`)* | **`64`** | Canonical 10-block SDP proof (`86.6018 < 87`; [`sdp_cert_n7_theta.npz`](./sdp_cert_n7_theta.npz), [`verify_n7_le86.py`](./verify_n7_le86.py)) |
| `n = 8` | — | **`≥ 162`** *(new record, beating `160`)* | [`witness_n8.json`](./witness_n8.json) |
| `n = 9` | `≤ 775` *(LP `775.44`)* | **`≥ 436`** *(new record)* | [`witness_n9.json`](./witness_n9.json) |
| `n = 10` | — | **`≥ 1,148`** *(new record)* | [`witness_n10.json`](./witness_n10.json) |

---

## Verify Everything Locally

Run these commands from `dna-two-deletion-codes/`:

```bash
# 1. Verify all 6 constructive codebooks (n = 5..10) with the official alzh.ai verifier
curl -fsSL https://alzh.ai/unsolved/verify.py -o verify.py
for n in 5 6 7 8 9 10; do
  python3 verify.py deletion_code witness_n${n}.json
done

# 2. Download all 129 archived Case-B float64 dual factor matrices from Release v0.2.0-comb-certificates
curl -fsSL https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/download/v0.2.0-comb-certificates/case_b_129_dual_factors.tar.gz -o case_b_129_dual_factors.tar.gz
tar -xzf case_b_129_dual_factors.tar.gz

# 3. Replay Theorem 1: D_4(6, 2) <= 30 across all 133/133 SDP certificates (~11s)
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 verify_n6_le30.py --case-b-dir case_b_certs --workers 4

# 4. Replay Theorem 2: D_4(7, 2) <= 86 with Cholesky & basis-equivariance checks (~12s)
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 verify_n7_le86.py
```

---

## Technical Details & Citation

<details>
<summary><strong>Proof Structure, Forward-Error Margins &amp; Directory Map</strong></summary>

- **Preprint (Concept DOI — Always Latest):** [`https://doi.org/10.5281/zenodo.24711884`](https://doi.org/10.5281/zenodo.24711884).
- **Certificate Archive Release:** [GitHub Release `v0.2.0-comb-certificates`](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/v0.2.0-comb-certificates).
- **Companion UHS Folder & Full Report:** [`../uhs-universal-hitting-sets/`](../uhs-universal-hitting-sets/) · [`RESULTS.md`](./RESULTS.md) · [`alzh.ai/unsolved/dna-two-deletion-codes`](https://alzh.ai/unsolved/dna-two-deletion-codes).

**How Theorem 1 (`D₄(6, 2) ≤ 30`) works:** First, we trim the conflict graph cleanly from `4,096` to `3,216` core nodes. Next, we branch over all `2¹² = 4,096` subsets of the 12-node orbit `O₁ = {a³b³ : a ≠ b}`. Case A (`m ≤ 3`, 299 subsets) uses four 10-block `S₄ × C₂` SDP proofs with `2,806` 4-mer cuts (`≤ 30.96019680 < 31`; Higham margin `≥ 5,178×`). Case B (`m ≥ 4`, 129 orbit classes) uses `129` saved `float64` factor matrices. Every Case-B matrix passes both Cholesky–Gershgorin replay (`≥ 56×` margin; worst bound `30.95932224`) and exact Gram-factor replay (`30.95932184`).

**How Theorem 2 (`D₄(7, 2) ≤ 86`) works:** On the `15,084`-node core graph, one canonical 10-block `S₄ × C₂` Schrijver `ϑ'` proof passes full equivariance and Higham Cholesky checks (`δ / ε_PD = 232×`; dimension-scaled `1,778×` on Accelerate and `2,890×` on OpenBLAS). That certifies `86.60176600 < 87`.

```text
dna-two-deletion-codes/
├── README.md                      # Plain-English overview & replay commands
├── RESULTS.md                     # Full proof tables & solver notes
├── verify_n6_le30.py              # Forward-error Cholesky + Gram verifier for all 133/133 n=6 certs
├── verify_n7_le86.py              # Forward-error Cholesky + equivariance verifier for D_4(7,2) <= 86
├── prove_n6_le30.cpp              # C++20 LAPACK prover & Case-B dual-factor exporter (129 classes)
├── sdp_cert_n6_m{0..3}.npz        # Canonical 10-block S_4 x C_2 SDP certificates (m = 0..3)
├── sdp_cert_n7_theta.npz          # Canonical 10-block S_4 x C_2 Schrijver theta' certificate (n = 7)
├── proof_n6_m*.json               # Case-B transcripts & forward-error stats
└── witness_n{5..10}.json          # Verified constructive codebooks (n = 5..10)
```

</details>

<details>
<summary><strong>BibTeX Citation (Concept DOI)</strong></summary>

```bibtex
@misc{orakwue_2026_combinatorial,
  author       = {Orakwue, Chimdindu Denalex},
  title        = {Machine-Checkable Dual Bounds and Constructive
                  Records for DNA Two-Deletion Codes and Universal
                  Hitting Sets},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24711884},
  url          = {https://doi.org/10.5281/zenodo.24711884}
}
```

</details>

**Author:** Chimdindu Denalex Orakwue ([ORCID: 0009-0003-9851-042X](https://orcid.org/0009-0003-9851-042X)) · **License:** [MIT License](../LICENSE).
