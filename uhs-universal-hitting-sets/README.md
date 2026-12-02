# `uhs-universal-hitting-sets`: Certified Exact Optima, Rational Farkas Dual Lower Bounds & Constructive Records for Universal $k$-mer Hitting Sets

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24711885.svg)](https://doi.org/10.5281/zenodo.24711885)

- **Preprint (Version 2.0, 20 pp, PDF + LaTeX source & ancillary verification bundle):** [`https://doi.org/10.5281/zenodo.24711885`](https://doi.org/10.5281/zenodo.24711885) ([Zenodo Record 24711885](https://zenodo.org/records/24711885))
- **Versioned Certificate & Replay Script Release:** [GitHub Release `v0.2.0-comb-certificates`](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/v0.2.0-comb-certificates)
- **Target Problem:** [`alzh.ai/unsolved/uhs-universal-hitting-sets`](https://alzh.ai/unsolved/uhs-universal-hitting-sets)
- **Complete Quantitative & Proof Report:** [`RESULTS.md`](./RESULTS.md)
- **Companion Combinatorial Preprint Directory:** [`dna-two-deletion-codes/`](../dna-two-deletion-codes/)

---

## Overview

This directory contains certified exact global optima, exact `fractions.Fraction` Farkas dual lower-bound certificates, standalone exact MILP replay drivers, and new constructive witness records for Universal $k$-mer Hitting Sets (UHS) in binary and DNA de Bruijn graphs $B(\sigma, k)$:

1. **Certified Exact Global Optima (10 Non-Mykkeltveit Exact Optima Without Symmetry Breaking + 6 Infinite Mykkeltveit Families):**
   - **DNA $B(4, 4)$ (`|V| = 256`, `Myk = 70`):** Certified **`|U*(4, 4, 2)| = 159`** (Stage-1 odd-cycle LP $130.00 \to 156.00$ across 44 rounds, archived exact Farkas dual $\lceil 6239/40 \rceil = 156$, Stage-2 exact HiGHS MILP without symmetry breaking closing to $159$; replayable via `replay_w2_exact_milp.py`) and **`|U*(4, 4, 3)| = 130`** with zero integrality gap (67-subgraph exact rational Farkas dual `130/1`).
   - **Open Binary $B(2, 9)$ (`|V| = 512`, `Myk = 60`):** Certified **`|U*(2, 9, 2)| = 286`** (Stage-1 odd-cycle LP $257.00 \to 284.75$ at the 50-round cap / $285.00$ post-cut, exact Farkas dual `285/1`, Stage-2 exact HiGHS MILP without symmetry breaking closing to $286$; replayable via `replay_w2_exact_milp.py`).
   - **Open Binary $B(2, 8)$ (`|V| = 256`, `Myk = 36`):** Certified **`|U*(2, 8, 2)| = 143`** and **`|U*(2, 8, 3)| = 104`** (both verified without symmetry breaking).
   - **Binary $B(2, 7)$ (`|V| = 128`, `Myk = 20`):** Complete small-$w$ exact spectrum `74, 56, 45, 39, 38` for $w = 2, 3, 4, 5, 6$ (with zero-gap Farkas dual `38/1` at $w = 6$).
   - **Six Infinite Exact Mykkeltveit Families (`|U*| = M(\sigma, k)`):** `|U*(2, 8, w)| = 36` ($\forall w \ge 32$), `|U*(2, 9, w)| = 60` ($\forall w \ge 44$), `|U*(2, 10, w)| = 108` ($\forall w \ge 56$), `|U*(4, 5, w)| = 208` ($\forall w \ge 37$), `|U*(4, 6, w)| = 700` ($\forall w \ge 52$), and `|U*(4, 7, w)| = 2{,}344` ($\forall w \ge 101$ on 16,384 vertices).
2. **26 Exact Rational Farkas Dual Lower-Bound Certificates (`certs/cert_*.json`):**
   - Separating irreducible induced-subgraph inequalities $\sum_{v \in H} x_v \ge \tau_w(H)$ and exact $w=2$ odd-cycle inequalities on the induced non-looped undirected graph $G_{\mathrm{undir}}^{\circ}(\sigma, k)$ yields pure `fractions.Fraction` dual certificates strictly beating both Mykkeltveit and the full Cycle+Walk LP, including `(2, 8, 10) >= 46` (`91/2`), `(2, 8, 15) >= 38`, `(2, 8, 20) >= 37`, `(2, 9, 2) >= 285` (`285/1`), `(2, 9, 12) >= 70`, `(2, 9, 16) >= 64`, `(2, 9, 20) >= 62`, `(4, 4, 2) >= 156` (`6239/40`), `(4, 5, 8) >= 214`, and `(4, 5, 10) >= 214`.
3. **Strict New DNA UHS Records Across All 5 Standard DNA Benchmarks (`-65` $k$-mers vs. prior SA, `-118` vs. DOCKS) + 4 Larger Open Benchmarks:**
   - Standard DNA records: `(4, 5, 8) = 294`, `(4, 5, 10) = 271`, `(4, 5, 12) = 251`, `(4, 5, 20) = 216`, and `(4, 6, 12) = 937` (`-30` vs. prior SA `967`, `-49` vs. DOCKS `986`).
   - Larger open benchmarks: `(4, 6, 15) = 859`, `(4, 6, 20) = 795`, `(4, 7, 15) = 3,210` (`-86` vs. Mykkeltveit-DOCKS `3,296`), and `(2, 10, 20) = 142`.

---

## Directory Layout & Local Verification

```text
uhs-universal-hitting-sets/
├── README.md                      # This overview and citation guide
├── RESULTS.md                     # Complete formulations, proofs, tables & solver inventory
├── audit_all.py                   # Standalone end-to-end auditor (31 witnesses + 26 rational duals)
├── verify_preprint_certificates.py # Fail-closed standalone verifier for all 18 bundled preprint certificates (244/244 support cuts)
├── replay_w2_exact_milp.py        # Standalone Stage-1 odd-cycle LP + Stage-2 HiGHS MILP replay ((4,4,2)=159, (2,9,2)=286)
├── new_certificates/              # 18 bundled preprint certificates (6 DNA codebooks, 10 UHS witnesses, 2 Farkas duals)
├── uhs_exact.py                   # Exact de Bruijn DAG-potential & cumulative-depth MILP solvers
├── uhs_exact_smallw.py            # Pure-binary all-walk + cycle + subgraph-cut exact MILP prover
├── uhs_certify.py                 # Induced-subgraph cut separator & Farkas certificate builder
├── uhs_dual_cert.py               # Exact fractions.Fraction dual verifier + HiGHS subgraph checker
├── uhs_subcut.cpp                 # C++20 bitmask Branch-and-Bound induced-subgraph solver
├── uhs_opt.cpp                    # Multithreaded C++20 necklace-aware SA / Tabu / BnB optimizer
├── uhs_milp_lns.py                # Exact bridge-contracted whole-necklace MILP-LNS polisher
├── witnesses/                     # 31 independently verified witness JSONs (16 exact + 15 open)
└── certs/                         # 26 exact rational Farkas duals + pure-binary proof summaries
```

```bash
# 1. Verify all 18 bundled preprint certificates (6 DNA codebooks, 10 UHS witnesses, 2 Farkas duals = 244/244 support cuts: 229 HiGHS MILPs + 15 exact graph checks)
python3 verify_preprint_certificates.py all

# 2. Download official alzh.ai witness verifier and run the complete standalone audit (31 witnesses + 26 duals)
curl -fsSL https://alzh.ai/unsolved/verify.py -o verify.py
ALZH_VERIFY_PY="$(pwd)/verify.py" python3 audit_all.py

# 3. Replay the exact Stage-1 odd-cycle LP + Stage-2 HiGHS MILP solves for |U*(4,4,2)| = 159 and |U*(2,9,2)| = 286 (~90s)
python3 replay_w2_exact_milp.py
```

---

## Citation

If you use these exact optimality proofs, rational Farkas dual certificates, or Universal Hitting Set witnesses, please cite the Zenodo preprint:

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
