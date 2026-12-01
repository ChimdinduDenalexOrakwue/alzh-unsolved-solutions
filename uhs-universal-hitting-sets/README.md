# `uhs-universal-hitting-sets`: Certified Exact Optima, Rational Farkas Dual Lower Bounds & Constructive Records for Universal $k$-mer Hitting Sets

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24711885.svg)](https://doi.org/10.5281/zenodo.24711885)

- **Preprint (18 pp, PDF + LaTeX source & ancillary verification bundle):** [`https://doi.org/10.5281/zenodo.24711885`](https://doi.org/10.5281/zenodo.24711885) ([Zenodo Record 24711885](https://zenodo.org/records/24711885))
- **Target Problem:** [`alzh.ai/unsolved/uhs-universal-hitting-sets`](https://alzh.ai/unsolved/uhs-universal-hitting-sets)
- **Complete Quantitative & Proof Report:** [`RESULTS.md`](./RESULTS.md)
- **Companion Combinatorial Preprint Directory:** [`dna-two-deletion-codes/`](../dna-two-deletion-codes/)

---

## Overview

This directory contains certified exact global optima, exact `fractions.Fraction` Farkas dual lower-bound certificates, and new constructive witness records for Universal $k$-mer Hitting Sets (UHS) in binary and DNA de Bruijn graphs $B(\sigma, k)$:

1. **Certified Exact Global Optima (8 Non-Mykkeltveit MILP Proofs + 4 Infinite Mykkeltveit Families):**
   - **Open $B(2, 8)$ (`|V| = 256`, `Myk = 36`):** Certified `|U*(2, 8, 2)| = 143` (also independently verified with zero symmetry breaking) and `|U*(2, 8, 3)| = 104`.
   - **DNA $B(4, 4)$ (`|V| = 256`, `Myk = 70`):** Certified `|U*(4, 4, 3)| = 130` with zero integrality gap (67-subgraph exact rational Farkas dual `130/1` + pure-binary MILP).
   - **Binary $B(2, 7)$ (`|V| = 128`, `Myk = 20`):** Complete small-$w$ exact spectrum `74, 56, 45, 39, 38` for $w = 2, 3, 4, 5, 6$.
   - **Four Infinite Exact Mykkeltveit Families (`|U*| = M(\sigma, k)`):** `|U*(2, 8, w)| = 36` ($\forall w \ge 32$), `|U*(2, 9, w)| = 60` ($\forall w \ge 44$), `|U*(4, 5, w)| = 208` ($\forall w \ge 37$), and `|U*(4, 6, w)| = 700` ($\forall w \ge 52$).
2. **25 Exact Rational Farkas Dual Lower-Bound Certificates (`certs/cert_*.json`):**
   - Separating irreducible induced-subgraph inequalities $\sum_{v \in H} x_v \ge \tau_w(H)$ yields pure `fractions.Fraction` dual certificates strictly beating both Mykkeltveit and the full Cycle+Walk LP, including `(2, 8, 10) >= 46` (`91/2`), `(2, 8, 15) >= 38`, `(2, 8, 20) >= 37`, `(2, 9, 12) >= 70`, `(2, 9, 16) >= 64`, `(2, 9, 20) >= 62`, `(4, 5, 8) >= 214`, and `(4, 5, 10) >= 214`.
3. **Strict New DNA UHS Records Across All 5 Prior DNA Benchmarks (`-62` $k$-mers Total) + 4 Larger Open Benchmarks:**
   - DNA records: `(4, 5, 8) = 294`, `(4, 5, 10) = 272`, `(4, 5, 12) = 252`, `(4, 5, 20) = 216`, and `(4, 6, 12) = 938` (`-29` vs. prior `967`, `-48` vs. DOCKS `986`).
   - Larger open benchmarks: `(4, 6, 15) = 863`, `(4, 6, 20) = 801`, `(4, 7, 15) = 3,288`, and `(2, 10, 20) = 142`.

---

## Directory Layout & Local Verification

```text
uhs-universal-hitting-sets/
├── README.md                      # This overview and citation guide
├── RESULTS.md                     # Complete formulations, proofs, tables & solver inventory
├── audit_all.py                   # Standalone end-to-end auditor (27 witnesses + 25 rational duals)
├── uhs_exact.py                   # Exact de Bruijn DAG-potential & cumulative-depth MILP solvers
├── uhs_exact_smallw.py            # Pure-binary all-walk + cycle + subgraph-cut exact MILP prover
├── uhs_certify.py                 # Induced-subgraph cut separator & Farkas certificate builder
├── uhs_dual_cert.py               # Exact fractions.Fraction dual verifier + HiGHS subgraph checker
├── uhs_subcut.cpp                 # C++20 bitmask Branch-and-Bound induced-subgraph solver
├── uhs_opt.cpp                    # Multithreaded C++20 necklace-aware SA / Tabu / BnB optimizer
├── uhs_milp_lns.py                # Exact bridge-contracted whole-necklace MILP-LNS polisher
├── witnesses/                     # 27 independently verified witness JSONs (12 exact + 15 open)
└── certs/                         # 25 exact rational Farkas duals + pure-binary proof summaries
```

```bash
# Download official alzh.ai witness verifier and run the complete standalone audit
curl -fsSL https://alzh.ai/unsolved/verify.py -o verify.py
ALZH_VERIFY_PY="$(pwd)/verify.py" python3 audit_all.py
```

---

## Citation

If you use these exact optimality proofs, rational Farkas dual certificates, or Universal Hitting Set witnesses, please cite the Zenodo preprint:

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
