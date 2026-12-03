# Universal Hitting Sets (`uhs-universal-hitting-sets`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24711884.svg)](https://doi.org/10.5281/zenodo.24711884)
[![Release](https://img.shields.io/badge/release-v0.2.0--comb--certificates-007A5E)](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/v0.2.0-comb-certificates)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](../LICENSE)

## What Problem This Solves (In Plain English)

Modern DNA search engines scan genomes billions of letters long. To stay fast, they index DNA using small sets of short anchor words (`k`-mers) called **Universal Hitting Sets (UHS)**. Think of an anchor set like highway exit signs. Every DNA stretch of a chosen window length must pass at least one anchor word.

A smaller anchor set means smaller genome indexes and faster searches. Finding the smallest possible set is a hard math puzzle on de Bruijn graphs `B(σ, k)`. Fast heuristic search can build good marker sets, yet heuristics alone can never prove that no smaller set exists.

This folder pairs fast search with **computer-checkable mathematical proofs**. We prove **10 exact optimal marker sets**, **6 infinite exact families**, and **26 exact rational lower bounds**, while setting new size records on all 5 standard DNA benchmarks. All **18** bundled preprint certificates pass **`244/244` verified checks (`229` HiGHS MILPs + `15` exact graph checks)** using a single standalone script.

---

## Key Verified Results

| Category | Verified Headline Results | Primary Artifacts |
|---|---|---|
| **10 Exact Optimal Marker Sets** *(no symmetry breaking)* | DNA `B(4, 4)`: **`|U*(4,4,2)| = 159`**, **`|U*(4,4,3)| = 130`** (zero gap). Binary `B(2, 9)`: **`|U*(2,9,2)| = 286`**. Binary `B(2, 8)`: **`143`** (`w=2`), **`104`** (`w=3`). Binary `B(2, 7)`: complete small-`w` spectrum **`74, 56, 45, 39, 38`** (`w = 2..6`). | [`witnesses/`](./witnesses/), [`replay_w2_exact_milp.py`](./replay_w2_exact_milp.py) |
| **6 Infinite Exact Mykkeltveit Families** | Exact optimum `M(σ, k)` for all large windows: `B(2,8) = 36` (`w≥32`), `B(2,9) = 60` (`w≥44`), `B(2,10) = 108` (`w≥56`), `B(4,5) = 208` (`w≥37`), `B(4,6) = 700` (`w≥52`), and `B(4,7) = 2,344` (`w≥101`, 16,384 nodes). | [`witnesses/`](./witnesses/), [`RESULTS.md`](./RESULTS.md) |
| **26 Exact Rational Farkas Dual Proofs** | Pure `fractions.Fraction` lower bounds (`24` beating Mykkeltveit, `23` beating both Mykkeltveit and full Cycle+Walk LP), including `(2,8,10) ≥ 46`, `(2,9,12) ≥ 70`, `(2,9,2) ≥ 285`, `(4,4,2) ≥ 156` (`⌈6239/40⌉`), `(4,5,8) ≥ 214`, `(4,5,10) ≥ 214`. | [`certs/`](./certs/), [`uhs_dual_cert.py`](./uhs_dual_cert.py) |
| **All 5 Standard DNA Records** | **`-65` markers vs. prior SA** (`-118` vs. DOCKS): `(4,5,8) = 294`, `(4,5,10) = 271`, `(4,5,12) = 251`, `(4,5,20) = 216`, **`(4,6,12) = 937`** (`-30` vs. SA `967`, `-49` vs. DOCKS `986`). | [`new_certificates/`](./new_certificates/), [`witnesses/`](./witnesses/) |
| **4 Larger Open Records** | `(4,6,15) = 859`, `(4,6,20) = 795`, **`(4,7,15) = 3,210`** (`-86` vs. Mykkeltveit-DOCKS `3,296`), and `(2,10,20) = 142`. | [`new_certificates/`](./new_certificates/), [`witnesses/`](./witnesses/) |

---

## Verify Everything Locally

Run these commands from `uhs-universal-hitting-sets/`:

```bash
# 1. Verify all 18 bundled preprint certificates (6 DNA codebooks, 10 UHS witnesses, 2 Farkas duals)
#    Runs 244/244 verified checks: 229 HiGHS MILPs + 15 exact graph checks
python3 verify_preprint_certificates.py all

# 2. Download the official alzh.ai verifier and run the full 31-witness + 26-dual audit
curl -fsSL https://alzh.ai/unsolved/verify.py -o verify.py
ALZH_VERIFY_PY="$(pwd)/verify.py" python3 audit_all.py

# 3. Replay exact Stage-1 odd-cycle LP + Stage-2 HiGHS MILP proofs for |U*(4,4,2)| = 159 and |U*(2,9,2)| = 286 (~90s)
python3 replay_w2_exact_milp.py
```

---

## Technical Details & Citation

<details>
<summary><strong>Directory Layout, Proof Methods &amp; Links</strong></summary>

- **Preprint (Concept DOI — Always Latest):** [`https://doi.org/10.5281/zenodo.24711884`](https://doi.org/10.5281/zenodo.24711884).
- **Certificate Release:** [GitHub Release `v0.2.0-comb-certificates`](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/v0.2.0-comb-certificates).
- **Companion DNA Code Folder:** [`../dna-two-deletion-codes/`](../dna-two-deletion-codes/).
- **Target Problem & Full Tables:** [`alzh.ai/unsolved/uhs-universal-hitting-sets`](https://alzh.ai/unsolved/uhs-universal-hitting-sets) · [`RESULTS.md`](./RESULTS.md).

Our lower bounds separate irreducible induced-subgraph cuts (`Σ x_v ≥ τ_w(H)`) and exact `w = 2` odd-cycle cuts on the loopless undirected de Bruijn graph `G_undir°(σ, k)`. Our single-sided DAG-potential MILP tightens cycle LP bounds by the exact factor `2(w − 1)/w` over symmetric big-M formulations. Every Farkas dual verifies in exact rational arithmetic (`fractions.Fraction`) with HiGHS MILP support-cut checks enabled by default.

```text
uhs-universal-hitting-sets/
├── README.md                       # Plain-English overview & replay commands
├── RESULTS.md                      # Complete tables, proofs & solver notes
├── verify_preprint_certificates.py # Fail-closed verifier for all 18 bundled certificates (244/244 checks)
├── audit_all.py                    # End-to-end auditor (31 witnesses + 26 rational duals)
├── replay_w2_exact_milp.py         # Standalone exact MILP replay for |U*(4,4,2)|=159 & |U*(2,9,2)|=286
├── new_certificates/               # 18 bundled preprint certificates (6 DNA, 10 UHS, 2 Farkas duals)
├── uhs_exact.py / uhs_exact_smallw.py # Exact DAG-potential & walk-polytope MILP provers
├── uhs_certify.py / uhs_dual_cert.py  # Cut separator & exact rational Farkas certifier
├── uhs_subcut.cpp / uhs_opt.cpp    # C++20 subgraph solver & necklace-aware local search
├── uhs_milp_lns.py                 # Whole-necklace MILP Large Neighborhood Search polisher
├── witnesses/                      # 31 verified UHS witness JSONs (16 exact + 15 open)
└── certs/                          # 26 exact rational Farkas duals + proof summaries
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
