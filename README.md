# Open Problems in Neurodegeneration & Combinatorial Biology (`alzh.ai/unsolved`)

[![DOI: Combinatorial Certificates](https://zenodo.org/badge/DOI/10.5281/zenodo.24711884.svg)](https://doi.org/10.5281/zenodo.24711884)
[![DOI: Huntington's Kinetics](https://zenodo.org/badge/DOI/10.5281/zenodo.24708715.svg)](https://doi.org/10.5281/zenodo.24708715)
[![DOI: ThermoIDP](https://zenodo.org/badge/DOI/10.5281/zenodo.24708774.svg)](https://doi.org/10.5281/zenodo.24708774)
[![DOI: BBB Kp,uu](https://zenodo.org/badge/DOI/10.5281/zenodo.25245313.svg)](https://doi.org/10.5281/zenodo.25245313)
[![CI](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/actions/workflows/verify.yml/badge.svg)](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--9851--042X-A6CE39.svg)](https://orcid.org/0009-0003-9851-042X)

## The Open Problems in Plain English

Hard questions in brain disease, drug delivery, and DNA storage share one trait. They sit where messy biology meets strict math. This repo holds **five self-contained, checkable solutions** to open problems from [`alzh.ai/unsolved`](https://alzh.ai/unsolved). Every theorem, math bound, and lab test ships with a script you can run from scratch.

### 1. DNA Error-Correcting Codes & Genome Indexing

Folders: [`dna-two-deletion-codes/`](./dna-two-deletion-codes/) · [`uhs-universal-hitting-sets/`](./uhs-universal-hitting-sets/) · Explorer: **[combinatorial-certificates.pages.dev](https://combinatorial-certificates.pages.dev)** · DOI: [`10.5281/zenodo.24711884`](https://doi.org/10.5281/zenodo.24711884).

- **DNA codes that survive dropped letters:** DNA can store dense files for ages, yet lab machines often drop letters by mistake. Losing two letters shifts the whole strand out of sync. A two-deletion code picks DNA words so no two words ever clash after losing up to two letters.
- **Tiny genome search anchors:** DNA search tools index long strands using small marker sets called **universal hitting sets (UHS)**. Every long DNA stretch must touch at least one short marker from the set. Smaller sets cut search time and memory.
- **Computer-checked math proofs:** For DNA codes, we proved **`D₄(6, 2) ≤ 30`** (`133/133` SDP proofs) and **`D₄(7, 2) ≤ 86`**, plus new codebooks (`D₄(8, 2) ≥ 162`, `D₄(9, 2) ≥ 436`, `D₄(10, 2) ≥ 1,148`). For UHS, we proved **10 exact optimal sets**, **6 infinite exact families**, **26 exact rational bounds**, and new records on all 5 DNA benchmarks (`-65` markers vs. prior SA). All **18** preprint proof files pass **`244/244`** checks.

### 2. Huntington's Disease Somatic DNA Kinetics (Lean 4 Proofs)

Folder: [`huntington-somatic-cag-kinetics/`](./huntington-somatic-cag-kinetics/) · Explorer: **[huntington-kinetics.pages.dev](https://huntington-kinetics.pages.dev)** · DOI: [`10.5281/zenodo.24708715`](https://doi.org/10.5281/zenodo.24708715).

- **The autopsy blind spot ("Huntington's Cohort Paradox"):** Huntington's disease stems from a repeating three-letter DNA stutter (`CAG`) that grows inside brain cells until cells cross ~150 repeats and die. Because human brain tissue is sampled once at autopsy, our math proves that different mixes of repeat growth speed and cell death rate produce the **exact same autopsy snapshots**.
- **Sample-size wall above 150 repeats:** We prove the exact design that breaks the blind spot: sample one repeat length at two ages plus one survival count. Even then, cells speed past 150 repeats so fast that the signal gap shrinks to **5.7 hours**, needing roughly **10 million times more cells** than live tracking.
- **Machine-checked in Lean 4 (v2 + v3):** Our Lean 4 (`v4.33.1`) suite checks **85 active theorems** (**83** full + **2** scope-caveated v3 algebraic lemmas, with deprecated compatibility aliases kept) and **109 lemmas** (`11,081` lines across 5 files, `0 sorry`, standard axioms only). It covers pure birth-with-killing (`36` untouched v2 theorems) plus contractions, optimal design, and general-dimension Fisher bounds (`49` v3 theorems). Numerical scripts use **simulated cohorts (no new patient data)**.

### 3. Companion Biophysical Benchmarks

- **Disordered Protein Plaques ([`idp-ensemble-nucleation/`](./idp-ensemble-nucleation/), [thermoidp.com](https://thermoidp.com), DOI [`10.5281/zenodo.24708774`](https://doi.org/10.5281/zenodo.24708774)):** Alzheimer's amyloid-β, Parkinson's α-synuclein, and ALS TDP-43 stay loose in water yet clump into toxic fibers. **ThermoIDP** uses classical physics and a fast polymer engine with zero mutation-screen training, ranking `#1` of 97 ProteinGym v1.3 models strictly on the 3-assay amyloid subset (`0.5706` 3D CG; `0.5860` with `CALVADOS-3`).
- **Brain-Barrier Drug Entry ([`bbb_kpuu_v2/`](./bbb_kpuu_v2/), [bbb-kpuu.pages.dev](https://bbb-kpuu.pages.dev), DOI [`10.5281/zenodo.25245313`](https://doi.org/10.5281/zenodo.25245313), Status: `Partial`):** Brain vessel pumps (`P-gp`, `BCRP`) throw most drugs back into blood. Common `logBB` sets get fooled by oily drugs stuck in brain fat. Our strict unseen-scaffold (`Tanimoto ≤ 0.40`, zero `logBB` labels) predictor for free brain exposure (`K_p,uu,brain`) reaches v3 nested CV **`R² = 0.5141`** (`RMSE = 0.4719`). Direct rat-trained ML transfer to human brain (`Sato 2021`, `N = 16`, not routed through the CNS ODE) scores `R² = 0.3557` (`75.0%` within 3×) but drops to `R² = -0.3109` if one drug (Cefotaxime) is removed. Status stays honestly **`Partial`** because extreme efflux tails still keep overall RMSE above `0.42`.

---

## Summary of All Five Projects

| Project | Status | Verified Headline Results | Entry Points & Live Explorer |
| :--- | :---: | :--- | :--- |
| **[`dna-two-deletion-codes`](./dna-two-deletion-codes/)** | **Complete** | **`D₄(6, 2) ≤ 30`** (`133/133` SDP proofs) and **`D₄(7, 2) ≤ 86`**; new codebooks **`D₄(8, 2) ≥ 162`**, **`D₄(9, 2) ≥ 436`**, **`D₄(10, 2) ≥ 1,148`**. | [`README.md`](./dna-two-deletion-codes/README.md) · [Explorer](https://combinatorial-certificates.pages.dev) · DOI [`24711884`](https://doi.org/10.5281/zenodo.24711884) |
| **[`uhs-universal-hitting-sets`](./uhs-universal-hitting-sets/)** | **Complete** | **10 exact optima**, **6 infinite families**, **26 rational Farkas duals**, **`244/244` verified checks**, and new records on all 5 DNA benchmarks (`-65` markers vs. SA). | [`README.md`](./uhs-universal-hitting-sets/README.md) · [Explorer](https://combinatorial-certificates.pages.dev) · DOI [`24711884`](https://doi.org/10.5281/zenodo.24711884) |
| **[`huntington-somatic-cag-kinetics`](./huntington-somatic-cag-kinetics/)** | **Complete** | **11,081-line Lean 4 (`v4.33.1`) suite** (`83` full + `2` scoped v3 theorems, `109` lemmas, `0 sorry`): Cohort Paradox, 2-snapshot classification, contractions, optimal design, and Fisher DPI. | [`README.md`](./huntington-somatic-cag-kinetics/README.md) · [Explorer](https://huntington-kinetics.pages.dev) · DOI [`24708715`](https://doi.org/10.5281/zenodo.24708715) |
| **[`idp-ensemble-nucleation`](./idp-ensemble-nucleation/)** | **Complete** | **ThermoIDP** unfitted physics + CALVADOS-2/3: `#1` of 97 on the 3-assay amyloid subset (`0.5706` CG / `0.5860` v3), `+0.1254` all-217 signed. | [`README.md`](./idp-ensemble-nucleation/README.md) · [thermoidp.com](https://thermoidp.com) · DOI [`24708774`](https://doi.org/10.5281/zenodo.24708774) |
| **[`bbb_kpuu_v2`](./bbb_kpuu_v2/)** | **Partial** | Unseen-scaffold (`Tanimoto ≤ 0.40`, `0` `logBB`) `K_p,uu,brain`: v3 **`R² = 0.5141`**, `RMSE = 0.4719`; direct rat-ML human check `R² = 0.3557` (`-0.3109` without Cefotaxime). | [`bbb_kpuu_v2/README.md`](./bbb_kpuu_v2/README.md) · [Explorer](https://bbb-kpuu.pages.dev) · DOI [`25245313`](https://doi.org/10.5281/zenodo.25245313) |

---

## Verify Locally

### 1. Combinatorial Certificates (UHS & DNA Codes)

```bash
cd uhs-universal-hitting-sets
python3 verify_preprint_certificates.py all
python3 replay_w2_exact_milp.py

cd ../dna-two-deletion-codes
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 verify_n6_le30.py
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 verify_n7_le86.py
```

### 2. Huntington's Somatic DNA Kinetics (Lean 4 + Numerical Checks)

```bash
cd huntington-somatic-cag-kinetics/lean
lake exe cache get
lake build

cd ../analytical
python3 verify_proof.py
```

### 3. ThermoIDP & Blood-Brain Barrier (`bbb_kpuu_v2`)

```bash
python3 idp-ensemble-nucleation/tests/verify_all.py
python3 bbb_kpuu_v2/tests/verify_bbb_v2.py
```

---

## Scope & Limits

- **Combinatorial bounds:** Our proofs narrow open intervals (`D₄(6, 2) ∈ [28, 30]`, `D₄(7, 2) ∈ [64, 86]`). Closing gaps at larger lengths stays open math.
- **Huntington's kinetics:** Lean 4 checks pure birth-with-killing and birth-death-killing CTMCs. Cohort scripts use simulated data, not new patient samples.
- **ThermoIDP:** Physical free energy leads on disordered amyloid tests, while evolutionary protein AI leads on folded enzyme active sites.
- **BBB `K_p,uu` (`Partial`):** We keep the strict `Tanimoto ≤ 0.40` split and zero `logBB` rule rather than relaxing tests to force a pass.

---

**Author:** Chimdindu Denalex Orakwue ([ORCID: 0009-0003-9851-042X](https://orcid.org/0009-0003-9851-042X)) · **License:** [MIT License](LICENSE).
