# Open Problems in Neurodegeneration & Combinatorial Biology — Formal Proofs, Exact Bounds & Biophysical Benchmarks (`alzh.ai/unsolved`)

[![DOI: Huntington's Kinetics](https://zenodo.org/badge/DOI/10.5281/zenodo.24708716.svg)](https://doi.org/10.5281/zenodo.24708716)
[![DOI: ThermoIDP](https://zenodo.org/badge/DOI/10.5281/zenodo.24708775.svg)](https://doi.org/10.5281/zenodo.24708775)
[![DOI: Combinatorial Certificates](https://zenodo.org/badge/DOI/10.5281/zenodo.24711885.svg)](https://doi.org/10.5281/zenodo.24711885)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--9851--042X-A6CE39.svg)](https://orcid.org/0009-0003-9851-042X)

## The Open Problems in Plain English

Neurodegeneration, brain drug delivery, and molecular data storage share a quiet obstacle: their hardest open questions sit right where noisy biology meets unforgiving mathematics. This repository publishes **five self-contained, reproducibly verified research artifacts** addressing open problems from [`alzh.ai/unsolved`](https://alzh.ai/unsolved) — backed by machine-checked proofs in Lean 4, independently checkable semidefinite and rational dual certificates, first-principles statistical mechanics, and strict unseen-scaffold evaluations.

Here is what each problem is about before diving into the technical index:

- **Huntington's DNA Stutters ([`huntington-somatic-cag-kinetics`](./huntington-somatic-cag-kinetics/)):** Huntington's disease is driven by a repeating three-letter DNA "stutter" (`CAG`) that silently expands inside vulnerable brain cells over decades until those neurons cross a toxic length threshold and die. Scientists normally try to reconstruct how fast the stutter accelerates and kills neurons by reading post-mortem brain snapshots — yet our **5,360-line Lean 4 proof (zero unproven gaps / `0 sorry`)** proves that a single snapshot (and even standard multi-patient autopsy cohorts where people with longer inherited repeats die younger) hides an entire family of mathematically indistinguishable "aliases," and pins down the exact two-age observation design needed to break the illusion.
- **Brain-Barrier Drug Delivery ([`bbb_kpuu_v2`](./bbb_kpuu_v2/)):** Most candidate Alzheimer's and brain therapeutics fail in the clinic because the **blood–brain barrier** acts like a molecular vault lined with active "bouncer" pumps (`P-gp` and `BCRP`) that throw drugs straight back into the bloodstream. Popular AI benchmarks train on total brain-to-blood concentration (`logBB`), which gets fooled by oily drugs stuck harmlessly in brain fat. We built a strict unseen-scaffold predictor for true **unbound** free brain exposure ($K_{p,uu,\text{brain}}$) uniting quantum solvation, 3D cryo-EM pump docking, and a closed-form 18-parameter biophysical equation — and classify it as **`Partial`** where active transporter biology still outruns pure ligand chemistry.
- **Disordered Protein Plaques ([`idp-ensemble-nucleation`](./idp-ensemble-nucleation/)):** Alzheimer's amyloid-β, Parkinson's α-synuclein, and ALS TDP-43 are "shapeshifting" intrinsically disordered proteins (IDPs) with no fixed 3D fold that suddenly clump into toxic amyloid fibrils. Instead of fitting black-box weights to mutation screens, we built **`ThermoIDP`** — a training-free statistical-mechanical free-energy model from classical physical-chemistry scales coupled to a C++20 CALVADOS-2 coarse-grained polymer simulator — achieving the highest mean $|\rho|$ (`0.5706`) across all 97 ProteinGym v1.3 models on the three locked amyloid assays with **zero Deep Mutational Scanning (DMS) training labels**.
- **DNA Data Storage & Fast Genome Indexing ([`dna-two-deletion-codes`](./dna-two-deletion-codes/), [`uhs-universal-hitting-sets`](./uhs-universal-hitting-sets/)):** DNA can archive massive digital libraries for millennia, but synthesizing and reading DNA routinely *deletes* letters — shifting every downstream symbol out of place; meanwhile, modern genome assemblers rely on compact **Universal Hitting Sets** (tiny guaranteed anchor sets of $k$-mers) to compress and index billions of DNA bases rapidly. Across both combinatorial problems, we provide machine-checked mathematical upper bounds narrowing the maximum size of 2-deletion-correcting DNA codes ($D_4(6,2) \le 30$ and $D_4(7,2) \le 86$), 8 first-ever exact minimum Universal Hitting Sets, 4 exact infinite families, and 25 exact rational lower-bound proofs, alongside new constructive records (`D_4(8,2) >= 162` and `-62` $k$-mers across all 5 prior DNA UHS benchmarks).

---

## Why Standard Approaches Fall Short & How These Artifacts Work

Across all five problems, standard pipelines stumble on the same two failure modes: **heuristic claims without formal certificates** (e.g., guessing combinatorial bounds or fitting unidentifiable kinetics models to cross-sectional autopsy data) and **hidden benchmark overlap** (random chemical splits, `logBB` proxies masquerading as free brain exposure, or post-hoc DMS tuning). Every artifact in this repository replaces guesswork with an independently checkable verification script:

1. **Formal & Exact Dual Certificates:** Every mathematical claim compiles cleanly or verifies deterministically from scratch — `0 sorry` and standard axioms only in Lean 4 (`v4.33.1`), `float64` Cholesky + Gershgorin positive-definiteness checks for semidefinite programming (SDP) duals, and exact `fractions.Fraction` Farkas duals for UHS lower bounds.
2. **First-Principles Physics Under Strict Unseen-Scaffold Splits:** Biophysical models rely on genuine pre-benchmark physical chemistry (Wimley–White transfer scales + CALVADOS-2 physics for IDPs; 8-solvent GFN2-xTB quantum solvation + 3D cryo-EM AutoDock Vina docking + closed-form LeiCNS-PK3.0 steady-state transport for BBB $K_{p,uu}$), evaluated under strict pairwise `ECFP4 Tanimoto <= 0.40` scaffold separation and `0` proxy-label contamination.

---

## Technical Index & Headline Verified Results

| Problem | Status | Headline Verified Results | Key Artifacts & Entry Points |
| :--- | :---: | :--- | :--- |
| **[`huntington-somatic-cag-kinetics`](./huntington-somatic-cag-kinetics/)** | **Complete** | **5,360-line Lean 4 + Mathlib (`v4.33.1`) formalization** (`0 sorry`, `0` custom axioms, `[propext, Classical.choice, Quot.sound]` only) of **36 axiom-checked theorems** resolving global non-parametric continuous-time Markov chain (CTMC) identifiability, universal single-snapshot aliasing, single-survival-count global injectivity (confluent $\gamma_i=\gamma_j$ & $\mu_k=0$), the Huntington's Cohort Paradox ($\forall r \ge 1$, all $T_0>\dots>T_{r-1}>0$), exact necessary & sufficient 2-snapshot classification (Corollary 3.1 `↔`), and exact $2\times 2$ residence-time log-Jacobian conditioning — plus analytical monograph & 100-digit `mpmath` verifier. | [`README.md`](./huntington-somatic-cag-kinetics/README.md), [Preprint DOI `10.5281/zenodo.24708716`](https://doi.org/10.5281/zenodo.24708716), [`lean/HuntingtonCAG.lean`](./huntington-somatic-cag-kinetics/lean/HuntingtonCAG.lean), [`lean/README.md`](./huntington-somatic-cag-kinetics/lean/README.md), [`analytical/PROOF.md`](./huntington-somatic-cag-kinetics/analytical/PROOF.md), [`analytical/verify_proof.py`](./huntington-somatic-cag-kinetics/analytical/verify_proof.py) |
| **[`dna-two-deletion-codes`](./dna-two-deletion-codes/)** | **Complete** | **Two Cholesky+Gershgorin-certified SDP upper-bound proofs**: **$D_4(6,2) \le 30$** (narrowing `[28, 31] -> [28, 30]` via exhaustive $2^{12}=4{,}096$ $O_{a^3b^3}$-branching: 10-block $S_4\times C_2$ SDP + 2,806 4-mer cuts for $m\le 3$ and 129 canonical residual Schrijver $\vartheta'$ certificates for $m\ge 4$, worst bound `30.9602 < 31`) and **$D_4(7,2) \le 86$** (`86.6018 < 87`, tightening `<= 87`). **New verified constructive records**: **$D_4(8,2) \ge 162$** (strictly beating prior `160`), **$D_4(9,2) \ge 436$**, and **$D_4(10,2) \ge 1{,}148$**, plus `n=5..7` (`12, 28, 64`). | [`README.md`](./dna-two-deletion-codes/README.md), [Preprint DOI `10.5281/zenodo.24711885`](https://doi.org/10.5281/zenodo.24711885), [`RESULTS.md`](./dna-two-deletion-codes/RESULTS.md), [`verify_n6_le30.py`](./dna-two-deletion-codes/verify_n6_le30.py), [`verify_n7_le86.py`](./dna-two-deletion-codes/verify_n7_le86.py), [`prove_n6_le30.cpp`](./dna-two-deletion-codes/prove_n6_le30.cpp), [`witness_n5.json`](./dna-two-deletion-codes/witness_n5.json)–[`witness_n10.json`](./dna-two-deletion-codes/witness_n10.json) |
| **[`uhs-universal-hitting-sets`](./uhs-universal-hitting-sets/)** | **Complete** | **First certified exact global optima** (8 non-Mykkeltveit MILP proofs including `\|U*(2,8,2)\| = 143`, `\|U*(2,8,3)\| = 104`, proven-optimal `\|U*(4,4,3)\| = 130`, and complete `B(2,7)` small-$w$ spectrum `74, 56, 45, 39, 38`; plus **4 infinite exact Mykkeltveit families** `B(2,8) w>=32`, `B(2,9) w>=44`, `B(4,5) w>=37`, `B(4,6) w>=52`), **25 exact `fractions.Fraction` Farkas dual lower-bound certificates** (e.g., `(2,8,10) >= 46`, `(2,9,12) >= 70`, `(4,5,8) >= 214`, `(4,5,10) >= 214`), and **strict new records on ALL 5 prior DNA benchmarks (-62 k-mers total)**: `(4,5,8)=294`, `(4,5,10)=272`, `(4,5,12)=252`, `(4,5,20)=216`, **`(4,6,12)=938`** (`-29` vs prior `967`), plus 4 larger open benchmarks (`863, 801, 3288, 142`). | [`README.md`](./uhs-universal-hitting-sets/README.md), [Preprint DOI `10.5281/zenodo.24711885`](https://doi.org/10.5281/zenodo.24711885), [`RESULTS.md`](./uhs-universal-hitting-sets/RESULTS.md), [`audit_all.py`](./uhs-universal-hitting-sets/audit_all.py), [`witnesses/`](./uhs-universal-hitting-sets/witnesses/) (27 JSONs), [`certs/`](./uhs-universal-hitting-sets/certs/) (25 rational duals) |
| **[`idp-ensemble-nucleation`](./idp-ensemble-nucleation/)** | **Complete** | **Training-free statistical-mechanical + C++20 CALVADOS-2 coarse-grained biophysical framework**: **Mean $\|\rho\| = 0.5706$** (3-macrostate coarse-grained scorer `ZS_3Macro_CG`, 0 DMS-trained parameters; `A4` [Aβ42] $+0.4747$, `TADBP` [TDP-43] $-0.7241$, `SYUA` [α-Syn] $+0.5131$ — highest mean $\|\rho\|$ across all 97 ProteinGym v1.3 models, beating `#1 ProSST K=2048` `0.5247` by `+0.0459`), switching-free additive zero-shot anchor `ZS_Additive` $= 0.5333$ (`> 0.52` across all 14 structural perturbations), strict Leave-One-Protein-Out (LOPO) $= 0.5638\text{–}0.5646$, 12-variant familial Alzheimer's (fAD) AUROC $= 0.7193$, and C++20 CALVADOS-2 reproducing Tesei (2023) 67-IDP $R_g$ at **RMSE $= 0.2227\text{ nm}$** ($r=0.9849$). | [`README.md`](./idp-ensemble-nucleation/README.md), [Tech Note DOI `10.5281/zenodo.24708775`](https://doi.org/10.5281/zenodo.24708775), [ProteinGym PR #135](https://github.com/OATML-Markslab/ProteinGym/pull/135) / [Issue #136](https://github.com/OATML-Markslab/ProteinGym/issues/136), [`thermo-idp-proteingym-v1.3` Release](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/thermo-idp-proteingym-v1.3), [`RESULTS.md`](./idp-ensemble-nucleation/RESULTS.md), [`src/`](./idp-ensemble-nucleation/src/), [`tests/verify_all.py`](./idp-ensemble-nucleation/tests/verify_all.py), [`results/benchmark_summary.json`](./idp-ensemble-nucleation/results/benchmark_summary.json) |
| **[`bbb_kpuu_v2`](./bbb_kpuu_v2/)** *(upgraded from v1 baseline [`bbb-kpuu-efflux-scaffold`](./bbb-kpuu-efflux-scaffold/))* | **Partial** | **Unseen-scaffold unbound $K_{p,uu,\text{brain}}$ v2 framework** (`0` `B3DB`/`logBB` total-partitioning proxy labels; exact connected-component cross-fold max `ECFP4` Tanimoto $= 0.397260 \le 0.40$ across `N=663` wild-type rat scaffolds and `31,134` scaffold- and identity-excluded industrial ADME/efflux molecules; 8-solvent GFN2-xTB quantum solvation + 3D general interaction properties function [GIPF] electrostatic surface potential [ESP] + 3D cryo-EM AutoDock Vina docking into P-gp `7A69`/`6C0V` and BCRP `6ETI` + 6 zero-label GPU foundation models + closed-form 18-param LeiCNS-PK3.0 biophysical eq.). Achieves **$R^2 = 0.5039$ `[0.443, 0.558]`**, **RMSE $= 0.4768$**, $r = 0.7104$, $\rho = 0.6569$, **`70.3%` within 3×** (**`+0.0610` $R^2$ over v1 baseline `0.4429`**, **`+0.2532` over 2D D-MPNN `0.2507`**; standalone 18-param biophysical eq. alone **`R^2 = 0.4599`**; Lawrenz Rat **`R^2 = 0.6050`**; Sato Rat **`R^2 = 0.5830`**; Sato Human Brain **`R^2 = +0.3118`, `r = +0.6081`**; strictly nested inner-4-fold cross-conformal uncertainty quantification [UQ] `80.1% / 89.6% / 95.0%`). Retained as **`Partial`** vs. simultaneous `R^2 >= 0.52` & `RMSE <= 0.42` bar (passive regime `N=304` already reaches `RMSE = 0.3592`, while extreme efflux & active uptake transporters cap pure chemical models). | [`bbb_kpuu_v2/RESULTS.md`](./bbb_kpuu_v2/RESULTS.md), [`bbb_kpuu_v2/figures/`](./bbb_kpuu_v2/figures/), [`bbb_kpuu_v2/src/`](./bbb_kpuu_v2/src/), [`bbb_kpuu_v2/tests/verify_bbb_v2.py`](./bbb_kpuu_v2/tests/verify_bbb_v2.py), [`bbb_kpuu_v2/results/`](./bbb_kpuu_v2/results/), v1 baseline archive [`bbb-kpuu-efflux-scaffold/`](./bbb-kpuu-efflux-scaffold/) |

---

## Blood-Brain Barrier (BBB $K_{p,uu}$ v2)

*Why true unbound brain exposure beats misleading `logBB` — and why this artifact remains classified `Partial`.*

- **Why unbound $K_{p,uu,\text{brain}}$ beats misleading `logBB`:** Total brain-to-plasma partitioning (`logBB`, as used in `B3DB` or binary BBB+/BBB− datasets) confounds active free-drug exposure with nonspecific binding to brain tissue phospholipids. Lipophilic P-gp substrates such as **verapamil** ($K_{p,uu} \approx 0.053$) and **loperamide** ($K_{p,uu} \approx 0.007$) look "BBB-penetrant" by total `logBB` yet are aggressively pumped out at the luminal blood–brain barrier and fail to engage central targets. `bbb_kpuu_v2` enforces **zero `B3DB`, zero `logBB`, and zero binary BBB labels** across primary targets, features, and all `31,134` scaffold- and identity-excluded auxiliary ADME molecules, under exact connected-component `ECFP4 Tanimoto <= 0.40` (`max = 0.397260`).
- **How physics & 6-paradigm fusion lift unseen-scaffold accuracy:** Across the entire passive-equilibrium regime (`-0.5..+0.2`, `N = 304`), `bbb_kpuu_v2` already achieves **`RMSE = 0.3592`** (`83.2%` within 3×, well below `alzh.ai`'s `0.42` bar), and a closed-form **18-parameter LeiCNS-PK3.0 biophysical equation** alone reaches **`R² = 0.4599`** (surpassing the v1 baseline's entire 5-family ML stack). On full pooled WT Rat (`N = 663`), the 6-paradigm consensus lifts strict out-of-scaffold accuracy to **`R² = 0.5039` `[0.443, 0.558]` (`RMSE = 0.4768`, `r = 0.7104`, `ρ = 0.6569`, `70.3%` within 3×)**, crosses **`R² = 0.6050`** on Lawrenz/Schrödinger Rat (`N = 82`) and **`R² = 0.5830`** on Sato Rat (`N = 53`), and transfers out-of-scaffold from Rat to clinical **Sato 2021 Human Brain (`N = 16`)** at **`R² = +0.3118`, `r = +0.6081`, `RMSE = 0.5031`** (outperforming wet-lab rat brain `RMSE = 0.5448` on species-divergent active-uptake outliers).
- **Why status stays `Partial`:** Residual error concentrates sharply in two active-transporter tails — **extreme censored efflux (`<-1.5`, `N = 68`, `RMSE = 0.8098`)** and **active CNS uptake (`>+0.2`, `N = 55`, `RMSE = 0.6669`, plus OAT3/OATP/LAT1 zwitterions `RMSE = 0.6795`)** — where unmeasured carrier expression and stoichiometry cap pure ligand-chemistry predictors `0.0161` $R^2$ and `0.0568` $\log_{10}$ RMSE shy of simultaneously clearing both `R² >= 0.52` and `RMSE <= 0.42`. Strictly nested inner-4-fold cross-conformal uncertainty quantification (UQ; `80.1% / 89.6% / 95.0%` empirical coverage) quantifies that uncertainty reliably without outer-fold leakage.

![BBB Kp,uu v2 Out-of-Scaffold Parity and Human Brain Translation](./bbb_kpuu_v2/figures/bbb_v2_parity_human.svg)

![BBB Kp,uu v2 Strictly Nested Cross-Conformal Uncertainty Calibration and Applicability Domain](./bbb_kpuu_v2/figures/bbb_v2_conformal_uq.svg)

---

## Limitations & Scope

- **BBB $K_{p,uu}$ v2 (`Partial`):** Rather than loosening the strict `ECFP4 Tanimoto <= 0.40` scaffold cutoff, dropping heterogeneous multi-lab ChEMBL entries, or introducing `B3DB`/`logBB` proxy labels, `bbb_kpuu_v2` stays classified as `Partial` until active uptake/efflux transporter stoichiometry is explicitly resolved.
- **Huntington's Somatic CAG Kinetics:** The Lean 4 formalization proves exact identifiability, aliasing, and conditioning theorems for pure birth-with-killing CTMCs observed via cross-sectional donor snapshots; empirical longitudinal single-cell or contraction-rate extensions require direct time-series measurements beyond cross-sectional autopsy data.
- **IDP Ensemble Compaction & Nucleation (`ThermoIDP`):** Training-free biophysical free energies excel on intrinsically disordered amyloid nucleation (`mean |ρ| = 0.5706`) and transmembrane helices (`+0.340`), whereas structured globular enzyme active sites remain dominated by evolutionary protein language models (which is why disorder-gated orthogonal fusion leaves folded cores `pLDDT >= 85` untouched).
- **Combinatorial DNA Deletion & UHS Bounds:** Our certified duals narrow open intervals rigorously (e.g., $D_4(6,2) \in [28, 30]$, $D_4(7,2) \in [64, 86]$, and 25 exact rational UHS lower bounds), while closing the remaining finite primal–dual gaps on larger lengths remains open mathematical work.

---

## Publications & Citations

### 1. Huntington's Somatic CAG Kinetics Preprint (21 pp + Lean 4 + 100-Digit Verification)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24708716.svg)](https://doi.org/10.5281/zenodo.24708716)

- **Title:** *Joint Identifiability, Aliasing, and Statistical Conditioning of Accelerating Somatic CAG Expansion and Threshold Neuronal Loss from Cross-Sectional Snapshots*
- **Zenodo Preprint & Ancillary Bundle:** [`https://doi.org/10.5281/zenodo.24708716`](https://doi.org/10.5281/zenodo.24708716) ([Zenodo Record 24708716](https://zenodo.org/records/24708716))
- **Repository Directory:** [`huntington-somatic-cag-kinetics/`](./huntington-somatic-cag-kinetics/)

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

### 2. ThermoIDP Technical Note (10 pp — ProteinGym v1.3 Benchmark & Orthogonal pLM Fusion)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24708775.svg)](https://doi.org/10.5281/zenodo.24708775)

- **Title:** *Zero-Shot Biophysical Free-Energy Scoring and Disorder-Gated Orthogonal Fusion Across ProteinGym v1.3*
- **Zenodo Technical Note & LaTeX Bundle:** [`https://doi.org/10.5281/zenodo.24708775`](https://doi.org/10.5281/zenodo.24708775) ([Zenodo Record 24708775](https://zenodo.org/records/24708775))
- **Repository Directory & ProteinGym Links:** [`idp-ensemble-nucleation/`](./idp-ensemble-nucleation/) · [ProteinGym PR #135](https://github.com/OATML-Markslab/ProteinGym/pull/135) · [ProteinGym Issue #136](https://github.com/OATML-Markslab/ProteinGym/issues/136) · [All-217 Scores Release (`thermo-idp-proteingym-v1.3`)](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/thermo-idp-proteingym-v1.3)

```bibtex
@misc{orakwue_2026_24708775,
  author       = {Orakwue, Chimdindu Denalex},
  title        = {Zero-Shot Biophysical Free-Energy Scoring and
                  Disorder-Gated Orthogonal Fusion Across ProteinGym
                  v1.3},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0},
  doi          = {10.5281/zenodo.24708775},
  url          = {https://doi.org/10.5281/zenodo.24708775}
}
```

### 3. Combinatorial Certificates Preprint (18 pp — DNA Two-Deletion Codes & Universal Hitting Sets)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24711885.svg)](https://doi.org/10.5281/zenodo.24711885)

- **Title:** *Machine-Certifiable Dual Bounds and Constructive Records for DNA Two-Deletion Codes and Universal Hitting Sets*
- **Zenodo Preprint & LaTeX Bundle:** [`https://doi.org/10.5281/zenodo.24711885`](https://doi.org/10.5281/zenodo.24711885) ([Zenodo Record 24711885](https://zenodo.org/records/24711885))
- **Repository Directories:** [`dna-two-deletion-codes/`](./dna-two-deletion-codes/) · [`uhs-universal-hitting-sets/`](./uhs-universal-hitting-sets/)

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

---

## Verify & Run Locally

### 1. Huntington's Somatic CAG Kinetics (Lean 4 + Analytical)
```bash
# Lean 4 machine-checked verification (toolchain: leanprover/lean4:v4.33.1)
cd huntington-somatic-cag-kinetics/lean
lake exe cache get
lake build

# 100-digit mpmath symbolic & numerical verification suite
cd ../analytical
python3 verify_proof.py
```

### 2. DNA Two-Deletion-Correcting Codes (`D_4(n, 2)`)
```bash
# Download official alzh.ai witness verifier and check all 6 constructive witnesses (n=5..10)
curl -fsSL https://alzh.ai/unsolved/verify.py -o verify.py
for n in 5 6 7 8 9 10; do
  python3 verify.py deletion_code dna-two-deletion-codes/witness_n${n}.json
done

# Independent Cholesky + Gershgorin verification of Theorem 1: D_4(6,2) <= 30 (~5s)
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 dna-two-deletion-codes/verify_n6_le30.py

# Independent Cholesky + Gershgorin verification of Theorem 2: D_4(7,2) <= 86 (~7.5s)
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 dna-two-deletion-codes/verify_n7_le86.py
```

### 3. Universal $k$-mer Hitting Sets (UHS)
```bash
# Verify all 27 witnesses (via official verify.py), all 25 exact rational Farkas dual certificates
# (fractions.Fraction + independent HiGHS MILP checks), and order-4 binary symmetry soundness:
curl -fsSL https://alzh.ai/unsolved/verify.py -o verify.py
ALZH_VERIFY_PY="$(pwd)/verify.py" python3 uhs-universal-hitting-sets/audit_all.py
```

### 4. IDP Ensemble Compaction ($R_g$) & Amyloid Nucleation
```bash
# Run all 6 automated scale-provenance, force-consistency, Wimley-White table, and benchmark checks:
python3 idp-ensemble-nucleation/tests/verify_all.py
```

### 5. Out-of-Scaffold BBB $K_{p,uu,\text{brain}}$ & Active Efflux (`bbb_kpuu_v2` + v1 Baseline Archive)
```bash
# Run v2 independent target-authenticity, tautomer deduplication, exact pairwise ECFP4 Tanimoto <= 0.40,
# out-of-fold & Sato 2021 human brain metric recomputation, strictly nested conformal UQ, and artifact-hygiene checks:
python3 bbb_kpuu_v2/tests/verify_bbb_v2.py

# Run v1 baseline verification archive:
python3 bbb-kpuu-efflux-scaffold/tests/verify_bbb.py
```

### Repository Map

```text
alzh-unsolved-solutions/
├── huntington-somatic-cag-kinetics/   # 5,360-line Lean 4 formalization (36 theorems, 0 sorry) + 100-digit mpmath verifier
├── dna-two-deletion-codes/            # Cholesky+Gershgorin SDP proofs (D_4(6,2)<=30, D_4(7,2)<=86) + witnesses n=5..10
├── uhs-universal-hitting-sets/        # 8 exact MILP optima + 4 infinite Mykkeltveit families + 25 rational Farkas duals + 27 witnesses
├── idp-ensemble-nucleation/           # ThermoIDP training-free free-energy model + C++20 CALVADOS-2 simulator + ProteinGym v1.3 audit
├── bbb_kpuu_v2/                       # Unbound BBB K_p,uu v2 (0 B3DB/logBB, Tanimoto <= 0.40, 7/7 verifier + hero SVGs, Partial)
├── bbb-kpuu-efflux-scaffold/          # Read-only v1 baseline verification archive
├── LICENSE                            # MIT License
└── README.md                          # This guide, narrative overview & verification index
```

---

## License

Code, formal Lean 4 proofs, mathematical certificates, and original documentation in this repository are released under the [MIT License](./LICENSE). Third-party reference benchmark tables retain their original open licenses (ProteinGym v1.3 MIT/CC-BY, Tesei 2023 CC-BY 4.0, PED CC-BY 4.0, ChEMBL CC BY-SA 3.0, TDC CC-BY 4.0/MIT, IUPAC CC-BY 4.0) as documented inside each problem directory.
