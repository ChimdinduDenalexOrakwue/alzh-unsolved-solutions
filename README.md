# Open Problems in Neurodegeneration & Combinatorial Biology (`alzh.ai/unsolved`)

[![DOI: Combinatorial Certificates](https://zenodo.org/badge/DOI/10.5281/zenodo.24711884.svg)](https://doi.org/10.5281/zenodo.24711884)
[![DOI: Huntington's Kinetics](https://zenodo.org/badge/DOI/10.5281/zenodo.24708715.svg)](https://doi.org/10.5281/zenodo.24708715)
[![DOI: ThermoIDP](https://zenodo.org/badge/DOI/10.5281/zenodo.24708774.svg)](https://doi.org/10.5281/zenodo.24708774)
[![CI](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/actions/workflows/verify.yml/badge.svg)](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--9851--042X-A6CE39.svg)](https://orcid.org/0009-0003-9851-042X)

## The Open Problems in Plain English

Hard questions in brain disease, drug delivery, and DNA computing share one trait. They sit where messy biology meets strict math. This repo holds **five self-contained, independently checkable solutions** to open problems from [`alzh.ai/unsolved`](https://alzh.ai/unsolved). Every theorem, mathematical bound, and lab benchmark ships with a script you can run from scratch.

### 1. Combinatorial Certificates: DNA Error-Correcting Codes & Genomic Indexing

Directories: [`dna-two-deletion-codes/`](./dna-two-deletion-codes/) · [`uhs-universal-hitting-sets/`](./uhs-universal-hitting-sets/) · Concept DOI: [`10.5281/zenodo.24711884`](https://doi.org/10.5281/zenodo.24711884) · Release: [`v0.2.0-comb-certificates`](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/v0.2.0-comb-certificates).

- **DNA storage needs codes that survive missing letters:** DNA can store huge digital libraries for thousands of years. Writing and reading DNA, though, often drops letters by mistake. Losing two letters shifts the rest of the strand out of sync. A two-deletion code chooses DNA codewords so no two words ever collide after losing up to two letters.
- **Genome search engines need tiny marker sets:** DNA search tools index billions of bases using small anchor sets called **universal hitting sets (UHS)**. Every long DNA stretch must touch at least one short marker from the set. Smaller marker sets speed up search and save memory.
- **Computer-checkable math proofs:** Standard search heuristics guess sizes without proving limits. We produced exact, computer-checkable proofs for both problems. For DNA codes, we proved **`D₄(6, 2) ≤ 30`** (via `133/133` checked SDP proofs) and **`D₄(7, 2) ≤ 86`**, plus new codebook records (`D₄(8, 2) ≥ 162`, `D₄(9, 2) ≥ 436`, `D₄(10, 2) ≥ 1,148`). For genomic indexing, we proved **10 exact optimal marker sets**, **6 infinite exact families**, **26 exact rational lower bounds**, and new records on all 5 standard DNA benchmarks (`-65` markers vs. prior SA, `-118` vs. DOCKS). All **18** bundled preprint certificates pass **`244/244` verified checks (`229` HiGHS MILPs + `15` exact graph checks)**.

### 2. Huntington's Disease Somatic CAG Expansion Kinetics (Lean 4 Formalization)

Directory: [`huntington-somatic-cag-kinetics/`](./huntington-somatic-cag-kinetics/) · Concept DOI: [`10.5281/zenodo.24708715`](https://doi.org/10.5281/zenodo.24708715).

- **The autopsy blind spot ("Huntington's Cohort Paradox"):** Huntington's disease is driven by a repeating three-letter DNA "stutter" (`CAG`). Over decades, this stutter grows inside brain cells until cells cross a toxic cutoff (~150 repeats) and die. Because doctors can only inspect human brain tissue at autopsy, each person gives one snapshot in time. Our math proves a deep blind spot. Even across a full autopsy cohort where people with longer inherited stutters die younger, different mixes of repeat growth speed and cell death rate produce the **exact same autopsy snapshots**.
- **Why single-repeat snapshots hit a massive sample wall:** We prove the exact design that breaks the blind spot: sample one inherited repeat length at two distinct ages, plus one survival count. Even then, cells speed past 150 repeats so fast that the signal gap shrinks to **5.7 hours** at 150 CAG. That forces single-repeat snapshots above 150 repeats to need roughly **10 million times more neurons** (`~9×10⁶–1.7×10⁷×`: `1.61×10⁹` vs. `1.80×10²` per age) than tracking cells over time.
- **Zero unproven gaps in Lean 4:** All **36 core theorems** are computer-verified in **5,360 lines of Lean 4** (`v4.33.1`) with **zero unproven gaps (zero `sorry`)** and standard axioms only. Companion numerical checks use **simulated illustrative cohorts (no new patient data)**.

### 3. Companion Biophysical Benchmarks in This Repo

- **Disordered Protein Plaques ([`idp-ensemble-nucleation/`](./idp-ensemble-nucleation/), Concept DOI [`10.5281/zenodo.24708774`](https://doi.org/10.5281/zenodo.24708774)):** Alzheimer's amyloid-β, Parkinson's α-synuclein, and ALS TDP-43 have no fixed 3D shape yet clump into toxic fibers. **ThermoIDP** uses classical physical-chemistry scales and a C++20 polymer engine with zero mutation-screen training. Strictly on the 3-assay amyloid subset of ProteinGym v1.3, it reaches the top mean `|ρ|` (`0.5706`) across all 97 models.
- **Brain-Barrier Drug Delivery ([`bbb_kpuu_v2/`](./bbb_kpuu_v2/), Status: `Partial`):** Most brain drugs fail because blood-brain barrier pumps (`P-gp`, `BCRP`) throw them back into the blood. Common `logBB` benchmarks get fooled by oily drugs stuck in brain fat. We built a strict unseen-scaffold (`Tanimoto ≤ 0.40`, zero `logBB` labels) predictor for true free brain exposure (`K_p,uu,brain`). It reaches `R² = 0.5039` (`RMSE = 0.4768`, passive regime `RMSE = 0.3592`) and transfers to human brain (`R² = +0.3118`, `r = +0.6081`), yet stays honestly marked **`Partial`** because active pump tails sit slightly shy of `R² ≥ 0.52` and `RMSE ≤ 0.42`.

---

## Summary of All Five Projects

| Project | Status | Verified Headline Results | Entry Points & Concept DOI |
| :--- | :---: | :--- | :--- |
| **[`dna-two-deletion-codes`](./dna-two-deletion-codes/)** | **Complete** | **`D₄(6, 2) ≤ 30`** (`133/133` SDP proofs: 4 Case-A + 129 Case-B, worst bound `30.9602 < 31`) and **`D₄(7, 2) ≤ 86`** (`86.6018 < 87`); new records **`D₄(8, 2) ≥ 162`**, **`D₄(9, 2) ≥ 436`**, **`D₄(10, 2) ≥ 1,148`**, plus `n=5..7` (`12, 28, 64`). | [`README.md`](./dna-two-deletion-codes/README.md) · [`verify_n6_le30.py`](./dna-two-deletion-codes/verify_n6_le30.py) · [`verify_n7_le86.py`](./dna-two-deletion-codes/verify_n7_le86.py) · DOI [`10.5281/zenodo.24711884`](https://doi.org/10.5281/zenodo.24711884) |
| **[`uhs-universal-hitting-sets`](./uhs-universal-hitting-sets/)** | **Complete** | **10 exact optimal marker sets** (incl. DNA `|U*(4,4,2)| = 159`, `|U*(4,4,3)| = 130`, binary `|U*(2,9,2)| = 286`, `|U*(2,8,2..3)| = 143, 104`, `B(2,7)` `74, 56, 45, 39, 38`), **6 infinite Mykkeltveit families**, **26 exact rational Farkas duals**, **`244/244` verified checks** (`229` HiGHS MILPs + `15` graph checks), and new records on all 5 standard DNA benchmarks (`-65` markers vs. SA: `294, 271, 251, 216, 937`). | [`README.md`](./uhs-universal-hitting-sets/README.md) · [`verify_preprint_certificates.py`](./uhs-universal-hitting-sets/verify_preprint_certificates.py) · [`audit_all.py`](./uhs-universal-hitting-sets/audit_all.py) · DOI [`10.5281/zenodo.24711884`](https://doi.org/10.5281/zenodo.24711884) |
| **[`huntington-somatic-cag-kinetics`](./huntington-somatic-cag-kinetics/)** | **Complete** | **5,360-line Lean 4 (`v4.33.1`) formalization** of **36 axiom-checked theorems** (`0 sorry`, standard axioms only): single-snapshot aliasing, 2-age uniqueness + exact shift gauge, Huntington's Cohort Paradox, exact 2-snapshot `↔` classification, and `O(γ_k⁻²)` residence-time collapse (`5.7 h` at 150 CAG, `~9×10⁶–1.7×10⁷×` sample blowup), plus 60–100-digit `mpmath` checks on simulated illustrative cohorts. | [`README.md`](./huntington-somatic-cag-kinetics/README.md) · [`lean/HuntingtonCAG.lean`](./huntington-somatic-cag-kinetics/lean/HuntingtonCAG.lean) · [`analytical/verify_proof.py`](./huntington-somatic-cag-kinetics/analytical/verify_proof.py) · DOI [`10.5281/zenodo.24708715`](https://doi.org/10.5281/zenodo.24708715) |
| **[`idp-ensemble-nucleation`](./idp-ensemble-nucleation/)** | **Complete** | **ThermoIDP** training-free physics + C++20 CALVADOS-2: mean `|ρ| = 0.5706` strictly on the 3-assay amyloid subset (`A4 +0.4747`, `TADBP -0.7241`, `SYUA +0.5131`; `#1` of 97 ProteinGym v1.3 models on that subset), `0.5382` full-length additive, `+0.1254` all-217 signed, and C++20 CALVADOS-2 `R_g` RMSE `0.2227 nm` (`r = 0.9849`). | [`README.md`](./idp-ensemble-nucleation/README.md) · [`tests/verify_all.py`](./idp-ensemble-nucleation/tests/verify_all.py) · [ProteinGym PR #135](https://github.com/OATML-Markslab/ProteinGym/pull/135) · DOI [`10.5281/zenodo.24708774`](https://doi.org/10.5281/zenodo.24708774) |
| **[`bbb_kpuu_v2`](./bbb_kpuu_v2/)** *(v1 archive in [`bbb-kpuu-efflux-scaffold`](./bbb-kpuu-efflux-scaffold/))* | **Partial** | Unseen-scaffold (`ECFP4 Tanimoto ≤ 0.40`, `0` `B3DB`/`logBB` labels) unbound `K_p,uu,brain`: **`R² = 0.5039` `[0.443, 0.558]`**, **`RMSE = 0.4768`**, `r = 0.7104`, `ρ = 0.6569`, `70.3%` within 3× (`N = 663` WT rat; passive regime `N = 304` `RMSE = 0.3592`; Sato Human Brain `R² = +0.3118`, `r = +0.6081`; nested conformal UQ `80.1% / 89.6% / 95.0%`). | [`bbb_kpuu_v2/RESULTS.md`](./bbb_kpuu_v2/RESULTS.md) · [`bbb_kpuu_v2/tests/verify_bbb_v2.py`](./bbb_kpuu_v2/tests/verify_bbb_v2.py) |

---

## Verify Everything Locally

### 1. Combinatorial Certificates (UHS & DNA Two-Deletion Codes)

```bash
# Verify all 18 bundled preprint certificates (244/244 verified checks: 229 HiGHS MILPs + 15 exact graph checks)
cd uhs-universal-hitting-sets
python3 verify_preprint_certificates.py all

# Replay exact Stage-1 odd-cycle LP + Stage-2 HiGHS MILP proofs for |U*(4,4,2)| = 159 and |U*(2,9,2)| = 286
python3 replay_w2_exact_milp.py

# Full standalone UHS audit (31 witnesses + 26 rational duals)
curl -fsSL https://alzh.ai/unsolved/verify.py -o verify.py
ALZH_VERIFY_PY="$(pwd)/verify.py" python3 audit_all.py

# Replay DNA two-deletion SDP upper bounds: D_4(6,2) <= 30 (133/133 certs) and D_4(7,2) <= 86
cd ../dna-two-deletion-codes
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 verify_n6_le30.py
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python3 verify_n7_le86.py
```

### 2. Huntington's Somatic CAG Kinetics (Lean 4 + 100-Digit Numerical Suite)

```bash
# Machine-check all 36 theorems in Lean 4 (toolchain: leanprover/lean4:v4.33.1, 0 sorry)
cd huntington-somatic-cag-kinetics/lean
lake exe cache get
lake build

# Run 60-to-100-digit mpmath analytical & simulated-cohort verification suite
cd ../analytical
python3 verify_proof.py
```

### 3. Companion Biophysical Suites (ThermoIDP & BBB `K_p,uu` v2)

```bash
# ThermoIDP scale provenance, force checks & benchmark verification
python3 idp-ensemble-nucleation/tests/verify_all.py

# BBB K_p,uu v2 unseen-scaffold (Tanimoto <= 0.40), human brain & conformal UQ verifier
python3 bbb_kpuu_v2/tests/verify_bbb_v2.py
```

---

## Technical Details, Figures & Citations

<details>
<summary><strong>1. Blood-Brain Barrier (BBB K_p,uu v2) Deep Dive &amp; Figures</strong></summary>

Total brain-to-blood concentration (`logBB`) mixes free active drug with oily drug stuck in brain fat. Drugs like verapamil (`K_p,uu ≈ 0.053`) and loperamide (`K_p,uu ≈ 0.007`) look brain-penetrant under `logBB`, yet barrier pumps expel them before they can act. `bbb_kpuu_v2` uses **zero `B3DB` or `logBB` labels** across primary targets, features, and all `31,134` auxiliary ADME molecules, under exact `ECFP4 Tanimoto ≤ 0.40` (`max = 0.397260`).

In the passive regime (`-0.5..+0.2`, `N = 304`), `bbb_kpuu_v2` reaches `RMSE = 0.3592` (`83.2%` within 3×). A closed-form 18-parameter biophysical equation alone hits `R² = 0.4599`. Across all `N = 663` WT rat drugs, the 6-paradigm consensus hits `R² = 0.5039` (`RMSE = 0.4768`, Lawrenz Rat `R² = 0.6050`, Sato Rat `R² = 0.5830`, Sato Human Brain `R² = +0.3118`, `r = +0.6081`). Status stays **`Partial`** because residual error clusters in extreme censored efflux (`<-1.5`, `N = 68`, `RMSE = 0.8098`) and active uptake tails (`>+0.2`, `N = 55`, `RMSE = 0.6669`).

![BBB Kp,uu v2 Out-of-Scaffold Parity and Human Brain Translation](./bbb_kpuu_v2/figures/bbb_v2_parity_human.svg)

![BBB Kp,uu v2 Strictly Nested Cross-Conformal Uncertainty Calibration and Applicability Domain](./bbb_kpuu_v2/figures/bbb_v2_conformal_uq.svg)

</details>

<details>
<summary><strong>2. Scope, Limitations &amp; Repository Map</strong></summary>

- **Combinatorial bounds:** Our certified proofs narrow open intervals (`D₄(6, 2) ∈ [28, 30]`, `D₄(7, 2) ∈ [64, 86]`, and 26 exact rational UHS lower bounds). Closing the remaining primal–dual gaps on larger lengths stays open math.
- **Huntington's kinetics:** The Lean 4 proofs cover pure birth-with-killing CTMCs observed at cross-sectional autopsy snapshots. Repeat contractions or live longitudinal tracking need direct time-series assays. All cohort figures and script checks use simulated illustrative cohorts (no new patient data).
- **ThermoIDP:** Training-free physical energies lead on disordered amyloid aggregation (`mean |ρ| = 0.5706` on the 3-assay subset) and membrane helices (`+0.340`). Folded globular enzyme active sites remain led by evolutionary language models.
- **BBB `K_p,uu` v2 (`Partial`):** We keep the strict `Tanimoto ≤ 0.40` cutoff and zero `logBB` rule rather than relaxing them to force a pass.

```text
alzh-unsolved-solutions/
├── dna-two-deletion-codes/            # SDP proofs (D_4(6,2)<=30, D_4(7,2)<=86) + codebooks n=5..10
├── uhs-universal-hitting-sets/        # 10 exact optima + 6 infinite families + 26 Farkas duals + verify_preprint_certificates.py
├── huntington-somatic-cag-kinetics/   # 5,360-line Lean 4 proofs (36 theorems, 0 sorry) + 100-digit mpmath verifier
├── idp-ensemble-nucleation/           # ThermoIDP zero-shot free-energy model + C++20 CALVADOS-2 + ProteinGym v1.3 audit
├── bbb_kpuu_v2/                       # Unbound BBB K_p,uu v2 (0 B3DB/logBB, Tanimoto <= 0.40, Partial)
├── bbb-kpuu-efflux-scaffold/          # Read-only v1 baseline archive
├── LICENSE                            # MIT License
└── README.md                          # Plain-English guide & verification index
```

</details>

<details>
<summary><strong>3. Preprints &amp; BibTeX Citations (Always-Latest Concept DOIs)</strong></summary>

| Preprint | Concept DOI (Always Latest) | Repository Path |
|---|---|---|
| **Combinatorial Certificates** (DNA Two-Deletion Codes & UHS) | [`10.5281/zenodo.24711884`](https://doi.org/10.5281/zenodo.24711884) | [`dna-two-deletion-codes/`](./dna-two-deletion-codes/) · [`uhs-universal-hitting-sets/`](./uhs-universal-hitting-sets/) |
| **Huntington's Somatic CAG Kinetics** (Lean 4 Formalization) | [`10.5281/zenodo.24708715`](https://doi.org/10.5281/zenodo.24708715) | [`huntington-somatic-cag-kinetics/`](./huntington-somatic-cag-kinetics/) |
| **ThermoIDP** (ProteinGym v1.3 Benchmark & pLM Fusion) | [`10.5281/zenodo.24708774`](https://doi.org/10.5281/zenodo.24708774) | [`idp-ensemble-nucleation/`](./idp-ensemble-nucleation/) |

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

@misc{orakwue_2026_huntington,
  author       = {Orakwue, Chimdindu Denalex},
  title        = {Joint Identifiability, Aliasing, and Statistical
                  Conditioning of Accelerating Somatic CAG Expansion
                  and Threshold Neuronal Loss from Cross-Sectional
                  Snapshots},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24708715},
  url          = {https://doi.org/10.5281/zenodo.24708715}
}

@misc{orakwue_2026_thermoidp,
  author       = {Orakwue, Chimdindu Denalex},
  title        = {Zero-Shot Biophysical Free-Energy Scoring and
                  Disorder-Gated Complementary Physics--pLM Fusion
                  Across ProteinGym v1.3},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24708774},
  url          = {https://doi.org/10.5281/zenodo.24708774}
}
```

</details>

---

**Author:** Chimdindu Denalex Orakwue ([ORCID: 0009-0003-9851-042X](https://orcid.org/0009-0003-9851-042X)) · **License:** [MIT License](LICENSE) (third-party reference tables retain their original open licenses as noted in each folder).
