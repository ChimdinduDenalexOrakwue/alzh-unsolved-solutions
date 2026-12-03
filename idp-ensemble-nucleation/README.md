# ThermoIDP (`idp-ensemble-nucleation`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24708774.svg)](https://doi.org/10.5281/zenodo.24708774)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](../LICENSE)

## What Problem This Solves (In Plain English)

Some brain-disease proteins have no fixed 3D shape. Examples include amyloid-β in Alzheimer's, α-synuclein in Parkinson's, and TDP-43 in ALS. Instead of holding one fold, these flexible chains wiggle freely until mutations make them clump into toxic fibers.

Most protein AI tools learn from DNA sequences of folded enzymes. Because flexible proteins change fast across species, standard AI tools often miss how mutations change clumping. **ThermoIDP** takes a pure physics route. It scores mutations from classic chemistry scales (1978–1999) and a fast C++20 chain model (**CALVADOS-2**). It uses **zero training data from lab mutation screens**.

---

## Verified Highlights

| Benchmark Scope | Verified ThermoIDP Result | Notes |
|---|---|---|
| **3-Assay Disordered Amyloid Subset** (`A4`, `TADBP`, `SYUA`) | **Mean `\|ρ\| = 0.5706`** (`ZS_3Macro_CG`, domain-level + CALVADOS-2; `A4 +0.4747`, `TADBP -0.7241`, `SYUA +0.5131`) | Ranks `#1` of 97 ProteinGym v1.3 models strictly on this 3-assay subset (beating `ProSST-2048` `0.5247`); full-length `ZS_Additive` reaches `0.5382`. |
| **All 217 ProteinGym v1.3 Assays** (`2,465,767` variants, `88.6 s` CPU) | Signed Spearman **`+0.1254`** (`\|ρ\| = 0.1582`; Stability `+0.209`, Expression `+0.165`, Transmembrane `n=6` **`+0.340`**) | Pure physics matches `ESM2-650M` (`+0.345`) on membrane helices with zero evolutionary data. |
| **Zero-Shot Orthogonal pLM Fusion** (ungated `+0.2 z`) | Lifts `ESMC-600M` `0.4052 → 0.4159` (**`+0.0107 ± 0.0019`**, `5.5σ`, `161/217` wins), `ESM2-650M` `0.4137 → 0.4239`, `GEMME` `0.4547 → 0.4599` | Driven by `+0.035–0.041` stability gains with zero DMS training labels. |
| **AlphaFold2 pLDDT Confidence-Gated Fusion** | Positive all-217 point shifts on `6/6` baselines (`3/6` grouped 95% CIs strictly `> 0`: `ESMC-600M`, `GEMME`, `ESM2-650M`; `3/6` crossing zero: `VenusREM`, `ProSST-2048`, `VespaG`) | Sets zero physics weight at high confidence (`pLDDT ≥ 75`), preserving folded cores (`pLDDT ≥ 85`, `Δρ = −0.0003`). |
| **C++20 CALVADOS-2 Compaction (`R_g`)** | **RMSE `0.2227 nm`** (`r = 0.9849`, `ρ = 0.9205`) on Tesei (2023) 67-IDP SAXS/NMR set | Live PED audit reported in [`RESULTS.md`](./RESULTS.md). |

---

## Verify Locally

Run these commands from `idp-ensemble-nucleation/`:

```bash
# Run all 6 automated scale-provenance, force-consistency & zero-leakage checks
python3 tests/verify_all.py

# Optional: rebuild the C++20 CALVADOS-2 simulator and rerun the full benchmark
mkdir -p bin
clang++ -std=c++20 -O3 -march=native -pthread src/calvados2_sim.cpp -o bin/calvados2_sim
python3 src/run_full_benchmark.py
```

---

## Technical Details & Citation

<details>
<summary><strong>Links, Directory Layout &amp; BibTeX Citation (Concept DOI)</strong></summary>

| Resource | Link |
|---|---|
| **Preprint (Concept DOI)** | [`https://doi.org/10.5281/zenodo.24708774`](https://doi.org/10.5281/zenodo.24708774) |
| **Live Web Tool & Repo** | [thermoidp.com](https://thermoidp.com) · [`ChimdinduDenalexOrakwue/thermoidp`](https://github.com/ChimdinduDenalexOrakwue/thermoidp) |
| **ProteinGym v1.3 Links** | [PR #135](https://github.com/OATML-Markslab/ProteinGym/pull/135) · [Issue #136](https://github.com/OATML-Markslab/ProteinGym/issues/136) · [Release `thermo-idp-proteingym-v1.3`](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/thermo-idp-proteingym-v1.3) · [`RESULTS.md`](./RESULTS.md) |

```text
idp-ensemble-nucleation/
├── README.md                 # Plain-English guide & citation
├── RESULTS.md                # Full tables & ablations
├── src/
│   ├── calvados2_sim.cpp     # C++20 CALVADOS-2 Langevin + Zwanzig FEP engine
│   ├── idp_nucleation_model.py # Training-free statistical-mechanical scorer
│   └── run_full_benchmark.py # Full Rg, zero-shot, LOPO & sensitivity suite
├── data/                     # Locked ProteinGym v1.3 CSVs, Tesei 67 & PED 14
├── results/                  # CALVADOS-2 outputs & benchmark_summary.json
└── tests/verify_all.py       # 6-part verification & scale-integrity suite
```

```bibtex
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

**Author:** Chimdindu Denalex Orakwue ([ORCID: 0009-0003-9851-042X](https://orcid.org/0009-0003-9851-042X)) · **License:** [MIT License](../LICENSE).
