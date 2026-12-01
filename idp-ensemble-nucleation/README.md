# `idp-ensemble-nucleation`: ThermoIDP — Zero-Shot Biophysical Free-Energy Scoring, CALVADOS-2 Compaction & Disorder-Gated Orthogonal Fusion

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24708775.svg)](https://doi.org/10.5281/zenodo.24708775)

- **Technical Note (10 pp, ProteinGym v1.3 Benchmark & Orthogonal pLM Fusion):** [`https://doi.org/10.5281/zenodo.24708775`](https://doi.org/10.5281/zenodo.24708775) ([Zenodo Record 24708775](https://zenodo.org/records/24708775))
- **ProteinGym Integration:**
  - Pull Request: [OATML-Markslab/ProteinGym#135](https://github.com/OATML-Markslab/ProteinGym/pull/135)
  - Companion Benchmark Issue: [OATML-Markslab/ProteinGym#136](https://github.com/OATML-Markslab/ProteinGym/issues/136)
  - Precomputed All-217 Score Archive Release: [`thermo-idp-proteingym-v1.3`](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/thermo-idp-proteingym-v1.3) ([`ThermoIDP_v1_3_all217_scores.zip`](https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/download/thermo-idp-proteingym-v1.3/ThermoIDP_v1_3_all217_scores.zip), 56 MB, 217 CSVs, 2,465,767 mutants, SHA-256 `315b7d637f59c26b5eee66f30f168f179ab2ca81fa536f961b5abd00927c6f90`)
- **Target Benchmark:** [`alzh.ai/unsolved/idp-ensemble-nucleation`](https://alzh.ai/unsolved/idp-ensemble-nucleation)
- **Complete Quantitative & Ablation Report:** [`RESULTS.md`](./RESULTS.md)

---

## Overview

**ThermoIDP** (`IDP-Boltzmann` + C++20 CALVADOS-2) is a zero-parameter, CPU-only statistical-mechanical free-energy predictor built exclusively from published pre-DMS physical-chemistry scales (Wimley & White 1996 POPC interface & octanol transfer free energies; Kyte & Doolittle 1982; Chou & Fasman 1978; Pace & Scholtz 1998; Eisenberg hydrophobic moment; Debye–Hückel in-register stacking & core-coupled electrostatics), optionally coupled to a C++20 coarse-grained CALVADOS-2 Langevin + Zwanzig FEP engine.

### Verified Highlights

- **Disordered Amyloid / Self-Assembly Record (ProteinGym v1.3, 3 Locked Assays: `A4_HUMAN_Seuma_2022`, `TADBP_HUMAN_Bolognesi_2019`, `SYUA_HUMAN_Newberry_2020`):**
  - Excised-domain 3-macrostate + CALVADOS-2 (`ZS_3Macro_CG`, 0 DMS parameters): **mean $|\rho| = 0.5706$** (`A4 +0.4747`, `TADBP -0.7241`, `SYUA +0.5131`) — highest mean $|\rho|$ across all 97 ProteinGym v1.3 models (beating `#1 ProSST-2048` `0.5247` by `+0.0459`), with zero-shot 12-variant fAD AUROC `0.7193` and strict bitwise-verified LOPO `0.5638–0.5646`.
  - Switching-free robustness anchor (`ZS_Additive`, 0 DMS parameters): **mean $|\rho| = 0.5333$** on excised domains (`> 0.52` across all 14 structural perturbations) and **`0.5382`** on full-length ProteinGym sequences (`A4 +0.4055`, `TADBP -0.7145`, `SYUA +0.4945`). *(Negative sign on `TADBP` reflects Bolognesi et al. 2019's finding that solid aggregation protects yeast against toxicity.)*
- **Full ProteinGym v1.3 Benchmark (217/217 Assays, 2,465,767 Missense Variants, 88.6 s Single CPU):**
  - Official 2-level `ZS_Additive` aggregate: signed Spearman **`+0.1254`** (`|\rho| = 0.1582`, AUC `0.5639`, MCC `+0.0909`, NDCG `0.6035`, Top-10% Recall `0.0933`; Stability `+0.209`, Expression `+0.165`).
  - **Transmembrane / Membrane-Helix DMS (`n = 6`):** mean signed Spearman **`+0.340`**, matching `ESM2-650M` (`+0.345`) with zero evolutionary or structural data.
- **Zero-Shot Orthogonal pLM Fusion (0 DMS Labels, 217/217 Assays):**
  - **Sequence-only ungated (`z(pLM) + 0.2 · z(ThermoIDP)`):** lifts `ESMC-600M` `0.4052 → 0.4159` (**`+0.0107 ± 0.0019`**, `5.5σ`, `161/217` wins), `ESM2-650M` `0.4137 → 0.4239` (**`+0.0101 ± 0.0020`**, `5.2σ`, `154/217` wins), and `GEMME` `0.4547 → 0.4599` (**`+0.0052`**, `139/217` wins), driven by `+0.035–0.041` stability gains.
  - **Per-mutant AlphaFold2-pLDDT-gated fusion (`AF2Mut_corr`):** monotonically improves `6/6` diverse top baselines, lifting `#1 VenusREM` (`0.5182 → 0.5189`; Amyloid-3 `+0.509 → +0.551`; AF2 `<70 pLDDT` `+0.361 → +0.375`) and `ProSST-2048` (`0.5069 → 0.5075`; Amyloid-3 `+0.525 → +0.563`) while leaving folded globular cores (`pLDDT ≥ 85`, `n = 161`) untouched.
- **C++20 CALVADOS-2 Ensemble Compaction Verification:** Reproduces Tesei & Lindorff-Larsen (2023) 67-IDP SAXS/NMR $R_g$ at **RMSE `0.2227 nm`** (Pearson $r = 0.9849$, Spearman $\rho = 0.9205$), with independent live PED evaluation reported in [`RESULTS.md`](./RESULTS.md).

---

## Directory Layout & Local Verification

```text
idp-ensemble-nucleation/
├── README.md                      # This overview, ProteinGym links, and citation
├── RESULTS.md                     # Complete quantitative report, tables & ablations
├── src/
│   ├── calvados2_sim.cpp          # C++20 CALVADOS-2 Langevin + Zwanzig FEP engine
│   ├── idp_nucleation_model.py    # Zero-shot statistical-mechanical model (exact WW96 scales)
│   └── run_full_benchmark.py      # Full Rg, zero-shot, LOPO, sensitivity & epistasis suite
├── data/                          # Locked ProteinGym v1.3 DMS CSVs, baselines, Tesei 67 & PED 14
├── results/                       # CALVADOS-2 Rg outputs, WT FEP tables, benchmark_summary.json
└── tests/verify_all.py            # 6-part automated verification, scale-integrity & zero-leakage suite
```

```bash
# Run all 6 automated verification, primary-source Wimley-White scale, and bitwise zero-leakage checks
python3 tests/verify_all.py

# Optional: rebuild C++20 CALVADOS-2 engine and rerun the full benchmark suite
mkdir -p bin
clang++ -std=c++20 -O3 -march=native -pthread src/calvados2_sim.cpp -o bin/calvados2_sim
python3 src/run_full_benchmark.py
```

---

## Citation

If you use ThermoIDP, the C++20 CALVADOS-2 FEP engine, or the ProteinGym v1.3 orthogonal fusion results, please cite the Zenodo technical note:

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
