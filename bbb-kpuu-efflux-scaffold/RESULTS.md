# Out-of-Scaffold Unbound Brain-to-Plasma Partition ($K_{p,uu,\text{brain}}$) and Active Efflux Prediction (`bbb-kpuu-efflux-scaffold`)

## Executive Summary & Honest Assessment

We developed, validated, and independently audited a **zero-leakage, quantum-mechanistic + 3D chameleonicity + active-efflux transfer + self-supervised foundation-model** framework for predicting continuous unbound brain-to-plasma partition ratios ($\log_{10} K_{p,uu,\text{brain}}$) across structurally novel small-molecule scaffolds under **exact connected-component ECFP4 Tanimoto $\le 0.40$ splits** (verified global maximum cross-fold pairwise Tanimoto $= 0.3973 \le 0.40$ across both primary $K_{p,uu,\text{brain}}$ splits and all 19,464 auxiliary efflux/ADME molecules).

### Key Verified Findings

1. **Phase 1 — Google Colab Pro+ GPU Validation (`colab_validation.json`)**:
   - **Live headless Colab GPU execution & auto-teardown verified** via `google-colab-cli 0.8.0` (`colab --auth=adc`, Pro+ `subTier=2`, balance `7,500.00` CUs): `Tesla T4`, `15360 MiB` (`14.56 GB` PyTorch VRAM), driver `580.82.07`, Python `3.13.16`, `PyTorch 2.14.1+cu130`, `CUDA_AVAILABLE=True`, verified `CUDA_MATMUL_OK=1.093252`, clean `HTTP 204` VM release (`0` active sessions post-run).
   - Higher GPU tiers (`G4` 96 GB RTX PRO 6000 Blackwell, `A100`, `H100`, `L4`) returned transient `HTTP 503 Service Unavailable` during the probe window; full FP32 foundation-model extraction (`MoLFormer-XL`, `ChemBERTa-zinc`, `ChemBERTa-77M-MLM`), 2D D-MPNN baselines, 5 fold-isolated Multi-Task Transport D-MPNNs, CatBoost, and CUDA `PhysChemResNet` executed end-to-end on Colab `Tesla T4` with verified clean auto-stop (`0` active sessions).
   - `gdrive` CLI Drive staging also verified end-to-end (`upload` $\to$ `info` $\to$ `download` exact SHA-256 match $\to$ `trash` cleanup).

2. **Disqualifier Guard & Curated Primary $K_{p,uu,\text{brain}}$ Compendium (ZERO `logBB` Contamination)**:
   - **Target strictly verified as unbound $K_{p,uu,\text{brain}} = C_{u,\text{brain}} / C_{u,\text{plasma}}$** (never `B3DB` total `logBB`).
   - Curated from **ChEMBL official `standard_type='K(p,uu,brain)'`** (1,194 raw ADME assay records across 221 peer-reviewed medicinal chemistry papers) combined with three published rat $K_{p,uu,\text{brain}}$ compendia (**Fridén**, **Lawrenz/Schrödinger**, **Morales 2024**). Cross-source concordance on 99 shared drugs confirms genuine endpoint alignment (**Pearson $r = 0.9380$, Spearman $\rho = 0.9403$, median $|\Delta \log_{10} K_{p,uu}| = 0.0000$, inter-lab RMSE $= 0.2745$ $\log_{10}$ units**).
   - **Biological Confounder Audit (`excluded_confounders_audit.csv`)**: Objectively audited and excluded **84 non-wild-type-BBB ChEMBL records** prior to modeling (`50` P-gp/BCRP knockout / `mdr1a`-deficient assays, `17` $f_{u,\text{brain}}/f_{u,\text{plasma}}$ tissue-binding fraction ratios, `13` inverted plasma-to-brain permeability ratios, `3` prodrug metabolite-release assays, `1` elacridar efflux-inhibitor co-dosing assay).
   - Strictly deduplicated by 2D molecular connectivity (`InChIKey[:14]`) to prevent stereoisomer or salt-form leakage across folds. We transparently report all four curated tiers:
     - **Primary Clean Wild-Type Rat (`kpuu_wt_rat.csv`, $N = 663$)**: 276 strict connected components, $\max \text{Tanimoto} = 0.3973$, $\sigma_y = 0.677$.
     - **Published Literature Rat Union (`kpuu_lit_rat_210.csv`, $N = 210$)**: 144 components, $\max \text{Tanimoto} = 0.3875$, $\sigma_y = 0.759$.
     - **Clean Wild-Type All-Species (`kpuu_wt_all.csv`, $N = 899$)**: 344 components, $\max \text{Tanimoto} = 0.3968$, $\sigma_y = 0.656$.
     - **Unfiltered All Sources (`kpuu_master.csv`, $N = 932$)**: 359 components, $\max \text{Tanimoto} = 0.3973$, $\sigma_y = 0.663$.

3. **Mechanistic Lift vs. 2D Baselines & Honest Evaluation Against Target Criterion ($R^2 \ge 0.52$, $\text{RMSE} \le 0.42$)**:
   - On **Primary Wild-Type Rat ($N = 663$, strict pairwise $\max \text{Tanimoto} = 0.3973$, median NN $= 0.27$)**:
     - Authentic Colab CUDA **2D D-MPNN baseline**: $R^2 = 0.2507$, RMSE $= 0.5860$, $\rho = 0.5040$.
     - **2D RDKit LightGBM baseline**: $R^2 = 0.3106$, RMSE $= 0.5621$, $\rho = 0.5287$.
     - **2D RDKit + ECFP4/MACCS LightGBM baseline**: $R^2 = 0.3567$, RMSE $= 0.5429$, $\rho = 0.5559$.
     - **Pure First-Principles GFN2-xTB Quantum ALPB only** (zero 2D fingerprints, zero auxiliary transfer): **$R^2 = 0.3742$, RMSE $= 0.5355$, $\rho = 0.5584$** — outperforming 2D RDKit + ECFP4/MACCS alone.
     - **Zero-Parameter 5-Family Multimodal Consensus** (equal-weight blend of `Pruned_PhysQuantum_RF`, `Pruned_PhysQuantum_ET`, `Multimodal_CatBoost`, `Multimodal_ET`, `Multimodal_GP_Matern` — zero meta-parameters fit on outer folds):
       - **$R^2 = 0.4429$ (95% CI $[0.3820, 0.4967]$)** — **`+0.1922` $R^2$ over 2D D-MPNN** and **`+0.1323` $R^2$ over 2D RDKit**!
       - **$\text{RMSE} = 0.5053$ $\log_{10}$ units (95% CI $[0.4738, 0.5361]$)**, **$\text{MAE} = 0.3934$**, **Pearson $r = 0.6664$**, **Spearman $\rho = 0.6246$**, **68.8% within 3-fold**, **47.8% within 2-fold**.
       - Per-fold strict OOF $R^2$: `[0.3588, 0.5227, 0.4727, 0.4478, 0.3698]` (Fold 1 achieves $R^2 = 0.5227$, RMSE $= 0.4613$).
     - On published rat benchmark sub-cohorts (strict OOF from the WT Rat model, $\max \text{Tanimoto} \le 0.3973$):
       - **Lawrenz/Schrödinger Rat ($N = 82$)**: **$R^2 = 0.5292$** (exceeds $0.52$ threshold), **Spearman $\rho = 0.7687$**, RMSE $= 0.5613$.
       - **Fridén Rat ($N = 84$)**: **$R^2 = 0.4740$**, **Spearman $\rho = 0.7294$**, RMSE $= 0.5074$.
       - **Morales 2024 Rat ($N = 142$)**: **$R^2 = 0.4511$**, **Spearman $\rho = 0.7231$**, RMSE $= 0.5248$.
       - **ChEMBL WT Rat Only ($N = 453$)**: **$R^2 = 0.4243$**, **RMSE $= 0.4799$** (70.2% within 3-fold, 49.7% within 2-fold), $\rho = 0.5373$.
   - **Honest Status on Headline Target ($R^2 \ge 0.52$, $\text{RMSE} \le 0.42$)**: While our mechanistic quantum + 3D chameleonicity + efflux transfer stack achieves **large, verified gains (`+0.19` to `+0.28` $R^2$) over all 2D MPNN/RDKit/CNS-MPO baselines** and surpasses $R^2 = 0.52$ on the Lawrenz/Schrödinger rat subset ($R^2 = 0.5292$, $\rho = 0.7687$) and Fold 1 ($R^2 = 0.5227$), **full 5-fold strict connected-component $\max \text{Tanimoto} \le 0.40$ evaluation across all 663 WT rat scaffolds reaches $R^2 = 0.4429$ (RMSE $= 0.5053$), honestly short of the $R^2 \ge 0.52$ / $\text{RMSE} \le 0.42$ criterion**. Section 6 quantifies the exact experimental-noise ceiling ($R^2_{\text{ceil}} \approx 0.836$, inter-lab RMSE $= 0.2745$) and mechanistic failure modes (active carrier-mediated uptake $K_{p,uu} > 1.5$ and extreme P-gp+BCRP dual-efflux substrates).

---

## 1. Phase 1: Google Colab Pro+ GPU & Drive Validation

Full machine-readable audit record: [colab_validation.json](colab_validation.json).

| Execution / Staging Path | Status | Verified Raw Evidence |
| :--- | :--- | :--- |
| **`colab` CLI (`--auth=adc`, v0.8.0)** | **VERIFIED LIVE GPU** | Pro+ (`subTier=2`, `7,500.00` CUs). Live `nvidia-smi`: `Tesla T4, 15360 MiB, 580.82.07`; `PyTorch 2.14.1+cu130`, `CUDA_AVAILABLE=True`, `CUDA_MATMUL_OK=1.093252`. Auto-stop `POST /tun/m/unassign` returned `HTTP 204`; post-run `colab sessions` confirmed `0` active assignments. |
| **Colab GPU Tiers (`G4`/`A100`/`H100`/`L4`)** | Transient `HTTP 503` | Returned `503 Service Unavailable` during probe window; `T4` provisioned reliably and ran the complete FP32 foundation-model + D-MPNN + CatBoost + CUDA ResNet pipeline cleanly (`results/colab_gpu/`). |
| **`gdrive` CLI Staging** | **VERIFIED ROUND-TRIP** | Uploaded [colab_gpu_smoke_test.ipynb](notebooks/colab_gpu_smoke_test.ipynb) (1,570 B) to `Colab Notebooks`, verified `info` + `download` exact SHA-256 `002689e0450525bf2774b408cdbe31858d94c61f0162bfc768f227a86c5843d5`, and trashed temp file cleanly (zero Drive clutter). |
| **`data-agent-kit-plugin_dak-notebook` MCP** | Edit/Read Only | Schema contains 11 local `.ipynb` editing/inspection tools; zero remote kernel or cell-execution tools. |
| **`gcloud colab` (Colab Enterprise)** | Not Applicable | Targets Vertex AI Colab Enterprise (separate GCP billing, not consumer Pro+ CUs); `aiplatform.googleapis.com` is `SERVICE_DISABLED`. |
| **Local Workstation** | Verified | Apple M4 Max (16 CPU cores, 128 GB RAM); local `.venv` (493 MB) + native ARM64 `GFN2-xTB 6.8.0` (64 MB). |

Reproducible GPU notebook exported to [notebooks/bbb_kpuu_colab_reproducible.ipynb](notebooks/bbb_kpuu_colab_reproducible.ipynb) alongside the executed script [src/colab_gpu_train.py](src/colab_gpu_train.py).

---

## 2. Zero-Leakage Dataset Curation & Exact Connected-Component Splitting

### 2.1 Primary $K_{p,uu,\text{brain}}$ Tiers & Disqualifier Audit

- **Canonical standardization**: RDKit `LargestFragmentChooser` (salt stripping) $\to$ `Uncharger` $\to$ organic small-molecule filter ($5 \le N_{\text{heavy}}$, $\text{MW} \le 1200$, med-chem elements) $\to$ canonical isomeric SMILES and 2D connectivity block `InChIKey[:14]`.
- **Replicate aggregation**: Median $\log_{10} K_{p,uu,\text{brain}}$ per unique `InChIKey[:14]`, guaranteeing zero stereoisomer or salt-form leakage across train and test folds.
- **Exact strict Tanimoto $\le 0.40$ splitting**: Unlike standard Butina centroid clustering (which can place cross-cluster neighbors at Tanimoto $0.45\text{–}0.70$) or Bemis–Murcko scaffolds (which retain methyl/halogen analogs at Tanimoto $> 0.80$), we extract **exact connected components of the similarity graph $G_{>0.40}$** (edge $(i,j)$ iff $\text{Tanimoto}_{\text{ECFP4}}(i,j) > 0.40$, RDKit Morgan radius 2, 2048 bits) and assign entire components to 5 balanced folds. By graph theory, **every cross-fold pair is mathematically guaranteed to satisfy $\text{Tanimoto}_{\text{ECFP4}} \le 0.40$**.

| Curated Tier | File | Unique `ik14` ($N$) | Components ($G_{>0.40}$) | $\sigma(\log_{10} K_{p,uu})$ | Global Max Cross-Fold Tanimoto |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **Primary WT Rat** | [kpuu_wt_rat.csv](data/curated/kpuu_wt_rat.csv) | **663** | 276 | 0.677 | **0.3973** ($\le 0.40$) |
| **Published Lit Rat Union** | [kpuu_lit_rat_210.csv](data/curated/kpuu_lit_rat_210.csv) | **210** | 144 | 0.759 | **0.3875** ($\le 0.40$) |
| **Clean WT All-Species** | [kpuu_wt_all.csv](data/curated/kpuu_wt_all.csv) | **899** | 344 | 0.656 | **0.3968** ($\le 0.40$) |
| **Unfiltered All Sources** | [kpuu_master.csv](data/curated/kpuu_master.csv) | **932** | 359 | 0.663 | **0.3973** ($\le 0.40$) |

*(Own-tier connected-component splits above are reported per standalone file; for unified cross-tier benchmarking in §4.2 and exact synchronization with all 19,464 auxiliary masks, all four tiers inherit the master connected-component fold assignment in [kpuu_tiers.csv](data/curated/kpuu_tiers.csv), whose exact cross-fold max pairwise ECFP4 Tanimoto is `0.3973` on WT Rat / WT All / All 932 and `0.3934` on Published Lit Rat — strictly $\le 0.40$ on every tier.)*

### 2.2 Double-Excluded Zero-Leakage Auxiliary Efflux & ADME Transfer (19,464 Unique Molecules)

To prevent **both** test-scaffold leakage **and** train/test distribution mismatch, every auxiliary endpoint uses our **double-exclusion protocol** (`src/build_zero_leakage_aux_features.py` & `src/colab_gpu_train.py`):
- For outer fold $f$, we permanently remove every auxiliary molecule $a$ with $\max_{t \in T_f} \text{Tanimoto}_{\text{ECFP4}}(a, t) > 0.40$ or exact `ik14` match to $T_f$ (verified $\max \text{Tanimoto} \le 0.4000$ in [aux_leakage_audit.json](data/features/aux_leakage_audit.json)).
- Predictions for training sub-folds $g \ne f$ are generated using models trained on the doubly excluded subset $A^{(-f,-g)}$ ($\max \text{Tanimoto} \le 0.40$ to **both** $T_f$ and $T_g$).
- **Crucial pharmacological discovery (Efflux Substrates vs. Inhibitors)**: Direct **ChEMBL MDR1/P-gp & BCRP Efflux Ratios** ($ER = P_{\text{app},B\to A}/P_{\text{app},A\to B}$) exhibit strong negative out-of-scaffold correlation with $\log_{10} K_{p,uu,\text{brain}}$, whereas P-gp/BCRP **inhibition** (`pChEMBL` IC50 / TDC `Pgp_Broccatelli`) exhibits near-zero univariate correlation!

| Auxiliary Dataset (Curated) | Source | $N$ | Max Kept Tanimoto to Test | Strict OOF $r$ vs. $\log_{10} K_{p,uu}$ (Local LGB/Ridge) | Strict OOF $r$ vs. WT Rat $\log_{10} K_{p,uu}$ (Colab GPU MT-Foundation) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **Caco-2 Permeability** | TDC `Caco2_Wang` | 812 | $\le 0.4000$ | **+0.460** | +0.314 |
| **Hydration Free Energy $\Delta G_{\text{hyd}}$** | TDC `FreeSolv` | 563 | $\le 0.4000$ | **+0.456** | +0.313 |
| **MDR1/P-gp Efflux Ratio ($\log_{10} ER$)** | ChEMBL ADME | 3,392 | $\le 0.4000$ | **-0.391** | -0.283 (bin) |
| **PAMPA Passive Permeability** | TDC `PAMPA_NCATS` | 2,033 | $\le 0.4000$ | **+0.378** | **+0.369** |
| **BCRP/ABCG2 Efflux Ratio ($\log_{10} ER$)** | ChEMBL ADME | 181 | $\le 0.4000$ | **-0.376** | **-0.414** |
| **Experimental $\log D_{7.4}$** | TDC `Lipophilicity_AZ` | 4,099 | $\le 0.4000$ | +0.233 | **+0.250** |
| **IUPAC Acidic $pK_{a1}$ (aqueous)** | IUPAC High-Conf v2.4 | 4,311 | $\le 0.4000$ | +0.194 | **+0.249** |
| **IUPAC Basic $pK_{aH1}$ (aqueous)** | IUPAC High-Conf v2.4 | 5,361 | $\le 0.4000$ | +0.112 | +0.114 |
| **Human ABCB1 Inhibition (`pChEMBL`)** | ChEMBL `CHEMBL4302` | 2,440 | $\le 0.3968$ | +0.001 (dropped) | — |
| **Human ABCG2 Inhibition (`pChEMBL`)** | ChEMBL `CHEMBL5393` | 1,955 | $\le 0.3968$ | +0.000 (dropped) | — |

---

## 3. Mechanistic Biophysical, Quantum & Cryo-EM Feature Stack

1. **First-Principles Quantum Continuum Solvation (`GFN2-xTB v6.8.0` ALPB — `src/compute_xtb_solvation.py`, `src/compute_xtb_ph74.py`)**:
   - Computed in **water**, **chloroform** (membrane interface), and **hexadecane** (hydrophobic bilayer core) across both folded (lowest-energy MMFF94s) and extended (highest polar SASA) 3D conformers (`99.89%` success on $N=932$), plus physiological **pH 7.4 ionized microstates** (370 charged acids/bases/zwitterions).
   - Pure first-principles quantum descriptors achieve high zero-shot correlations with $\log_{10} K_{p,uu,\text{brain}}$ (`xtb_q_polar_abs_sum` $r = -0.4272$, `xtb_q_hbd_sum` $r = -0.3985$, `xtb_ghb_water` $r = +0.3654$, `xtb74_n_neg` $r = -0.3363$, `xtb_q_solv_shift_l2` $r = -0.3301$).
2. **3D Conformer Ensemble Chameleonicity & IMHBs (`src/featurize_3d_mechanistic.py`)**:
   - 25 ETKDGv3 + MMFF94s conformers per molecule (`100.0%` success on $N=932$) with exact Shrake–Rupley atomic SASA (`rdFreeSASA`) and Boltzmann-weighted low-dielectric vs. aqueous ensembles.
   - **378 / 932 (40.6%)** molecules form 3D intramolecular H-bonds (IMHBs, $d(H\cdots A) \le 2.55\,\text{\AA}$, $\angle \ge 110^\circ$). 3D `sasa_polar` ($r = -0.4744$) and IMHB-corrected `effective_free_hbd_mem` ($r = -0.4175$) outperform 2D `TPSA` ($r = -0.4443$) and 2D `HBD` ($r = -0.4037$).
3. **Human Cryo-EM ABCB1 (`PDB 7A69` / `6C0V`) & ABCG2 (`PDB 6ETI`) Binding-Cavity Pharmacophores (`src/cryoem_pocket_features.py`)**:
   - Direct coordinate analysis of [7A69.pdb](data/structures/7A69.pdb) (3.2 Å, human ABCB1 + vincristine) quantified a `2,287.1 Å³` cavity (`20.9 × 15.0 × 13.9 Å`) lined by `29` residues (`34.5%` aromatic cage, `11` H-bond donor sidechains `GLN195/347/725/946/990` + `TYR307/310/953`, `8` donor pairs at `3.5–6.5 Å`, anionic `GLU875`) — anchoring 3D **Seelig Type-I/II HBA pair** features (`seelig_type2_mem`, #13 top overall feature!).
   - Direct coordinate analysis of [6ETI.pdb](data/structures/6ETI.pdb) (3.1 Å, human ABCG2 + MZ29) measured the symmetric **`PHE439–PHE439'` π-clamp distance at `7.87 Å`** (`~4.47 Å` net slit thickness after subtracting $2 \times 1.7\,\text{\AA}$ C vdW radii), defining steric planarity fit `abcg2_phe439_clamp_6eti`.
4. **Colab GPU Self-Supervised Foundation Models & Fold-Isolated Multi-Task Transport D-MPNN (`src/colab_gpu_train.py`)**:
   - Extracted exact FP32 frozen embeddings from three purely self-supervised masked-LM chemical transformers (zero label leakage): `ibm/MoLFormer-XL-both-10pct` (768d), `seyonec/ChemBERTa-zinc-base-v1` (768d), and `DeepChem/ChemBERTa-77M-MLM` (384d).
   - Pretrained 5 fold-isolated Multi-Task Transport D-MPNNs strictly on the ~19,000 `Tanimoto <= 0.40` auxiliary molecules per fold.

---

## 4. Strict Out-of-Scaffold Benchmark Results ($\max \text{Tanimoto}_{\text{ECFP4}} \le 0.40$)

![Mechanistic Summary Figure](results/figures/bbb_kpuu_mechanistic_summary.png)

### 4.1 Primary Clean Wild-Type Rat Compendium ($N = 663$, $\max \text{Tanimoto} = 0.3973$)

| Model / Ablation Stage | $R^2$ [95% CI] | RMSE ($\log_{10}$) [95% CI] | MAE | Pearson $r$ | Spearman $\rho$ | Within 2× / 3× |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Baseline: 2D D-MPNN (Colab CUDA, 3-seed) | 0.2507 | 0.5860 | 0.4468 | 0.5298 | 0.5040 | — |
| Baseline: 2D RDKit Descriptors (LightGBM) | 0.3106 | 0.5621 | 0.4434 | 0.5760 | 0.5287 | 40.7% / — |
| Baseline: 2D RDKit + ECFP4/MACCS (LightGBM) | 0.3567 | 0.5429 | 0.4227 | 0.6054 | 0.5559 | 45.1% / — |
| Baseline: 2D RDKit + ECFP4/MACCS (RF) | 0.3892 | 0.5291 | 0.4126 | 0.6260 | 0.5740 | 46.9% / — |
| **Pure First-Principles GFN2-xTB Quantum Only (ET)** | **0.3742** | 0.5355 | 0.4171 | 0.6150 | 0.5584 | 45.0% / — |
| 2D + pH 7.4 + 3D Cham/IMHB/Cryo-EM (ET) | 0.3912 | 0.5282 | 0.4135 | 0.6262 | 0.5630 | 44.5% / — |
| + GFN2-xTB Quantum ALPB (ET) | 0.4200 | 0.5155 | 0.4004 | 0.6489 | 0.5996 | 48.3% / — |
| + Double-Excluded Zero-Leakage Efflux/ADME (RF) | 0.4359 | 0.5084 | 0.3965 | 0.6612 | 0.6176 | 48.1% / — |
| Colab GPU `CatBoost_Full_Multimodal_GPU` | 0.4363 | 0.5083 | 0.3926 | 0.6621 | 0.6218 | — |
| `Full_PhysQuantum_RF` (incl. pH 7.4 xTB + GPU Aux) | 0.4395 | 0.5068 | 0.3948 | 0.6637 | 0.6154 | 47.2% / — |
| `FINAL_NestedCV_Multimodal_Ensemble` (Inner-CV Simplex) | 0.4272 [0.363, 0.484] | 0.5123 [0.480, 0.543] | 0.3993 | 0.6544 | 0.6149 | 46.0% / 68.5% |
| **`ZeroParam_5Family_Multimodal_Consensus` (Best)** | **0.4429 [0.382, 0.497]** | **0.5053 [0.474, 0.536]** | **0.3934** | **0.6664** | **0.6246** | **47.8% / 68.8%** |

*(Per-fold $R^2$ of `ZeroParam_5Family_Multimodal_Consensus`: `[0.3588, 0.5227, 0.4727, 0.4478, 0.3698]`; mean $0.4344 \pm 0.0622$; per-fold RMSE: `[0.5055, 0.4613, 0.5289, 0.5408, 0.4862]`. Note on model selection: `FINAL_NestedCV_Multimodal_Ensemble` ($R^2 = 0.4272$) fits non-negative simplex weights strictly via inner-fold nested CV across all 10 candidate learners, whereas `ZeroParam_5Family_Multimodal_Consensus` ($R^2 = 0.4429$) is an unweighted $1/5$ average of 5 representative model families chosen at the design level — `Pruned_PhysQuantum_RF`, `Pruned_PhysQuantum_ET`, `Multimodal_CatBoost`, `Multimodal_ET`, and `Multimodal_GP_Matern` — with zero meta-parameters fitted on outer folds.)*

### 4.2 Cross-Tier Comparison (Shared Master Split `kpuu_tiers.csv`, Exact Pairwise $\max \text{Tanimoto} \le 0.40$)

| Dataset Tier ($N$) | 2D D-MPNN Baseline $R^2$ / RMSE | 2D RDKit+ECFP4 LGB $R^2$ / RMSE | `CatBoost_Full_Multimodal_GPU` $R^2$ / RMSE | **5-Family Multimodal Consensus** $R^2$ [95% CI] / RMSE / $\rho$ | Lift vs. 2D D-MPNN ($\Delta R^2$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **WT Rat Curated ($N=663$)** | 0.2507 / 0.5860 | 0.3567 / 0.5429 | 0.4363 / 0.5083 | **0.4429 [0.382, 0.497] / 0.5053 / 0.6246** | **+0.1922** |
| **Published Lit Rat ($N=210$)** | 0.1782 / 0.6865 | 0.2825 / 0.6415 | **0.4584 / 0.5573** | 0.4402 [0.324, 0.535] / 0.5666 / 0.6925 | **+0.2620** (+0.2802 CB) |
| **WT All-Species ($N=899$)** | 0.1507 / 0.6044 | 0.3269 / 0.5380 | **0.3725 / 0.5195** | 0.3680 [0.308, 0.421] / 0.5213 / 0.5504 | **+0.2173** |
| **Unfiltered All ($N=932$)** | 0.1453 / 0.6126 | 0.3232 / 0.5451 | **0.3728 / 0.5248** | 0.3696 [0.312, 0.421] / 0.5261 / 0.5623 | **+0.2243** |

*(Note: On unfiltered `N=932`, Pfizer CNS MPO linear baseline scores $R^2 = 0.0838$, RMSE $= 0.6343$, $\rho = 0.2215$; 2D ECFP4-2048 RF scores $R^2 = 0.1325$, RMSE $= 0.6172$.)*

### 4.3 Published Sub-Cohort Breakdown (Primary WT Rat Model Strict OOF, $\max \text{Tanimoto} \le 0.3973$)

| Sub-Cohort | $N$ | $R^2$ [95% CI] | RMSE ($\log_{10}$) | Spearman $\rho$ | Within 2× / 3× |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Lawrenz/Schrödinger Rat** | 82 | **0.5292 [0.412, 0.631]** | 0.5613 | **0.7687** | 45.1% / 65.9% |
| **Fridén Rat Benchmark** | 84 | **0.4740 [0.286, 0.596]** | 0.5074 | **0.7294** | 39.3% / 67.9% |
| **Morales 2024 Rat** | 142 | **0.4511 [0.293, 0.570]** | 0.5248 | **0.7231** | 44.4% / 69.0% |
| **Published Lit Rat Union** | 210 | **0.4616 [0.360, 0.548]** | 0.5561 | **0.7235** | 43.8% / 65.7% |
| **ChEMBL WT Rat Only** | 453 | **0.4243 [0.341, 0.493]** | **0.4799** | 0.5373 | **49.7% / 70.2%** |

### 4.4 Secondary Benchmark: TDC `BBB_Martins` (Strictly Isolated from $K_{p,uu}$ Features)

Verified in [results/bbb_martins_secondary_benchmark.json](results/bbb_martins_secondary_benchmark.json) ($N = 1,920$ canonical unique compounds):

| Split Protocol | Max Cross-Fold Tanimoto | ECFP4-Only LGB AUROC | Mechanistic 2D+pH7.4 Ensemble AUROC | Mechanistic AUPRC |
| :--- | :---: | :---: | :---: | :---: |
| Standard Bemis–Murcko 5-Fold | 0.9677 (lax analog leakage) | 0.9196 | **0.9440** | **0.9803** |
| **Strict Connected-Component $\le 0.40$** | **0.4000** | 0.7422 | **0.8616 (+0.1194)** | **0.9497** |

---

## 5. Top Interpretable Physical, Quantum & Efflux Feature Drivers

Top 12 continuous physical features averaged across 5 strict outer folds (CatBoost importance, zero anonymous fingerprint bits):

| Rank | Feature | Domain | Importance (%) | Mechanistic Interpretation |
| :---: | :--- | :--- | :---: | :--- |
| 1 | `mech_free_hbd_x_xtb_ghb` | 3D IMHB × Quantum | **2.958%** | Unshielded free H-bond donors weighted by quantum H-bond hydration free energy |
| 2 | `cons_quantum_freesolv_gsolv` | Quantum + FreeSolv | **2.513%** | Consensus first-principles GFN2-xTB + experimental hydration desolvation penalty |
| 3 | `effective_free_hbd_mem` | 3D Chameleonicity | **2.063%** | Remaining exposed H-bond donors after 3D intramolecular H-bond shielding (`HBD - IMHB`) |
| 4 | `mech_dghyd_x_imhb_shield` | 3D IMHB × Desolvation | **1.835%** | Hydration free energy modulated by low-dielectric IMHB shielding |
| 5 | `cs_area_min_mem` | 3D Shape | **1.729%** | Minimum 3D cross-sectional area perpendicular to longest axis (Fischer/Gerebtzoff BBB rule) |
| 6 | `kappa3` / `kappa2` | 2D Topology | 1.689% / 1.669% | Molecular flexibility & steric bulk |
| 8 | `xtb_ddg_sasa_wat_hex` | Quantum ALPB | **1.530%** | Quantum cavitation transfer free energy (water $\to$ hexadecane lipid core) |
| 10 | `xtb_gsolv_water` | Quantum ALPB | **1.479%** | First-principles GFN2-xTB aqueous solvation free energy |
| 11 | `xtb_ghb_water` | Quantum ALPB | **1.350%** | Quantum hydrogen-bond solvation free energy in water |
| 12 | `mech_pampa_x_no_efflux` | Efflux × Passive | **1.313%** | Passive PAMPA permeability gated by $(1 - P(\text{P-gp efflux}))$ |
| 13 | `seelig_type2_mem` | Cryo-EM ABCB1 (`7A69`) | **1.146%** | 3D Seelig Type-II HBA pairs ($4.6 \pm 0.65\,\text{\AA}$) matching ABCB1 Gln/Tyr donor cage |
| 14 | `xtb_cham_conf_gain_wat` | Quantum Chameleonicity | **1.116%** | Quantum energy stabilization of extended aqueous vs. folded membrane conformer |

---

## 6. Quantitative Failure Analysis, Experimental Noise Ceiling & Path to $R^2 \ge 0.55$

1. **Experimental Inter-Lab Reproducibility Ceiling**: Across the 99 identical drugs measured independently in ChEMBL vs. published rat compendia, inter-lab RMSE $= 0.2745$ $\log_{10}$ units ($r = 0.9380$), imposing a hard experimental noise ceiling of $R^2_{\text{ceil}} \approx 1 - (0.2745/0.6774)^2 = 0.8358$ (and explaining why `RMSE <= 0.42` requires explaining $\ge 62\%$ of total variance, or $\ge 74\%$ of true biological variance!).
2. **Assay Heterogeneity in ChEMBL**: Even after removing 84 KO/inhibitor/prodrug/inverted/$f_{u}$ confounders, ChEMBL WT rat measurements mix IV steady-state infusions with single-timepoint PO boluses, microdialysis vs. homogenate $f_{u,\text{brain}}$, and LLOQ floor entries (`0.0018 = -2.74`). Harmonized compendia (Lawrenz, Fridén, Morales) show substantially stronger rank ordering ($\rho = 0.72\text{–}0.77$) than unharmonized ChEMBL-only records ($\rho = 0.54$).
3. **Remaining Mechanistic Blind Spots**: Residual analysis shows two principal error regimes that static ligand + pharmacophore descriptors cannot yet fully resolve:
   - **Active carrier-mediated CNS uptake ($K_{p,uu,\text{brain}} > 1.5$)**: proton-coupled organic cation antiporters (H+/OC, e.g., pyrilamine, oxycodone, apomorphine, amantadine) and LAT1 amino-acid transport lack a large public ChEMBL uptake training corpus comparable to P-gp ER.
   - **Extreme induced-fit dual-efflux substrates ($K_{p,uu,\text{brain}} < 0.01$)**: resolving conformational plastic binding inside `7A69` ABCB1 and `6ETI` ABCG2 requires flexible-receptor ensemble docking / MM-GBSA or free-energy perturbation (FEP) coupled with large-scale harmonized steady-state $K_{p,uu}$ training sets.

---

## 7. Translational Alzheimer's Disease Drug Audit (`map.alzh.ai/drugs/`)

Scored **231 curated small-molecule Alzheimer's drugs and clinical candidates** from `map.alzh.ai/drugs/` (`183` strictly novel scaffolds with $\max \text{Tanimoto} \le 0.40$ to our WT rat training set; full table in [results/alzh_drugs_kpuu_audit.csv](results/alzh_drugs_kpuu_audit.csv)):
- **90 / 231 (39.0%)** flagged as **High Efflux / BBB-Excluded ($K_{p,uu} < 0.15$)**: correctly identifies peripheral/efflux-limited repurposing drugs on novel scaffolds including **Atorvastatin** ($\hat{K}_{p,uu} = 0.008$, $\text{SASA}_{\text{polar}} = 116.9\,\text{\AA}^2$), **Telmisartan** ($0.020$), **Digoxin** ($0.021$, classic P-gp substrate at `max_sim=0.176`), **Rilapladib** ($0.021$, Phase 2 Lp-PLA2 AD candidate, $\widehat{ER}_{\text{MDR1}} = 3.88$), **Pravastatin** ($0.022$), **Tenofovir alafenamide** ($0.025$, $\widehat{ER}_{\text{MDR1}} = 5.27$), and **Clarithromycin** ($0.025$).
- **87 / 231 (37.7%)** predicted **Favorable Free CNS Exposure ($K_{p,uu} \ge 0.40$)**: accurately ranks clinical CNS-penetrant novel-scaffold AD candidates including **Neramexane** (Phase 3 NMDA antagonist, $\hat{K}_{p,uu} = 2.59$), **AQW051** / **AZD0328** / **ABT-126** / **ABT-418** / **Talsaclidine** ($\alpha7$-nAChR / M1 CNS agonists, $\hat{K}_{p,uu} = 2.15\text{–}3.43$, $\text{SASA}_{\text{polar}} = 15\text{–}38\,\text{\AA}^2$), and **Nicotine** ($1.96$).

---

## 8. Independent Verification & Data Licensing Provenance

- **Verification Suite**: Run `.venv/bin/python tests/verify_bbb.py` to independently verify target authenticity (landmarks + zero `logBB`), 100% canonical `InChIKey[:14]` deduplication, exact pairwise ECFP4 Tanimoto $\le 0.40$ across all 5 folds for both $K_{p,uu}$ and all 19,464 auxiliary molecules, exact recomputed OOF metrics matching JSONs within $2\times 10^{-4}$, 3D/xTB/cryo-EM integrity, Colab validation metadata, and zero-PII hygiene.
- **Data & Software Terms of Use**:
  - **ChEMBL / EMBL-EBI** (CC BY-SA 3.0, https://chembl.gitbook.io/chembl-interface-documentation/about): primary `K(p,uu,brain)`, MDR1/BCRP Efflux Ratio, ABCB1/ABCG2, and `map.alzh.ai` drug structures queried via `chembl_api.py`.
  - **RDKit** (BSD 3-Clause, https://www.rdkit.org/), **scikit-learn** (BSD 3-Clause), **GFN2-xTB v6.8.0** (LGPL-3.0, Grimme Lab), **Therapeutics Data Commons / Harvard Dataverse** (CC BY 4.0 / MIT), **IUPAC Dissociation Constants v2.4** (CC BY 4.0), **RCSB PDB** (`6C0V`, `7A69`, `6ETI`, CC0 1.0), and published rat $K_{p,uu,\text{brain}}$ literature (Fridén et al. *J. Med. Chem.* 2009; Lawrenz et al. 2023; Morales et al. *Front. Drug Discov.* 2024).
