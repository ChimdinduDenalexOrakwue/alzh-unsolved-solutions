#!/usr/bin/env python3
"""Curate expanded zero-leakage (ECFP4 Tanimoto <= 0.40) ADME/Efflux/fu_brain auxiliary corpus
and multi-species (Rat, Mouse, Monkey, Human brain & CSF) Kp,uu validation datasets for bbb_kpuu_v2.

Strict Rules:
- 100% genuine continuous log10(Kp,uu,brain) & mechanistic ADME/efflux/binding endpoints ONLY.
- ZERO B3DB, ZERO logBB, ZERO binary BBB+/BBB- contamination.
- Exact pairwise ECFP4 (Morgan radius=2, 2048 bits) Tanimoto <= 0.40 masks per outer fold.
"""
import json
import math
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
CUR = ROOT / "data" / "curated"
V1_AUX = CUR / "v1_aux"

ALLOWED_ELEMENTS = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
LFC = rdMolStandardize.LargestFragmentChooser()
UNCHARGER = rdMolStandardize.Uncharger()
MFGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
THRESHOLD = 0.40


def standardize_smiles(smi: str):
    if not isinstance(smi, str) or not smi.strip():
        return None
    # Handle CXSMILES extended suffix "|...|"
    s = smi.strip().split()[0]
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return None
    try:
        mol = LFC.choose(mol)
        mol = UNCHARGER.uncharge(mol)
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    if mol.GetNumHeavyAtoms() < 5 or Descriptors.MolWt(mol) > 1200.0:
        return None
    if any(a.GetAtomicNum() not in ALLOWED_ELEMENTS for a in mol.GetAtoms()):
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True), Chem.MolToInchiKey(mol)[:14]


def detect_species_strict(desc: str) -> str:
    d = (desc or "").lower()
    if re.search(r"\b(rat|rats|sprague|wistar|han-wistar|long-evans)\b", d):
        return "rat"
    if re.search(r"\b(mouse|mice|cd-?1|icr|c57bl|c57|b6/j|b6|fvb|balb|nmri)\b", d) or "cd-1mouse" in d:
        return "mouse"
    if re.search(r"\bguinea pig\b", d):
        return "guinea_pig"
    if re.search(r"\b(monkey|cynomolgus|macaque)\b", d):
        return "monkey"
    if re.search(r"\b(dog|beagle)\b", d):
        return "dog"
    if re.search(r"\bhuman\b", d):
        return "human"
    if re.search(r"\b(pig|sheep|lambs?)\b", d):
        return "large_mammal"
    return "unspecified"


def check_biological_confounder(desc: str):
    d = (desc or "").lower()
    if re.search(r"\b(ko|knockout|knock-out|knock out|mdr1a/1b|mdr1a-deficient|bcrp1?/-/-|abcb1a mutant|deficient|null)\b", d):
        return "transporter_knockout"
    if re.search(r"\b(elacridar|zosuquidar|cyclosporin|tariquidar|gf120918|ko143|in presence of|co-admin|pretreated|pretreatment)\b", d):
        return "efflux_inhibitor_codose"
    if re.search(r"\b(prodrug|release of|metabolite|conversion in mouse)\b", d):
        return "prodrug_or_metabolite_release"
    if re.search(r"plasma to brain|plasma-to-brain|blood to brain|blood-to-brain", d) and not re.search(r"brain to plasma|brain-to-plasma|brain to blood|brain-to-blood", d):
        return "inverted_plasma_to_brain"
    if re.search(r"ratio of fraction unbound in brain to fraction unbound in plasma|ratio of unbound fraction in brain to plasma", d):
        return "fu_ratio_not_kpuu"
    if re.search(r"\b(tumor|glioma|xenograft|metastas|intracranial|gbm|cancer|orthotopic)\b", d):
        return "tumor_blood_tumor_barrier"
    if re.search(r"\b(csf|cerebrospinal)\b", d) and "brain" not in d:
        return "csf_not_brain"
    return None


def parse_sato_cell_median(s: str):
    if not s or s.strip().upper() in ("NA", "N/A", "-", ""):
        return np.nan
    # Extract all numeric floats separated by ';' or spaces
    nums = []
    for part in re.split(r"[;,\s]+", s.strip()):
        part = part.strip()
        if not part:
            continue
        try:
            v = float(part)
            if v > 0:
                nums.append(v)
        except ValueError:
            continue
    return float(np.median(nums)) if nums else np.nan


def resolve_name_pubchem(name: str):
    """Fetch canonical SMILES for a clinical drug name via PubChem PUG-REST."""
    clean = re.sub(r"\s*\([^)]*\)", "", name).strip()
    candidates = [name.strip(), clean]
    for q in candidates:
        if not q:
            continue
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(q)}/property/CanonicalSMILES,ConnectivitySMILES/JSON"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=15) as r:
                d = json.loads(r.read().decode())
            props = d.get("PropertyTable", {}).get("Properties", [])
            if props:
                smi = props[0].get("CanonicalSMILES") or props[0].get("ConnectivitySMILES")
                if smi:
                    std = standardize_smiles(smi)
                    if std is not None:
                        return std
        except Exception:
            continue
    return None


def curate_sato2021_multispecies(tiers_df: pd.DataFrame, kpuu_fps2048: list):
    """Parse Sato et al. (2021, AAPS J, PMC8175309) Table 2 multi-species Rat/Monkey/Human Kp,uu,brain & Kp,uu,CSF."""
    out_csv = CUR / "sato2021_multispecies.csv"
    if out_csv.exists():
        print(f"Loaded cached {out_csv.name}", flush=True)
        return pd.read_csv(out_csv)

    docx_path = RAW / "sato2021_moesm1.docx"
    zf = zipfile.ZipFile(docx_path)
    root = ET.fromstring(zf.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    tbl = root.findall(".//w:tbl", ns)[1]  # Table 2 (62 named clinical drugs)

    # Known local name -> SMILES lookup from literature CSVs (fast & exact)
    name_to_std = {}
    for fn in ("friden_111.csv", "morales_145.csv"):
        p = RAW / "v1_ref" / fn
        if p.exists():
            df_l = pd.read_csv(p)
            for _, r in df_l.iterrows():
                nm = str(r.get("ID", "")).strip().lower()
                std = standardize_smiles(str(r.get("SMILES", "")))
                if nm and std:
                    name_to_std[nm] = std

    rows = []
    wt_rat_mask = tiers_df["y_wt_rat"].notna().values
    rat_fps = [kpuu_fps2048[i] for i in np.where(wt_rat_mask)[0]]
    rat_ik_to_fold = dict(zip(tiers_df.loc[wt_rat_mask, "ik14"], tiers_df.loc[wt_rat_mask, "fold"]))

    for ri, r in enumerate(tbl.findall(".//w:tr", ns)):
        if ri < 2:
            continue
        cells = []
        for c in r.findall(".//w:tc", ns):
            ps = ["".join(t.text or "" for t in p.findall(".//w:t", ns)).strip() for p in c.findall(".//w:p", ns)]
            cells.append(";".join([x for x in ps if x]))
        if len(cells) < 20:
            continue
        name = cells[0].strip()
        if not name or name.lower() in ("compound name", ""):
            continue

        # Table 2 column mapping verified from docx XML:
        # 0:name, 1:fig_a, 2:fig_b, 3:Mw, 4:LogD,
        # 5:MDR1_ER, 6:ref, 7:BCRP_ER, 8:ref,
        # 9:CSF_Rat, 10:ref, 11:CSF_Monkey, 12:ref, 13:CSF_Human, 14:ref,
        # 15:Brain_Rat, 16:ref, 17:Brain_Monkey, 18:ref, 19:Brain_Human, 20:ref
        std = name_to_std.get(name.lower())
        if std is None:
            std = resolve_name_pubchem(name)
            time.sleep(0.18)
        if std is None:
            print(f"  WARN Sato2021: could not resolve SMILES for '{name}'", flush=True)
            continue

        can_smi, ik14 = std
        mol = Chem.MolFromSmiles(can_smi)
        fp = MFGEN.GetFingerprint(mol)
        max_sim_rat = float(max(DataStructs.BulkTanimotoSimilarity(fp, rat_fps))) if rat_fps else 0.0

        def to_log10(val):
            return math.log10(val) if (pd.notna(val) and val > 0) else np.nan

        mdr1_er = parse_sato_cell_median(cells[5])
        bcrp_er = parse_sato_cell_median(cells[7])
        csf_rat = parse_sato_cell_median(cells[9])
        csf_mon = parse_sato_cell_median(cells[11])
        csf_hum = parse_sato_cell_median(cells[13])
        br_rat = parse_sato_cell_median(cells[15])
        br_mon = parse_sato_cell_median(cells[17])
        br_hum = parse_sato_cell_median(cells[19])

        rows.append({
            "drug_name": name,
            "ik14": ik14,
            "canonical_smiles": can_smi,
            "in_wt_rat": int(ik14 in rat_ik_to_fold),
            "wt_rat_fold": int(rat_ik_to_fold[ik14]) if ik14 in rat_ik_to_fold else -1,
            "max_sim_to_wt_rat": round(max_sim_rat, 6),
            "sato_log10_mdr1_er": to_log10(mdr1_er),
            "sato_log10_bcrp_er": to_log10(bcrp_er),
            "sato_log10_kpuu_csf_rat": to_log10(csf_rat),
            "sato_log10_kpuu_csf_monkey": to_log10(csf_mon),
            "sato_log10_kpuu_csf_human": to_log10(csf_hum),
            "sato_log10_kpuu_brain_rat": to_log10(br_rat),
            "sato_log10_kpuu_brain_monkey": to_log10(br_mon),
            "sato_log10_kpuu_brain_human": to_log10(br_hum),
        })

    df_sato = pd.DataFrame(rows).drop_duplicates(subset=["ik14"]).reset_index(drop=True)
    df_sato.to_csv(out_csv, index=False)
    print(f"Curated Sato2021 multi-species cohort: N={len(df_sato)} drugs -> {out_csv.name}", flush=True)
    for col in [c for c in df_sato.columns if c.startswith("sato_log10_")]:
        print(f"  {col:32s}: non-null={int(df_sato[col].notna().sum())}", flush=True)
    return df_sato


def curate_nonrat_species_kpuu(tiers_df: pd.DataFrame):
    """Extract per-species WT Mouse, Monkey, Human, Dog Kp,uu,brain aligned strictly to master fold assignment."""
    acts = json.loads((RAW / "v1_ref" / "stdtype_kpuu_all.json").read_text())
    rows = []
    for a in acts:
        if a.get("standard_type") != "K(p,uu,brain)":
            continue
        if str(a.get("standard_relation") or "").strip() not in ("=", "=="):
            continue
        if str(a.get("standard_units") or "").strip() not in ("", "None", "null", "ratio", "Ratio", "1"):
            continue
        try:
            v = float(a.get("standard_value"))
        except Exception:
            continue
        if not (0.0005 <= v <= 50.0):
            continue
        desc = a.get("assay_description") or ""
        if check_biological_confounder(desc) is not None:
            continue
        std = standardize_smiles(a.get("canonical_smiles"))
        if std is None:
            continue
        sp = detect_species_strict(desc)
        rows.append({"ik14": std[1], "canonical_smiles": std[0], "species": sp, "log10_kpuu": math.log10(v)})

    rdf = pd.DataFrame(rows)
    sp_med = rdf.groupby(["ik14", "species"])["log10_kpuu"].median().unstack()
    out = tiers_df[["ik14", "canonical_smiles", "fold", "y_wt_rat", "y_wt_all"]].copy()
    for sp in ["mouse", "monkey", "human", "dog", "guinea_pig"]:
        if sp in sp_med.columns:
            out[f"y_wt_{sp}"] = out["ik14"].map(sp_med[sp].to_dict())
        else:
            out[f"y_wt_{sp}"] = np.nan

    out.to_csv(CUR / "kpuu_multispecies_aligned.csv", index=False)
    print("\nCurated multi-species aligned WT Kp,uu,brain (strictly aligned to master Tanimoto<=0.40 folds):", flush=True)
    for sp in ["mouse", "monkey", "human", "dog", "guinea_pig"]:
        col = f"y_wt_{sp}"
        n_tot = int(out[col].notna().sum())
        n_disj = int((out[col].notna() & out["y_wt_rat"].isna()).sum())
        print(f"  WT {sp:10s}: total={n_tot:3d}, rat-disjoint={n_disj:3d}", flush=True)
    return out


def build_expanded_aux_multitask(tiers_df: pd.DataFrame, kpuu_fps2048: list):
    """Merge Wave-2 clean ADME aux + Biogen 3521 + ExpansionRx 7608 + ASAP-Polaris 560 with exact Tanimoto <= 0.40 masks."""
    # Start with dictionary: ik14 -> {canonical_smiles, task_values_lists}
    records = {}

    def add_obs(smi: str, task: str, val: float):
        if val is None or not math.isfinite(val):
            return
        std = standardize_smiles(smi)
        if std is None:
            return
        can_smi, ik14 = std
        rec = records.get(ik14)
        if rec is None:
            rec = {"ik14": ik14, "canonical_smiles": can_smi, "vals": {}}
            records[ik14] = rec
        rec["vals"].setdefault(task, []).append(float(val))

    # 1. Existing Wave-2 clean auxiliary CSVs (ZERO logBB / ZERO B3DB / ZERO pChEMBL inhibition noise!)
    v1_specs = [
        ("aux_chembl_mdr1_er.csv", [("y", "t_chembl_mdr1_er"), ("y_bin", "t_chembl_mdr1_er_bin")]),
        ("aux_chembl_bcrp_er.csv", [("y", "t_chembl_bcrp_er")]),
        ("aux_tdc_pgp.csv", [("y", "t_tdc_pgp")]),
        ("aux_tdc_logd.csv", [("y", "t_tdc_logd")]),
        ("aux_tdc_freesolv.csv", [("y", "t_tdc_freesolv")]),
        ("aux_tdc_caco2.csv", [("y", "t_tdc_caco2")]),
        ("aux_tdc_pampa.csv", [("y", "t_tdc_pampa")]),
        ("aux_tdc_ppbr.csv", [("y", "t_tdc_ppbr")]),
        ("aux_iupac_pka_acid.csv", [("y", "t_iupac_pka_acid")]),
        ("aux_iupac_pka_base.csv", [("y", "t_iupac_pka_base")]),
    ]
    for fn, col_map in v1_specs:
        df = pd.read_csv(V1_AUX / fn)
        for _, r in df.iterrows():
            smi = r["canonical_smiles"]
            for src_col, dst_task in col_map:
                if src_col in r and pd.notna(r[src_col]):
                    add_obs(smi, dst_task, float(r[src_col]))

    # 2. Biogen ADME Public Set (Fang et al. JCIM 2023, N=3,521)
    bio = pd.read_csv(RAW / "biogen_adme_3521.csv")
    for _, r in bio.iterrows():
        smi = r["SMILES"]
        v_er = r.get("LOG MDR1-MDCK ER (B-A/A-B)")
        if pd.notna(v_er):
            v_er = float(v_er)
            add_obs(smi, "t_biogen_mdr1_er", v_er)
            add_obs(smi, "t_biogen_mdr1_er_bin", 1.0 if v_er >= math.log10(2.0) else 0.0)
        v_sol = r.get("LOG SOLUBILITY PH 6.8 (ug/mL)")
        if pd.notna(v_sol):
            add_obs(smi, "t_biogen_sol", float(v_sol))
        v_hppb = r.get("LOG PLASMA PROTEIN BINDING (HUMAN) (% unbound)")
        if pd.notna(v_hppb):
            # Convert log10(% unbound) -> log10(fu_plasma)
            add_obs(smi, "t_log_fu_plasma", float(v_hppb) - 2.0)
        v_rppb = r.get("LOG PLASMA PROTEIN BINDING (RAT) (% unbound)")
        if pd.notna(v_rppb):
            add_obs(smi, "t_log_fu_plasma", float(v_rppb) - 2.0)
        v_hlm = r.get("LOG HLM_CLint (mL/min/kg)")
        if pd.notna(v_hlm):
            add_obs(smi, "t_hlm_clint", float(v_hlm))

    # 3. OpenADMET ExpansionRx Harmonized ADME (Train + Test = 7,608 compounds!)
    for fn in ("expansionrx_train.csv", "expansionrx_test.csv"):
        edf = pd.read_csv(RAW / fn)
        for _, r in edf.iterrows():
            smi = r["SMILES"]
            if pd.notna(r.get("LogD")):
                add_obs(smi, "t_exprx_logd", float(r["LogD"]))
            if pd.notna(r.get("KSOL")) and float(r["KSOL"]) >= 0:
                add_obs(smi, "t_exprx_ksol", math.log10(max(float(r["KSOL"]), 0.01)))
            if pd.notna(r.get("Caco-2 Permeability Papp A>B")) and float(r["Caco-2 Permeability Papp A>B"]) >= 0:
                add_obs(smi, "t_exprx_caco2_papp", math.log10(float(r["Caco-2 Permeability Papp A>B"]) + 0.1))
            if pd.notna(r.get("Caco-2 Permeability Efflux")) and float(r["Caco-2 Permeability Efflux"]) > 0:
                er_val = float(r["Caco-2 Permeability Efflux"])
                add_obs(smi, "t_exprx_caco2_er", math.log10(er_val))
                add_obs(smi, "t_exprx_caco2_er_bin", 1.0 if er_val >= 2.0 else 0.0)
            if pd.notna(r.get("MBPB")) and float(r["MBPB"]) >= 0:
                # Mouse Brain Protein Binding (% unbound) -> log10(fu,brain)
                fub = max(float(r["MBPB"]), 0.05) / 100.0
                add_obs(smi, "t_exprx_log_fu_brain", math.log10(fub))
            if pd.notna(r.get("MPPB")) and float(r["MPPB"]) >= 0:
                fup = max(float(r["MPPB"]), 0.05) / 100.0
                add_obs(smi, "t_exprx_log_fu_plasma", math.log10(fup))
                add_obs(smi, "t_log_fu_plasma", math.log10(fup))
            if pd.notna(r.get("MBPB")) and pd.notna(r.get("MPPB")) and float(r["MBPB"]) >= 0 and float(r["MPPB"]) >= 0:
                fub = max(float(r["MBPB"]), 0.05) / 100.0
                fup = max(float(r["MPPB"]), 0.05) / 100.0
                add_obs(smi, "t_exprx_log_fub_over_fup", math.log10(fub / fup))
            if pd.notna(r.get("HLM CLint")) and float(r["HLM CLint"]) >= 0:
                add_obs(smi, "t_hlm_clint", math.log10(float(r["HLM CLint"]) + 1.0))

    # 4. OpenADMET ASAP-Polaris (N=560)
    adf = pd.read_csv(RAW / "asap_polaris_admet.csv")
    for _, r in adf.iterrows():
        smi = r["CXSMILES"]
        if pd.notna(r.get("MDR1-MDCKII")) and float(r["MDR1-MDCKII"]) >= 0:
            add_obs(smi, "t_asap_mdr1_mdck", math.log10(float(r["MDR1-MDCKII"]) + 0.1))
        if pd.notna(r.get("LogD")):
            add_obs(smi, "t_exprx_logd", float(r["LogD"]))
        if pd.notna(r.get("KSOL")) and float(r["KSOL"]) >= 0:
            add_obs(smi, "t_exprx_ksol", math.log10(max(float(r["KSOL"]), 0.01)))

    # 5. Also add TDC PPBR (% bound) converted to log10(fu_plasma) in unified t_log_fu_plasma task!
    ppbr = pd.read_csv(V1_AUX / "aux_tdc_ppbr.csv")
    for _, r in ppbr.iterrows():
        if pd.notna(r["y"]):
            fup = max(100.0 - float(r["y"]), 0.05) / 100.0
            add_obs(r["canonical_smiles"], "t_log_fu_plasma", math.log10(fup))

    # 6. Unified Harmonized MDR1/P-gp Efflux Ratio (ChEMBL MDR1 ER + Biogen MDR1-MDCK ER -> ~6,000 compounds!)
    # AND Unified LogD (TDC AZ LogD + ExpansionRx LogD + ASAP LogD -> ~11,500 compounds!)
    for ik14, rec in records.items():
        v = rec["vals"]
        mdr1_vals = v.get("t_chembl_mdr1_er", []) + v.get("t_biogen_mdr1_er", [])
        if mdr1_vals:
            v["t_unified_mdr1_er"] = mdr1_vals
            v["t_unified_mdr1_er_bin"] = [1.0 if x >= math.log10(2.0) else 0.0 for x in mdr1_vals]
        logd_vals = v.get("t_tdc_logd", []) + v.get("t_exprx_logd", [])
        if logd_vals:
            v["t_unified_logd"] = logd_vals

    # Define ordered task schema (ZERO logBB / ZERO B3DB!)
    TASK_LIST = [
        ("t_unified_mdr1_er", "reg"),
        ("t_unified_mdr1_er_bin", "clf"),
        ("t_chembl_mdr1_er", "reg"),
        ("t_biogen_mdr1_er", "reg"),
        ("t_chembl_bcrp_er", "reg"),
        ("t_exprx_caco2_er", "reg"),
        ("t_exprx_caco2_er_bin", "clf"),
        ("t_exprx_caco2_papp", "reg"),
        ("t_asap_mdr1_mdck", "reg"),
        ("t_tdc_pgp", "clf"),
        ("t_tdc_caco2", "reg"),
        ("t_tdc_pampa", "clf"),
        ("t_tdc_freesolv", "reg"),
        ("t_exprx_log_fu_brain", "reg"),
        ("t_log_fu_plasma", "reg"),
        ("t_exprx_log_fub_over_fup", "reg"),
        ("t_unified_logd", "reg"),
        ("t_exprx_ksol", "reg"),
        ("t_iupac_pka_acid", "reg"),
        ("t_iupac_pka_base", "reg"),
        ("t_hlm_clint", "reg"),
    ]

    # Assert zero B3DB / logBB / BBB columns
    for tname, _ in TASK_LIST:
        assert "bbb" not in tname.lower() and "logbb" not in tname.lower() and "b3db" not in tname.lower()

    aux_rows = []
    for ik14 in sorted(records.keys()):
        rec = records[ik14]
        row = {"ik14": ik14, "canonical_smiles": rec["canonical_smiles"]}
        for tname, kind in TASK_LIST:
            vals = rec["vals"].get(tname)
            if vals:
                if kind == "clf":
                    row[tname] = float(1.0 if np.mean(vals) >= 0.5 else 0.0)
                else:
                    row[tname] = float(np.median(vals))
            else:
                row[tname] = np.nan
        aux_rows.append(row)

    aux_df = pd.DataFrame(aux_rows)
    print(f"\nExpanded Aux Multitask Corpus: {len(aux_df)} unique organic molecules across {len(TASK_LIST)} ADME/Efflux/fu_brain tasks!", flush=True)
    for tname, kind in TASK_LIST:
        print(f"  {tname:28s} ({kind}): N={int(aux_df[tname].notna().sum()):5d}", flush=True)

    # EXACT pairwise ECFP4 Tanimoto <= 0.40 masks against ALL 5 folds of kpuu_tiers.csv!
    print("\nComputing exact pairwise ECFP4 (2048-bit) Tanimoto masks against all 5 Kp,uu folds...", flush=True)
    t0 = time.time()
    aux_mols = [Chem.MolFromSmiles(s) for s in aux_df["canonical_smiles"]]
    aux_fps = [MFGEN.GetFingerprint(m) for m in aux_mols]
    aux_iks = aux_df["ik14"].values
    folds = tiers_df["fold"].values
    kpuu_iks = tiers_df["ik14"].values

    audit = {
        "threshold": THRESHOLD,
        "fingerprint": "ECFP4 (RDKit Morgan radius=2, 2048 bits)",
        "n_aux_total": int(len(aux_df)),
        "tasks": {t: int(aux_df[t].notna().sum()) for t, _ in TASK_LIST},
        "folds": [],
    }

    for f in range(5):
        f_idx = np.where(folds == f)[0]
        f_iks = set(kpuu_iks[f_idx])
        f_fps = [kpuu_fps2048[i] for i in f_idx]
        max_sim = np.zeros(len(aux_df), dtype=np.float32)
        for qfp in f_fps:
            sims = np.array(DataStructs.BulkTanimotoSimilarity(qfp, aux_fps), dtype=np.float32)
            max_sim = np.maximum(max_sim, sims)
        for i, ik in enumerate(aux_iks):
            if ik in f_iks:
                max_sim[i] = 1.0
        keep = max_sim <= THRESHOLD
        max_kept = float(max_sim[keep].max()) if keep.any() else 0.0
        assert max_kept <= THRESHOLD + 1e-7, f"LEAKAGE DETECTED in fold {f}: {max_kept}"
        aux_df[f"keep_f{f}"] = keep.astype(np.int8)
        aux_df[f"max_sim_f{f}"] = np.round(max_sim, 5)
        audit["folds"].append({
            "fold": f,
            "n_kept": int(keep.sum()),
            "n_excluded": int((~keep).sum()),
            "max_kept_tanimoto": round(max_kept, 6),
        })
        print(f"  Fold {f}: kept={int(keep.sum()):5d}, excluded={int((~keep).sum()):4d}, max_kept_Tanimoto={max_kept:.6f} <= 0.40 PASS", flush=True)

    aux_df.to_csv(CUR / "aux_multitask_v2.csv", index=False)
    (CUR / "v2_aux_leakage_audit.json").write_text(json.dumps(audit, indent=2))
    print(f"Saved aux_multitask_v2.csv ({len(aux_df)} rows) in {time.time()-t0:.1f}s!", flush=True)
    return aux_df, audit


def main():
    tiers_df = pd.read_csv(CUR / "kpuu_tiers.csv")
    kpuu_mols = [Chem.MolFromSmiles(s) for s in tiers_df["canonical_smiles"]]
    kpuu_fps2048 = [MFGEN.GetFingerprint(m) for m in kpuu_mols]

    # Verify exact primary cross-fold Tanimoto <= 0.40 on kpuu_tiers.csv
    n = len(kpuu_fps2048)
    folds = tiers_df["fold"].values
    global_max_primary = 0.0
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(kpuu_fps2048[i], kpuu_fps2048[i + 1 :])
        for off, s in enumerate(sims):
            j = i + 1 + off
            if folds[i] != folds[j] and s > global_max_primary:
                global_max_primary = float(s)
    assert global_max_primary <= THRESHOLD + 1e-7
    print(f"Verified Primary kpuu_tiers.csv (N={n}): global max cross-fold ECFP4 Tanimoto = {global_max_primary:.6f} <= 0.40 PASS", flush=True)

    curate_nonrat_species_kpuu(tiers_df)
    curate_sato2021_multispecies(tiers_df, kpuu_fps2048)
    build_expanded_aux_multitask(tiers_df, kpuu_fps2048)


if __name__ == "__main__":
    main()
