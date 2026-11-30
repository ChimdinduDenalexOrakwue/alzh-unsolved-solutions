#!/usr/bin/env python3
"""Compute first-principles GFN2-xTB ALPB(water) solvation & ionization thermodynamics on the physiological pH 7.4 microstate."""
import json
import math
import os
import re
import subprocess
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

from compute_xtb_solvation import HA_TO_KCAL, run_xtb_sp

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"

# Physiological pH 7.4 protonation / deprotonation SMARTS (matching cheminformatics_core standardizer!)
PATT_ACIDS = [
    (Chem.MolFromSmarts("[CX3](=O)[OX2H1]"), 2),           # carboxylic acid
    (Chem.MolFromSmarts("[SX4](=O)(=O)[OX2H1]"), 3),       # sulfonic acid
    (Chem.MolFromSmarts("[PX4](=O)([OX2H1])[OX2H1]"), 2),  # phosphonic acid
    (Chem.MolFromSmarts("[c,C]1[n,N][n,N][n,N][n,N;H1]1"), 4),  # tetrazole
    (Chem.MolFromSmarts("[CX3](=O)[NX3H1][SX4](=O)(=O)"), 2),   # acylsulfonamide
]
PATT_BASES = [
    (Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS(=O)=O);!$(Nc);!$(N=C);!$(N#C);!$(N-a);!$([N+])]"), 0),  # aliphatic amine
    (Chem.MolFromSmarts("[NX3]C(=[NX2H1])[NX3]"), 2),  # guanidine
    (Chem.MolFromSmarts("[#6][CX3](=[NX2H1])[NX3]"), 2),  # amidine
]


def to_ph74_microstate(smi: str):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None, 0, 0, 0
    rw = Chem.RWMol(mol)
    n_neg = 0
    for pat, aidx in PATT_ACIDS:
        if pat is None:
            continue
        for match in rw.GetSubstructMatches(pat):
            atom = rw.GetAtomWithIdx(match[aidx])
            if atom.GetFormalCharge() == 0:
                atom.SetFormalCharge(-1)
                atom.SetNumExplicitHs(0)
                n_neg += 1
    n_pos = 0
    for pat, aidx in PATT_BASES:
        if pat is None:
            continue
        for match in rw.GetSubstructMatches(pat):
            atom = rw.GetAtomWithIdx(match[aidx])
            if atom.GetFormalCharge() == 0:
                atom.SetFormalCharge(+1)
                atom.SetNumExplicitHs(atom.GetTotalNumHs() + 1)
                n_pos += 1
    try:
        m_ion = rw.GetMol()
        Chem.SanitizeMol(m_ion)
        net_q = int(Chem.GetFormalCharge(m_ion))
        return m_ion, net_q, n_pos, n_neg
    except Exception:
        return mol, int(Chem.GetFormalCharge(mol)), 0, 0


def compute_ph74_xtb_one(args):
    idx, smi, neut_gsolv_w, neut_gelec_w, neut_ghb_w, neut_dip_w, neut_gsolv_h = args
    m_ion, net_q, n_pos, n_neg = to_ph74_microstate(smi)
    is_charged = (n_pos > 0) or (n_neg > 0)
    if not is_charged or m_ion is None:
        # Neutral species at pH 7.4: identical to neutral GFN2-xTB state!
        return idx, {
            "xtb74_is_ionized": 0.0,
            "xtb74_net_q": 0.0,
            "xtb74_n_pos": 0.0,
            "xtb74_n_neg": 0.0,
            "xtb74_gsolv_water": neut_gsolv_w,
            "xtb74_gelec_water": neut_gelec_w,
            "xtb74_ghb_water": neut_ghb_w,
            "xtb74_dipole_water": neut_dip_w,
            "xtb74_delta_gsolv_ion": 0.0,
            "xtb74_delta_gelec_ion": 0.0,
            "xtb74_desolv_barrier_hex": neut_gsolv_h - neut_gsolv_w,
            "xtb74_cation_gsolv": 0.0,
            "xtb74_anion_gsolv": 0.0,
            "xtb74_zwit_gsolv": 0.0,
        }

    m3d = Chem.AddHs(m_ion)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.numThreads = 1
    cid = AllChem.EmbedMolecule(m3d, params)
    if cid < 0:
        params.useRandomCoords = True
        cid = AllChem.EmbedMolecule(m3d, params)
    if cid < 0:
        return idx, {
            "xtb74_is_ionized": 1.0, "xtb74_net_q": float(net_q), "xtb74_n_pos": float(n_pos), "xtb74_n_neg": float(n_neg),
            "xtb74_gsolv_water": neut_gsolv_w, "xtb74_gelec_water": neut_gelec_w, "xtb74_ghb_water": neut_ghb_w,
            "xtb74_dipole_water": neut_dip_w, "xtb74_delta_gsolv_ion": 0.0, "xtb74_delta_gelec_ion": 0.0,
            "xtb74_desolv_barrier_hex": neut_gsolv_h - neut_gsolv_w, "xtb74_cation_gsolv": 0.0, "xtb74_anion_gsolv": 0.0, "xtb74_zwit_gsolv": 0.0,
        }
    try:
        AllChem.MMFFOptimizeMolecule(m3d, mmffVariant="MMFF94s", maxIters=200)
    except Exception:
        pass
    xyz = Chem.MolToXYZBlock(m3d)
    rw = run_xtb_sp(xyz, "water", charge=net_q)
    if not rw or "gsolv" not in rw:
        return idx, {
            "xtb74_is_ionized": 1.0, "xtb74_net_q": float(net_q), "xtb74_n_pos": float(n_pos), "xtb74_n_neg": float(n_neg),
            "xtb74_gsolv_water": neut_gsolv_w, "xtb74_gelec_water": neut_gelec_w, "xtb74_ghb_water": neut_ghb_w,
            "xtb74_dipole_water": neut_dip_w, "xtb74_delta_gsolv_ion": 0.0, "xtb74_delta_gelec_ion": 0.0,
            "xtb74_desolv_barrier_hex": neut_gsolv_h - neut_gsolv_w, "xtb74_cation_gsolv": 0.0, "xtb74_anion_gsolv": 0.0, "xtb74_zwit_gsolv": 0.0,
        }

    gs_w = rw["gsolv"] * HA_TO_KCAL
    ge_w = rw.get("gelec", 0.0) * HA_TO_KCAL
    gh_w = rw.get("ghb", 0.0) * HA_TO_KCAL
    dip_w = float(rw.get("dipole_debye", neut_dip_w))
    d_gs = gs_w - neut_gsolv_w
    d_ge = ge_w - neut_gelec_w
    is_cat = float(n_pos > 0 and n_neg == 0)
    is_ani = float(n_neg > 0 and n_pos == 0)
    is_zwit = float(n_pos > 0 and n_neg > 0)

    return idx, {
        "xtb74_is_ionized": 1.0,
        "xtb74_net_q": float(net_q),
        "xtb74_n_pos": float(n_pos),
        "xtb74_n_neg": float(n_neg),
        "xtb74_gsolv_water": gs_w,
        "xtb74_gelec_water": ge_w,
        "xtb74_ghb_water": gh_w,
        "xtb74_dipole_water": dip_w,
        "xtb74_delta_gsolv_ion": d_gs,
        "xtb74_delta_gelec_ion": d_ge,
        "xtb74_desolv_barrier_hex": neut_gsolv_h - gs_w,
        "xtb74_cation_gsolv": is_cat * gs_w,
        "xtb74_anion_gsolv": is_ani * gs_w,
        "xtb74_zwit_gsolv": is_zwit * gs_w,
    }


def main():
    t0 = time.time()
    master = pd.read_csv(CUR / "kpuu_master.csv")
    fxtb = pd.read_csv(FEAT / "kpuu_xtb_quantum_features.csv")
    tasks = [
        (
            i,
            master["canonical_smiles"].iloc[i],
            float(fxtb["xtb_gsolv_water"].iloc[i]),
            float(fxtb["xtb_gelec_water"].iloc[i]),
            float(fxtb["xtb_ghb_water"].iloc[i]),
            float(fxtb["xtb_dipole_water"].iloc[i]),
            float(fxtb["xtb_gsolv_hex"].iloc[i]),
        )
        for i in range(len(master))
    ]
    results = [None] * len(tasks)
    with ProcessPoolExecutor(max_workers=12) as ex:
        for idx, d in ex.map(compute_ph74_xtb_one, tasks, chunksize=6):
            results[idx] = d

    df74 = pd.DataFrame(results).fillna(0.0)
    df74.insert(0, "ik14", master["ik14"].values)
    df74.to_csv(FEAT / "kpuu_xtb_ph74_features.csv", index=False)
    print(f"DONE pH 7.4 ionized GFN2-xTB quantum features: shape={df74.shape}, ionized={int(df74['xtb74_is_ionized'].sum())}/{len(df74)} in {time.time()-t0:.1f}s!")
    # Check correlations on WT rat!
    tiers = pd.read_csv(ROOT / "scratch" / "colab_bundle" / "kpuu_tiers.csv")
    m = tiers["y_wt_rat"].notna().values
    y = tiers["y_wt_rat"].values[m]
    for c in df74.columns[1:]:
        v = df74[c].values[m]
        if np.std(v) > 1e-9:
            print(f"  {c:28s}: r(WT_rat)={np.corrcoef(v, y)[0,1]:+.4f}")


if __name__ == "__main__":
    main()
