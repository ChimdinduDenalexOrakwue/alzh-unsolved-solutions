#!/usr/bin/env python3
"""Compute GFN2-xTB ALPB(dmso) [aprotic HBA-only -> pure quantum H-bond donor acidity alpha]
and physiological pH 7.4 ionized ALPB(octanol) + ionized 3D Surface ESP thermodynamics!
"""
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

from compute_xtb_octanol_esp import HA_TO_KCAL, RT_LN10_298, compute_surface_esp_gipf, run_xtb_sp

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"

PATT_ACIDS = [
    (Chem.MolFromSmarts("[CX3](=O)[OX2H1]"), 2),
    (Chem.MolFromSmarts("[SX4](=O)(=O)[OX2H1]"), 3),
    (Chem.MolFromSmarts("[PX4](=O)([OX2H1])[OX2H1]"), 2),
    (Chem.MolFromSmarts("[c,C]1[n,N][n,N][n,N][n,N;H1]1"), 4),
    (Chem.MolFromSmarts("[CX3](=O)[NX3H1][SX4](=O)(=O)"), 2),
]
PATT_BASES = [
    (Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS(=O)=O);!$(Nc);!$(N=C);!$(N#C);!$(N-a);!$([N+])]"), 0),
    (Chem.MolFromSmarts("[NX3]C(=[NX2H1])[NX3]"), 2),
    (Chem.MolFromSmarts("[#6][CX3](=[NX2H1])[NX3]"), 2),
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
        return m_ion, int(Chem.GetFormalCharge(m_ion)), n_pos, n_neg
    except Exception:
        return mol, int(Chem.GetFormalCharge(mol)), 0, 0


def embed_opt(mol_no_h: Chem.Mol):
    m = Chem.AddHs(mol_no_h)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.numThreads = 1
    cid = AllChem.EmbedMolecule(m, params)
    if cid < 0:
        params.useRandomCoords = True
        cid = AllChem.EmbedMolecule(m, params)
    if cid < 0:
        return None
    try:
        AllChem.MMFFOptimizeMolecule(m, mmffVariant="MMFF94s", maxIters=200)
    except Exception:
        pass
    return m


def compute_one(args):
    idx, smi, gsolv_w_74, gsolv_oct_neut, ghb_oct_neut, gsolv_h_neut = args
    mol_neut = Chem.MolFromSmiles(smi)
    if mol_neut is None:
        return idx, {}
    m3d_n = embed_opt(mol_neut)
    if m3d_n is None:
        return idx, {}
    xyz_n = Chem.MolToXYZBlock(m3d_n)
    chrg_n = int(Chem.GetFormalCharge(m3d_n))

    # 1. ALPB(dmso) on neutral species -> aprotic H-bond acceptor solvent isolates pure HBD acidity alpha!
    r_dmso = run_xtb_sp(xyz_n, "dmso", charge=chrg_n)
    gsolv_dmso = r_dmso.get("gsolv", 0.0) * HA_TO_KCAL
    gelec_dmso = r_dmso.get("gelec", 0.0) * HA_TO_KCAL
    ghb_dmso = r_dmso.get("ghb", 0.0) * HA_TO_KCAL
    gsasa_dmso = r_dmso.get("gsasa", 0.0) * HA_TO_KCAL

    # 2. ALPB(octanol) on physiological pH 7.4 microstate!
    m_ion, net_q, n_pos, n_neg = to_ph74_microstate(smi)
    is_ion = (n_pos > 0) or (n_neg > 0)
    if is_ion and m_ion is not None:
        m3d_i = embed_opt(m_ion)
        if m3d_i is not None:
            r_oct74 = run_xtb_sp(Chem.MolToXYZBlock(m3d_i), "octanol", charge=net_q)
        else:
            r_oct74 = {}
    else:
        r_oct74 = {}

    if r_oct74 and "gsolv" in r_oct74:
        gsolv_oct_74 = r_oct74["gsolv"] * HA_TO_KCAL
        gelec_oct_74 = r_oct74.get("gelec", 0.0) * HA_TO_KCAL
        ghb_oct_74 = r_oct74.get("ghb", 0.0) * HA_TO_KCAL
        dip_oct_74 = float(r_oct74.get("dipole_debye", 0.0))
        # Ionized 3D Surface ESP extremes
        q74 = r_oct74.get("partial_charges", np.zeros(m3d_i.GetNumAtoms()))
        anums = [a.GetAtomicNum() for a in m3d_i.GetAtoms()]
        esp74 = compute_surface_esp_gipf(m3d_i.GetConformer().GetPositions(), anums, q74, [])
        esp74_vmax = float(esp74.get("esp_vmax", 0.0))
        esp74_vmin = float(esp74.get("esp_vmin", 0.0))
        esp74_pi = float(esp74.get("esp_pi_polarity", 0.0))
        esp74_area25 = float(esp74.get("esp_area_gt25", 0.0) + esp74.get("esp_area_lt_m25", 0.0))
    else:
        gsolv_oct_74 = gsolv_oct_neut
        gelec_oct_74 = 0.0
        ghb_oct_74 = ghb_oct_neut
        dip_oct_74 = 0.0
        esp74_vmax = 0.0
        esp74_vmin = 0.0
        esp74_pi = 0.0
        esp74_area25 = 0.0

    # Quantum pH 7.4 logD_oct/wat & octanol-to-hexadecane transfer barrier!
    qm_logd74_oct_wat = (gsolv_w_74 - gsolv_oct_74) / RT_LN10_298
    qm_ddg_dmso_to_hex = gsolv_h_neut - gsolv_dmso
    qm_ddg_oct_to_dmso = gsolv_dmso - gsolv_oct_neut  # pure H-bond basicity contrast!
    qm_ghb_oct_ion_shift = ghb_oct_74 - ghb_oct_neut

    out = {
        "xtb_gsolv_dmso": gsolv_dmso,
        "xtb_gelec_dmso": gelec_dmso,
        "xtb_ghb_dmso": ghb_dmso,
        "xtb_gsasa_dmso": gsasa_dmso,
        "xtb_ddg_dmso_to_hex": qm_ddg_dmso_to_hex,
        "xtb_ddg_oct_to_dmso": qm_ddg_oct_to_dmso,
        "xtb74_gsolv_oct": gsolv_oct_74,
        "xtb74_gelec_oct": gelec_oct_74,
        "xtb74_ghb_oct": ghb_oct_74,
        "xtb74_dipole_oct": dip_oct_74,
        "xtb74_qm_logd_oct_wat": qm_logd74_oct_wat,
        "xtb74_ghb_oct_ion_shift": qm_ghb_oct_ion_shift,
        "xtb74_esp_vmax": esp74_vmax,
        "xtb74_esp_vmin": esp74_vmin,
        "xtb74_esp_pi": esp74_pi,
        "xtb74_esp_area25": esp74_area25,
    }
    for k, v in list(out.items()):
        if not (isinstance(v, (int, float)) and math.isfinite(v)):
            out[k] = 0.0
    return idx, out


def main():
    t0 = time.time()
    tiers = pd.read_csv(CUR / "kpuu_tiers.csv")
    fxtb = pd.read_csv(FEAT / "kpuu_xtb_quantum_features.csv")
    fxtb74 = pd.read_csv(FEAT / "kpuu_xtb_ph74_features.csv")
    foct = pd.read_csv(FEAT / "kpuu_xtb_octanol_esp_v2.csv")

    tasks = [
        (
            i,
            tiers["canonical_smiles"].iloc[i],
            float(fxtb74["xtb74_gsolv_water"].iloc[i]),
            float(foct["xtb_gsolv_oct_fold"].iloc[i]),
            float(foct["xtb_ghb_oct_fold"].iloc[i]),
            float(fxtb["xtb_gsolv_hex"].iloc[i]),
        )
        for i in range(len(tiers))
    ]
    results = [None] * len(tasks)
    print(f"Running GFN2-xTB ALPB(dmso) + pH 7.4 ALPB(octanol) on {len(tasks)} molecules (14 workers)...", flush=True)
    with ProcessPoolExecutor(max_workers=14) as ex:
        for idx, d in ex.map(compute_one, tasks, chunksize=4):
            results[idx] = d

    df = pd.DataFrame(results).fillna(0.0)
    df.insert(0, "ik14", tiers["ik14"].values)
    out_csv = FEAT / "kpuu_xtb_dmso_ph74oct_v2.csv"
    df.to_csv(out_csv, index=False)
    print(f"DONE GFN2-xTB DMSO + pH7.4 Octanol: shape={df.shape} in {time.time()-t0:.1f}s -> {out_csv.name}", flush=True)

    m = tiers["y_wt_rat"].notna().values
    y = tiers["y_wt_rat"].values[m]
    corrs = [(c, float(np.corrcoef(df[c].values[m], y)[0, 1])) for c in df.columns[1:] if np.std(df[c].values[m]) > 1e-9]
    corrs.sort(key=lambda x: -abs(x[1]))
    print("Top Correlations with WT Rat log10(Kp,uu) (N=663):")
    for c, r in corrs[:12]:
        print(f"  {c:28s}: r={r:+.4f}")


if __name__ == "__main__":
    main()
