#!/usr/bin/env python3
"""Compute 2D, physiological pH 7.4 ionization, 3D ETKDGv3/MMFF94s chameleonicity & IMHB, and cryo-EM ABCB1/ABCG2 pharmacophore features."""
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski, QED, rdFreeSASA, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT_DIR = ROOT / "data" / "features"
FEAT_DIR.mkdir(parents=True, exist_ok=True)

KT_310 = 0.616  # kcal/mol at 310 K (body temperature)

# Precompiled SMARTS patterns for functional groups & physiological pKa heuristics
SMARTS_PATTERNS = {
    "carboxylic_acid": "[CX3](=O)[OX2H1]",
    "sulfonic_acid": "[SX4](=O)(=O)[OX2H1]",
    "phosphonic_acid": "[PX4](=O)([OX2H1])[OX2,OX1]",
    "tetrazole": "[c,C]1[n,N][n,N][n,N][n,N;H1]1",
    "acylsulfonamide": "[CX3](=O)[NX3H1][SX4](=O)(=O)",
    "sulfonamide_nh": "[SX4](=O)(=O)[NX3;H1,H2]",
    "phenol": "[OX2H1]c1ccccc1",
    "aliphatic_oh": "[OX2H1][CX4]",
    "amide": "[NX3][CX3](=[OX1])[#6]",
    "primary_amide": "[NX3H2][CX3](=[OX1])[#6]",
    "urea": "[NX3][CX3](=[OX1])[NX3]",
    "carbamate": "[NX3][CX3](=[OX1])[OX2]",
    "guanidine": "[NX3]C(=[NX2])[NX3]",
    "amidine": "[#6][CX3](=[NX2])[NX3]",
    "aliph_amine_1": "[NX3H2;!$(NC=O);!$(NS=O);!$(Nc);!$(N=C);!$(N#C);!$(N-a)]",
    "aliph_amine_2": "[NX3H1;!$(NC=O);!$(NS=O);!$(Nc);!$(N=C);!$(N#C);!$(N-a)]",
    "aliph_amine_3": "[NX3H0;!$(NC=O);!$(NS=O);!$(Nc);!$(N=C);!$(N#C);!$(N-a);!$([N+])]",
    "aniline": "[NX3;H2,H1;!$(NC=O);!$(NS=O)]c",
    "pyridine": "[nX2]1ccccc1",
    "imidazole": "c1c[nH]cn1",
    "morpholine": "C1COCCN1",
    "piperazine": "C1CNCCN1",
    "quaternary_n": "[NX4+]",
    "nitro": "[NX3+](=O)[O-]",
    "ether": "[OD2]([#6])[#6]",
    "carbonyl": "[CX3]=[OX1]",
    "basic_n_beta_ewg": "[NX3;!$(NC=O);!$(NS=O);!$(Nc);!$(N-a)][CX4][CX4][F,Cl,Br,O,N]",
    "basic_n_alpha_cf": "[NX3;!$(NC=O);!$(NS=O);!$(Nc);!$(N-a)][CX4][CX4]([F])",
}
COMPILED_SMARTS = {k: Chem.MolFromSmarts(v) for k, v in SMARTS_PATTERNS.items()}

# Eisenberg-McLachlan / Wesson-Eisenberg inspired atomic solvation parameters (kcal/mol/A^2)
# Negative = favorable hydration in water; positive = hydrophobic penalty in water
def atom_solvation_param(atom: Chem.Atom) -> float:
    z = atom.GetAtomicNum()
    q = atom.GetFormalCharge()
    if q != 0:
        return -0.110
    if z == 6:
        return 0.005 if atom.GetIsAromatic() else 0.014
    if z == 7:
        return -0.065 if atom.GetTotalNumHs() > 0 else -0.050
    if z == 8:
        return -0.070 if atom.GetTotalNumHs() > 0 else -0.055
    if z == 1:
        nbrs = atom.GetNeighbors()
        if nbrs and nbrs[0].GetAtomicNum() in (7, 8):
            return -0.045
        return 0.006
    if z in (9, 17, 35, 53):
        return 0.007
    if z == 16:
        return -0.012
    return -0.010


def estimate_heuristic_pka_and_ph(mol: Chem.Mol, sm_counts: dict, clogp: float) -> dict:
    """Analytical functional-group pKa + Henderson-Hasselbalch microspecies + LeiCNS pH partitioning."""
    acid_pkas = []
    if sm_counts["sulfonic_acid"] > 0:
        acid_pkas.append(1.0)
    if sm_counts["phosphonic_acid"] > 0:
        acid_pkas.append(2.2)
    if sm_counts["carboxylic_acid"] > 0:
        acid_pkas.append(4.2)
    if sm_counts["acylsulfonamide"] > 0:
        acid_pkas.append(4.6)
    if sm_counts["tetrazole"] > 0:
        acid_pkas.append(4.9)
    if sm_counts["sulfonamide_nh"] > 0 and sm_counts["acylsulfonamide"] == 0:
        acid_pkas.append(9.8)
    if sm_counts["phenol"] > 0:
        acid_pkas.append(9.9)

    base_pkas = []
    if sm_counts["quaternary_n"] > 0:
        base_pkas.append(14.0)
    if sm_counts["guanidine"] > 0:
        base_pkas.append(12.5)
    if sm_counts["amidine"] > 0:
        base_pkas.append(11.2)
    ewg_shift = 1.1 if sm_counts["basic_n_beta_ewg"] > 0 else 0.0
    if sm_counts["basic_n_alpha_cf"] > 0:
        ewg_shift += 1.0
    if sm_counts["morpholine"] > 0:
        base_pkas.append(8.3 - 0.5 * ewg_shift)
    if sm_counts["aliph_amine_2"] > 0:
        base_pkas.append(9.9 - ewg_shift)
    if sm_counts["aliph_amine_1"] > 0:
        base_pkas.append(9.5 - ewg_shift)
    if sm_counts["aliph_amine_3"] > 0:
        base_pkas.append(9.1 - ewg_shift)
    if sm_counts["imidazole"] > 0:
        base_pkas.append(6.8)
    if sm_counts["pyridine"] > 0:
        base_pkas.append(5.2)
    if sm_counts["aniline"] > 0:
        base_pkas.append(4.6)

    pka_acid = min(acid_pkas) if acid_pkas else 14.0
    pka_base = max(base_pkas) if base_pkas else 0.0

    def microspecies(ph: float):
        # Independent monoprotic/diprotic Henderson-Hasselbalch partition
        ka_term = 10.0 ** (ph - pka_acid) if pka_acid < 13.5 else 0.0
        kb_term = 10.0 ** (pka_base - ph) if pka_base > 0.5 else 0.0
        # For ampholytes: Z = (1 + ka_term) * (1 + kb_term)
        p_deprot = ka_term / (1.0 + ka_term)
        p_prot = kb_term / (1.0 + kb_term)
        f_zwit = p_deprot * p_prot
        f_cat = p_prot * (1.0 - p_deprot)
        f_ani = p_deprot * (1.0 - p_prot)
        f_neut = (1.0 - p_prot) * (1.0 - p_deprot)
        return f_neut, f_cat, f_ani, f_zwit

    f_n74, f_c74, f_a74, f_z74 = microspecies(7.4)
    net_q74 = f_c74 - f_a74
    abs_q74 = f_c74 + f_a74 + 2.0 * f_z74

    # LogD7.4 analytical estimate (Scherrer & Howard / Avdeef ion-pair floor ~ -3.2 log units)
    f_eff = max(f_n74 + 0.001 * (1.0 - f_n74), 1e-4)
    est_logd74 = clogp + math.log10(f_eff)

    # Exact Friden 2011 / LeiCNS-PK3.0 pH-partitioning factors
    def ion_sum(ph: float):
        return 1.0 + (10.0 ** (pka_base - ph) if pka_base > 0.5 else 0.0) + (10.0 ** (ph - pka_acid) if pka_acid < 13.5 else 0.0)

    kpuu_icf_ecf = ion_sum(7.0) / ion_sum(7.3)
    kpuu_lyso = ion_sum(5.0) / ion_sum(7.3)
    kpuu_cell_eff = 0.99 * kpuu_icf_ecf + 0.01 * min(kpuu_lyso, 1000.0)

    is_strong_acid = float(pka_acid <= 6.5 and pka_base < 6.5)
    is_strong_base = float(pka_base >= 8.0 and pka_acid > 6.5)
    is_weak_base = float(6.0 <= pka_base < 8.0 and pka_acid > 6.5)
    is_zwit = float(pka_acid <= 6.5 and pka_base >= 6.5)
    is_neut = float(pka_acid > 6.5 and pka_base < 6.0)

    return {
        "heur_pka_acid": pka_acid,
        "heur_pka_base": pka_base,
        "heur_f_neutral_74": f_n74,
        "heur_f_cation_74": f_c74,
        "heur_f_anion_74": f_a74,
        "heur_f_zwit_74": f_z74,
        "heur_net_charge_74": net_q74,
        "heur_abs_charge_74": abs_q74,
        "heur_log_f_neutral_74": math.log10(max(f_n74, 1e-5)),
        "heur_logd_74": est_logd74,
        "heur_log10_kpuu_icf_ecf_ph": math.log10(max(kpuu_icf_ecf, 1e-4)),
        "heur_log10_kpuu_cell_lyso_ph": math.log10(max(kpuu_cell_eff, 1e-4)),
        "heur_is_strong_acid": is_strong_acid,
        "heur_is_strong_base": is_strong_base,
        "heur_is_weak_base": is_weak_base,
        "heur_is_zwitterion": is_zwit,
        "heur_is_neutral": is_neut,
        "heur_lipophilic_base": is_strong_base * max(0.0, clogp - 1.0),
        "heur_lipophilic_acid": is_strong_acid * max(0.0, clogp),
    }


def calculate_cns_mpo(mw: float, clogp: float, logd: float, tpsa: float, hbd: float, pka_base: float) -> float:
    """Wager et al. (2010) Pfizer CNS MPO desirability score (0.0 to 6.0)."""
    def ramp(x, low, high):
        if x <= low:
            return 1.0
        if x >= high:
            return 0.0
        return (high - x) / (high - low)

    def tpsa_score(t):
        if t <= 20.0:
            return max(0.0, t / 20.0)
        if t <= 40.0:
            return 0.5 + 0.5 * (t - 20.0) / 20.0
        if t <= 90.0:
            return 1.0
        if t >= 120.0:
            return 0.0
        return (120.0 - t) / 30.0

    s_clogp = ramp(clogp, 3.0, 5.0)
    s_logd = ramp(logd, 2.0, 4.0)
    s_mw = ramp(mw, 360.0, 500.0)
    s_tpsa = tpsa_score(tpsa)
    s_hbd = ramp(hbd, 0.5, 3.5)
    s_pka = ramp(pka_base, 8.0, 10.0)
    return s_clogp + s_logd + s_mw + s_tpsa + s_hbd + s_pka


def compute_3d_ensemble_features(mol_no_h: Chem.Mol, f_cat: float, f_ani: float, fsp3: float, n_arom: int, n_hbd: int, tpsa_2d: float, sulfon_cnt: int, n_confs: int = 25) -> dict:
    """Generate 3D ETKDGv3 + MMFF94s ensemble and compute chameleonicity, IMHB, SASA, shape, and cryo-EM ABCB1/ABCG2 pharmacophore features."""
    mol = Chem.AddHs(mol_no_h)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.pruneRmsThresh = 0.4
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = True
    params.numThreads = 1

    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n_confs, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=max(5, n_confs // 2), params=params))
    if not cids:
        # Rare fallback
        return {"conf_success": 0.0}

    # Optimize with MMFF94s (or UFF fallback)
    mmff_props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    energies_mem = []
    valid_cids = []
    for cid in cids:
        try:
            if mmff_props is not None:
                ff = AllChem.MMFFGetMoleculeForceField(mol, mmff_props, confId=cid)
                if ff is not None:
                    ff.Minimize(maxIts=300)
                    e = float(ff.CalcEnergy())
                else:
                    e = 0.0
            else:
                ff = AllChem.UFFGetMoleculeForceField(mol, confId=cid)
                if ff is not None:
                    ff.Minimize(maxIts=300)
                    e = float(ff.CalcEnergy())
                else:
                    e = 0.0
            if math.isfinite(e):
                valid_cids.append(cid)
                energies_mem.append(e)
        except Exception:
            continue

    if not valid_cids:
        valid_cids = [cids[0]]
        energies_mem = [0.0]

    # Deduplicate/keep lowest 15 energy conformers within 10 kcal/mol of global min for crisp Boltzmann averages
    order = np.argsort(energies_mem)
    e0 = energies_mem[order[0]]
    keep = [idx for idx in order if energies_mem[idx] - e0 <= 12.0][:15]
    valid_cids = [valid_cids[i] for i in keep]
    e_mem_arr = np.array([energies_mem[i] for i in keep], dtype=np.float64)

    # Atom classification for SASA, IMHB, dipole, and Seelig P-gp pharmacophore
    radii = rdFreeSASA.classifyAtoms(mol)
    AllChem.ComputeGasteigerCharges(mol)
    charges = []
    solv_params = []
    is_polar_atom = []
    is_hbd_h = []
    is_hba_atom = []
    is_nonpolar = []
    is_arom_c = []
    hbd_pairs = []  # (donor_heavy_idx, h_idx)
    hba_indices = []
    heavy_indices = []

    for a in mol.GetAtoms():
        idx = a.GetIdx()
        z = a.GetAtomicNum()
        try:
            q = float(a.GetProp("_GasteigerCharge"))
            if not math.isfinite(q):
                q = 0.0
        except Exception:
            q = 0.0
        charges.append(q)
        solv_params.append(atom_solvation_param(a))

        if z > 1:
            heavy_indices.append(idx)
        nbrs = a.GetNeighbors()
        pol = (z in (7, 8)) or (z == 1 and nbrs and nbrs[0].GetAtomicNum() in (7, 8))
        is_polar_atom.append(pol)
        is_hbd_h.append(z == 1 and bool(nbrs) and nbrs[0].GetAtomicNum() in (7, 8))
        # HBA: N, O, F (excluding positively charged quaternary N or pyrrole-like aromatic N-H)
        hba = (z == 8) or (z == 9) or (z == 7 and a.GetFormalCharge() <= 0 and not (a.GetIsAromatic() and a.GetTotalNumHs() > 0))
        is_hba_atom.append(hba)
        if hba:
            hba_indices.append(idx)
        if z == 1 and nbrs and nbrs[0].GetAtomicNum() in (7, 8):
            hbd_pairs.append((nbrs[0].GetIdx(), idx))
        is_nonpolar.append((z == 6) or (z in (9, 17, 35, 53)) or (z == 1 and not pol))
        is_arom_c.append(z == 6 and a.GetIsAromatic())

    charges = np.array(charges, dtype=np.float64)
    solv_params = np.array(solv_params, dtype=np.float64)
    dist_mat = Chem.GetDistanceMatrix(mol)

    # Pre-filter candidate IMHB triples (D, H, A) with topological distance(D, A) >= 3
    imhb_candidates = []
    for d_idx, h_idx in hbd_pairs:
        for a_idx in hba_indices:
            if a_idx != d_idx and dist_mat[d_idx, a_idx] >= 3:
                imhb_candidates.append((d_idx, h_idx, a_idx))

    # Per-conformer 3D physics
    n_k = len(valid_cids)
    sasa_tot = np.zeros(n_k)
    sasa_pol = np.zeros(n_k)
    sasa_hbd = np.zeros(n_k)
    sasa_hba = np.zeros(n_k)
    sasa_np = np.zeros(n_k)
    sasa_arom = np.zeros(n_k)
    dg_solv_wat = np.zeros(n_k)
    imhb_cnt = np.zeros(n_k)
    dipole_arr = np.zeros(n_k)
    amphi_arr = np.zeros(n_k)
    rg_arr = np.zeros(n_k)
    npr1_arr = np.zeros(n_k)
    npr2_arr = np.zeros(n_k)
    asph_arr = np.zeros(n_k)
    ecc_arr = np.zeros(n_k)
    sph_arr = np.zeros(n_k)
    pbf_arr = np.zeros(n_k)
    cs_area_arr = np.zeros(n_k)
    bbox_l1 = np.zeros(n_k)
    bbox_l2 = np.zeros(n_k)
    bbox_l3 = np.zeros(n_k)
    seelig1 = np.zeros(n_k)
    seelig2 = np.zeros(n_k)
    seelig2_triad = np.zeros(n_k)

    for k, cid in enumerate(valid_cids):
        conf = mol.GetConformer(cid)
        pos = conf.GetPositions()  # (n_atoms, 3)

        # 1. Exact Shrake-Rupley SASA
        tot = rdFreeSASA.CalcSASA(mol, radii, confIdx=cid)
        atom_sasas = np.array([float(a.GetProp("SASA")) for a in mol.GetAtoms()], dtype=np.float64)
        sasa_tot[k] = tot
        sasa_pol[k] = float(atom_sasas[is_polar_atom].sum())
        sasa_hbd[k] = float(atom_sasas[is_hbd_h].sum())
        sasa_hba[k] = float(atom_sasas[is_hba_atom].sum())
        sasa_np[k] = float(atom_sasas[is_nonpolar].sum())
        sasa_arom[k] = float(atom_sasas[is_arom_c].sum())
        dg_solv_wat[k] = float(np.dot(solv_params, atom_sasas))

        # 2. Exact 3D Intramolecular H-Bonds (IMHBs)
        cnt_imhb = 0
        for d_idx, h_idx, a_idx in imhb_candidates:
            v_ha = pos[a_idx] - pos[h_idx]
            d_ha = float(np.linalg.norm(v_ha))
            if d_ha <= 2.55:
                v_hd = pos[d_idx] - pos[h_idx]
                denom = np.linalg.norm(v_hd) * d_ha
                if denom > 1e-6:
                    cos_ang = float(np.dot(v_hd, v_ha) / denom)
                    # angle D-H...A >= 110 deg -> cos <= cos(110) = -0.342
                    if cos_ang <= -0.342:
                        cnt_imhb += 1
        imhb_cnt[k] = cnt_imhb

        # 3. 3D Dipole & Hydrophobic-Polar Amphiphilicity Distance
        mu = np.sum(charges[:, None] * pos, axis=0) * 4.8032  # Debye
        dipole_arr[k] = float(np.linalg.norm(mu))
        if any(is_polar_atom) and any(is_nonpolar):
            c_pol = pos[is_polar_atom].mean(axis=0)
            c_np = pos[is_nonpolar].mean(axis=0)
            amphi_arr[k] = float(np.linalg.norm(c_pol - c_np))

        # 4. 3D Shape, Cross-Sectional Area, and Molecular Thickness (ABCG2 PHE439 clamp!)
        rg_arr[k] = float(rdMolDescriptors.CalcRadiusOfGyration(mol, confId=cid))
        npr1_arr[k] = float(rdMolDescriptors.CalcNPR1(mol, confId=cid))
        npr2_arr[k] = float(rdMolDescriptors.CalcNPR2(mol, confId=cid))
        asph_arr[k] = float(rdMolDescriptors.CalcAsphericity(mol, confId=cid))
        ecc_arr[k] = float(rdMolDescriptors.CalcEccentricity(mol, confId=cid))
        sph_arr[k] = float(rdMolDescriptors.CalcSpherocityIndex(mol, confId=cid))
        pbf_arr[k] = float(rdMolDescriptors.CalcPBF(mol, confId=cid))

        h_pos = pos[heavy_indices]
        h_cent = h_pos - h_pos.mean(axis=0)
        _, _, vh = np.linalg.svd(h_cent, full_matrices=False)
        proj = h_cent @ vh.T
        ext = np.sort(proj.max(axis=0) - proj.min(axis=0))[::-1] + 3.4  # + 2*vdW radius
        bbox_l1[k], bbox_l2[k], bbox_l3[k] = float(ext[0]), float(ext[1]), float(ext[2])
        # Minimum cross-sectional area perpendicular to longest axis (Gerebtzoff/Fischer BBB rule!)
        cs_area_arr[k] = float(0.25 * math.pi * ext[1] * ext[2])

        # 5. Cryo-EM ABCB1 Seelig Type I (2.5 +/- 0.45 A) and Type II (4.6 +/- 0.65 A) 3D HBA Pharmacophore
        n_hba = len(hba_indices)
        if n_hba >= 2:
            hba_pos = pos[hba_indices]
            diff = hba_pos[:, None, :] - hba_pos[None, :, :]
            dmat = np.linalg.norm(diff, axis=-1)
            iu = np.triu_indices(n_hba, k=1)
            pdists = dmat[iu]
            seelig1[k] = float(np.sum((pdists >= 2.05) & (pdists <= 2.95)))
            seelig2[k] = float(np.sum((pdists >= 3.95) & (pdists <= 5.25)))
            # Type II triads: number of HBAs participating in >= 2 pairs in 3.5-6.5 A (ABCB1 7A69 Gln/Tyr cage)
            deg = np.sum((dmat >= 3.5) & (dmat <= 6.5), axis=1)
            seelig2_triad[k] = float(np.sum(deg >= 2))

    # Boltzmann weights in low-dielectric membrane vs aqueous phase
    e_mem_rel = e_mem_arr - e_mem_arr.min()
    w_mem = np.exp(-e_mem_rel / KT_310)
    w_mem /= w_mem.sum()

    e_wat_arr = e_mem_arr + dg_solv_wat
    e_wat_rel = e_wat_arr - e_wat_arr.min()
    w_wat = np.exp(-e_wat_rel / KT_310)
    w_wat /= w_wat.sum()

    # Molecular 3D volume on lowest-energy membrane conformer
    try:
        mol_vol_3d = float(AllChem.ComputeMolVolume(mol, confId=valid_cids[0]))
    except Exception:
        mol_vol_3d = float(len(heavy_indices) * 18.0)

    def bmean(arr, w):
        return float(np.dot(arr, w))

    sasa_pol_mem = bmean(sasa_pol, w_mem)
    sasa_pol_wat = bmean(sasa_pol, w_wat)
    sasa_pol_min = float(sasa_pol.min())
    sasa_pol_max = float(sasa_pol.max())
    sasa_tot_mem = bmean(sasa_tot, w_mem)
    sasa_hba_mem = bmean(sasa_hba, w_mem)
    sasa_hbd_mem = bmean(sasa_hbd, w_mem)
    imhb_mem = bmean(imhb_cnt, w_mem)
    imhb_wat = bmean(imhb_cnt, w_wat)
    bbox_l3_mem = bmean(bbox_l3, w_mem)
    seelig2_mem = bmean(seelig2, w_mem)

    # Cryo-EM ABCB1 (7A69: 2287.1 A^3 cavity, 10 arom, 11 HBD, GLU875) & ABCG2 (6ETI: PHE439 clamp gap = 7.87-3.4 = 4.47 A)
    abcg2_clamp_fit = math.exp(-max(0.0, bbox_l3_mem - 4.47) ** 2 / 4.0)
    abcb1_vol_fill = mol_vol_3d / 2287.1
    abcb1_steric_fit = float((bmean(bbox_l1, w_mem) <= 20.93) and (bmean(bbox_l2, w_mem) <= 15.02) and (bbox_l3_mem <= 13.89))

    return {
        "conf_success": 1.0,
        "conf_count": float(n_k),
        "conf_e_span": float(e_mem_arr.max() - e_mem_arr.min()),
        "conf_reorg_strain": float(bmean(e_mem_arr, w_wat) - bmean(e_mem_arr, w_mem)),
        "sasa_total_mem": sasa_tot_mem,
        "sasa_polar_mem": sasa_pol_mem,
        "sasa_polar_wat": sasa_pol_wat,
        "sasa_polar_min": sasa_pol_min,
        "sasa_polar_max": sasa_pol_max,
        "delta_sasa_polar_cham": sasa_pol_wat - sasa_pol_mem,
        "sasa_polar_range": sasa_pol_max - sasa_pol_min,
        "sasa_polar_shield_frac": 1.0 - sasa_pol_min / max(1.0, sasa_pol_max),
        "sasa_polar_frac_mem": sasa_pol_mem / max(1.0, sasa_tot_mem),
        "tpsa_minus_sasa_polar_min": tpsa_2d - sasa_pol_min,
        "sasa_hbd_mem": sasa_hbd_mem,
        "sasa_hba_mem": sasa_hba_mem,
        "sasa_nonpolar_mem": bmean(sasa_np, w_mem),
        "sasa_arom_mem": bmean(sasa_arom, w_mem),
        "dg_solv_wat_boltz": bmean(dg_solv_wat, w_wat),
        "dg_solv_mem_boltz": bmean(dg_solv_wat, w_mem),
        "ddg_transfer_cham": bmean(dg_solv_wat, w_mem) - bmean(dg_solv_wat, w_wat),
        "imhb_mem": imhb_mem,
        "imhb_wat": imhb_wat,
        "imhb_max": float(imhb_cnt.max()),
        "imhb_min": float(imhb_cnt.min()),
        "imhb_gain_mem": imhb_mem - imhb_wat,
        "effective_free_hbd_mem": max(0.0, float(n_hbd) - imhb_mem),
        "imhb_has_frac": float(np.mean(imhb_cnt > 0)),
        "dipole_mem": bmean(dipole_arr, w_mem),
        "dipole_wat": bmean(dipole_arr, w_wat),
        "delta_dipole_cham": bmean(dipole_arr, w_wat) - bmean(dipole_arr, w_mem),
        "amphi_dist_mem": bmean(amphi_arr, w_mem),
        "mol_vol_3d": mol_vol_3d,
        "cs_area_min_mem": bmean(cs_area_arr, w_mem),
        "cs_area_best_conf": float(cs_area_arr.min()),
        "bbox_l1_mem": bmean(bbox_l1, w_mem),
        "bbox_l2_mem": bmean(bbox_l2, w_mem),
        "bbox_l3_mem": bbox_l3_mem,
        "rg_mem": bmean(rg_arr, w_mem),
        "rg_wat": bmean(rg_arr, w_wat),
        "delta_rg_cham": bmean(rg_arr, w_wat) - bmean(rg_arr, w_mem),
        "rg_std": float(rg_arr.std()),
        "npr1_mem": bmean(npr1_arr, w_mem),
        "npr2_mem": bmean(npr2_arr, w_mem),
        "asphericity_mem": bmean(asph_arr, w_mem),
        "eccentricity_mem": bmean(ecc_arr, w_mem),
        "spherocity_mem": bmean(sph_arr, w_mem),
        "pbf_mem": bmean(pbf_arr, w_mem),
        "seelig_type1_mem": bmean(seelig1, w_mem),
        "seelig_type2_mem": seelig2_mem,
        "seelig_type2_triad_mem": bmean(seelig2_triad, w_mem),
        "abcb1_vol_fill_7a69": abcb1_vol_fill,
        "abcb1_steric_fit_7a69": abcb1_steric_fit,
        "abcb1_arom_hba_7a69": float(n_arom) * sasa_hba_mem / 100.0,
        "abcb1_glu875_cation_7a69": f_cat * float(n_arom) * seelig2_mem,
        "abcg2_phe439_clamp_6eti": abcg2_clamp_fit,
        "abcg2_planar_arom_6eti": abcg2_clamp_fit * (1.0 - fsp3) * float(n_arom),
        "abcg2_anion_planar_6eti": (f_ani + float(sulfon_cnt > 0)) * abcg2_clamp_fit,
    }


def featurize_one(args):
    idx, smi, do_3d = args
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return idx, {}

    # 1. Standard 2D physicochemical & topological RDKit descriptors
    mw = float(Descriptors.MolWt(mol))
    clogp = float(Crippen.MolLogP(mol))
    molmr = float(Crippen.MolMR(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    tpsa_no_sp = float(rdMolDescriptors.CalcTPSA(mol, includeSandP=False))
    tpsa_sp = float(rdMolDescriptors.CalcTPSA(mol, includeSandP=True))
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    rotb = int(Lipinski.NumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    n_arom = int(rdMolDescriptors.CalcNumAromaticRings(mol))
    n_heavy = int(mol.GetNumHeavyAtoms())

    feats = {
        "mw": mw,
        "exact_mw": float(Descriptors.ExactMolWt(mol)),
        "heavy_atoms": float(n_heavy),
        "clogp": clogp,
        "mol_mr": molmr,
        "tpsa": tpsa,
        "tpsa_sp": tpsa_sp,
        "tpsa_sp_diff": tpsa_sp - tpsa_no_sp,
        "labute_asa": float(rdMolDescriptors.CalcLabuteASA(mol)),
        "hbd": float(hbd),
        "hba": float(hba),
        "hbd_plus_hba": float(hbd + hba),
        "hbd_over_hba": float(hbd) / max(1.0, float(hba)),
        "rotb": float(rotb),
        "fsp3": fsp3,
        "ring_count": float(rdMolDescriptors.CalcNumRings(mol)),
        "arom_rings": float(n_arom),
        "aliph_rings": float(rdMolDescriptors.CalcNumAliphaticRings(mol)),
        "sat_rings": float(rdMolDescriptors.CalcNumSaturatedRings(mol)),
        "heteroatoms": float(rdMolDescriptors.CalcNumHeteroatoms(mol)),
        "heteroatom_frac": float(rdMolDescriptors.CalcNumHeteroatoms(mol)) / max(1.0, float(n_heavy)),
        "arom_heterocycles": float(rdMolDescriptors.CalcNumAromaticHeterocycles(mol)),
        "aliph_heterocycles": float(rdMolDescriptors.CalcNumAliphaticHeterocycles(mol)),
        "spiro_atoms": float(rdMolDescriptors.CalcNumSpiroAtoms(mol)),
        "bridgehead_atoms": float(rdMolDescriptors.CalcNumBridgeheadAtoms(mol)),
        "amide_bonds": float(rdMolDescriptors.CalcNumAmideBonds(mol)),
        "hall_kier_alpha": float(Descriptors.HallKierAlpha(mol)),
        "bertz_ct": float(Descriptors.BertzCT(mol)),
        "balaban_j": float(Descriptors.BalabanJ(mol)),
        "chi0v": float(Descriptors.Chi0v(mol)),
        "chi1v": float(Descriptors.Chi1v(mol)),
        "chi2v": float(Descriptors.Chi2v(mol)),
        "kappa1": float(Descriptors.Kappa1(mol)),
        "kappa2": float(Descriptors.Kappa2(mol)),
        "kappa3": float(Descriptors.Kappa3(mol)),
        "qed": float(QED.qed(mol)),
        "n_fluorine": float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 9)),
        "n_chlorine": float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 17)),
        "n_halogen": float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() in (9, 17, 35, 53))),
        "n_oxygen": float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 8)),
        "n_nitrogen": float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 7)),
        "n_sulfur": float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 16)),
        "n_nhoh": float(Lipinski.NHOHCount(mol)),
        "n_no": float(Lipinski.NOCount(mol)),
        "tpsa_per_mw": tpsa / max(1.0, mw),
        "clogp_minus_tpsa_norm": clogp - tpsa / 50.0,
    }

    # Partial charges & VSA buckets (2D electronic & lipophilicity surface distributions)
    try:
        AllChem.ComputeGasteigerCharges(mol)
        qs = [float(a.GetProp("_GasteigerCharge")) for a in mol.GetAtoms()]
        qs = [q for q in qs if math.isfinite(q)]
        feats["q_max"] = max(qs) if qs else 0.0
        feats["q_min"] = min(qs) if qs else 0.0
        feats["q_abs_max"] = max(abs(q) for q in qs) if qs else 0.0
        feats["q_span"] = feats["q_max"] - feats["q_min"]
    except Exception:
        feats["q_max"] = feats["q_min"] = feats["q_abs_max"] = feats["q_span"] = 0.0

    for i, val in enumerate(rdMolDescriptors.PEOE_VSA_(mol)):
        feats[f"peoe_vsa_{i+1}"] = float(val)
    for i, val in enumerate(rdMolDescriptors.SMR_VSA_(mol)):
        feats[f"smr_vsa_{i+1}"] = float(val)
    for i, val in enumerate(rdMolDescriptors.SlogP_VSA_(mol)):
        feats[f"slogp_vsa_{i+1}"] = float(val)

    # 2. Functional group SMARTS counts
    sm_counts = {}
    for k, pat in COMPILED_SMARTS.items():
        cnt = len(mol.GetSubstructMatches(pat)) if pat is not None else 0
        sm_counts[k] = cnt
        feats[f"fg_{k}"] = float(cnt)

    # 3. Physiological pH 7.4 ionization & LeiCNS pH-partitioning
    ph_feats = estimate_heuristic_pka_and_ph(mol, sm_counts, clogp)
    feats.update(ph_feats)
    feats["cns_mpo"] = calculate_cns_mpo(mw, clogp, ph_feats["heur_logd_74"], tpsa, float(hbd), ph_feats["heur_pka_base"])

    # 4. 3D Conformer Ensemble Chameleonicity + IMHB + Cryo-EM ABCB1/ABCG2 Pharmacophore
    if do_3d:
        f3d = compute_3d_ensemble_features(
            mol,
            f_cat=ph_feats["heur_f_cation_74"],
            f_ani=ph_feats["heur_f_anion_74"],
            fsp3=fsp3,
            n_arom=n_arom,
            n_hbd=hbd,
            tpsa_2d=tpsa,
            sulfon_cnt=sm_counts["sulfonamide_nh"],
            n_confs=25,
        )
        feats.update(f3d)

    # Replace any non-finite with 0.0
    for k, v in list(feats.items()):
        if not (isinstance(v, (int, float)) and math.isfinite(v)):
            feats[k] = 0.0
    return idx, feats


def featurize_dataset(csv_path: Path, out_path: Path, do_3d: bool = True, workers: int = 12):
    t0 = time.time()
    df = pd.read_csv(csv_path)
    tasks = [(i, smi, do_3d) for i, smi in enumerate(df["canonical_smiles"].tolist())]
    results = [None] * len(tasks)
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for idx, feats in ex.map(featurize_one, tasks, chunksize=8):
            results[idx] = feats
    feat_df = pd.DataFrame(results).fillna(0.0)
    feat_df.insert(0, "ik14", df["ik14"].values)
    feat_df.to_parquet(out_path) if out_path.suffix == ".parquet" else feat_df.to_csv(out_path, index=False)
    dt = time.time() - t0
    print(f"Featurized {csv_path.name} (do_3d={do_3d}): shape={feat_df.shape} in {dt:.1f}s -> {out_path.name}", flush=True)
    return feat_df


if __name__ == "__main__":
    # Compute full 2D + pH 7.4 + 3D ETKDGv3/MMFF94s/rdFreeSASA chameleonicity + cryo-EM features for kpuu_master!
    feat_kpuu = featurize_dataset(CUR / "kpuu_master.csv", FEAT_DIR / "kpuu_mechanistic_features.csv", do_3d=True, workers=12)
    # Report summary of 3D chameleonicity & IMHB physics!
    print("  3D conf success rate:", f"{100*feat_kpuu['conf_success'].mean():.2f}%")
    print("  Mean chameleonic delta_SASA_polar:", f"{feat_kpuu['delta_sasa_polar_cham'].mean():.2f} A^2 (max={feat_kpuu['delta_sasa_polar_cham'].max():.2f})")
    print("  Molecules forming 3D IMHBs (>0):", f"{int((feat_kpuu['imhb_max'] > 0).sum())}/{len(feat_kpuu)} ({100*(feat_kpuu['imhb_max']>0).mean():.1f}%)")
    print("  Mean Seelig Type-II 3D HBA pairs:", f"{feat_kpuu['seelig_type2_mem'].mean():.2f}")
