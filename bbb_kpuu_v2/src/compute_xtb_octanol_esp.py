#!/usr/bin/env python3
"""Compute first-principles GFN2-xTB v6.8.0 ALPB(octanol) solvation, quantum Delta-logP (oct-hex / oct-chcl3),
and 3D Politzer-Murray GIPF Surface Electrostatic Potential (ESP) + ESP-weighted Seelig ABCB1 pharmacophore
on BOTH folded (low-dielectric membrane) and extended (aqueous) 3D conformers.
"""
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
from rdkit.Chem import AllChem, rdFreeSASA

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT_DIR = ROOT / "data" / "features"
XTB_BIN = str(ROOT / "bin" / "xtb")
XTB_SHARE = str(ROOT / "bin" / "share_xtb")

HA_TO_KCAL = 627.509474
RT_LN10_298 = 1.3642  # kcal/mol per log10 unit at 298.15 K
COULOMB_KCAL_A = 332.0637  # e^2 / (4*pi*eps0) in kcal/mol * A

RE_FLOAT = r"([-+]?\d+\.\d+)"
PATTERNS = {
    "total_e": re.compile(rf"\|\s+TOTAL ENERGY\s+{RE_FLOAT}\s+Eh"),
    "gsolv": re.compile(rf"->\s+Gsolv\s+{RE_FLOAT}\s+Eh"),
    "gelec": re.compile(rf"->\s+Gelec\s+{RE_FLOAT}\s+Eh"),
    "gsasa": re.compile(rf"->\s+Gsasa\s+{RE_FLOAT}\s+Eh"),
    "ghb": re.compile(rf"->\s+Ghb\s+{RE_FLOAT}\s+Eh"),
}

# Bondi van der Waals radii (Angstroms) for Fibonacci molecular surface
VDW_RADII = {
    1: 1.20, 5: 1.92, 6: 1.70, 7: 1.55, 8: 1.52, 9: 1.47,
    14: 2.10, 15: 1.80, 16: 1.80, 17: 1.75, 35: 1.85, 53: 1.98,
}


def fibonacci_sphere(n_pts: int = 32) -> np.ndarray:
    idx = np.arange(n_pts, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_pts)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    return np.column_stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)])


UNIT_SPHERE = fibonacci_sphere(32)


def run_xtb_sp(xyz_str: str, solvent: str, charge: int = 0) -> dict:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["XTBPATH"] = XTB_SHARE

    with tempfile.TemporaryDirectory() as td:
        xyz_p = os.path.join(td, "mol.xyz")
        with open(xyz_p, "w") as f:
            f.write(xyz_str)
        cmd = [XTB_BIN, "mol.xyz", "--gfn", "2", "--alpb", solvent, "--sp", "--json", "--chrg", str(charge)]
        try:
            res = subprocess.run(cmd, cwd=td, env=env, capture_output=True, text=True, timeout=45)
        except Exception:
            return {}
        if res.returncode != 0:
            return {}

        out = {}
        txt = res.stdout
        for k, pat in PATTERNS.items():
            m = pat.search(txt)
            if m:
                out[k] = float(m.group(1))

        full_lines = [ln.strip() for ln in txt.splitlines() if ln.strip().startswith("full:")]
        if len(full_lines) >= 1:
            parts = full_lines[0].split()
            if len(parts) >= 5:
                try:
                    out["dipole_debye"] = float(parts[4])
                except ValueError:
                    pass
        if len(full_lines) >= 2:
            parts = full_lines[1].split()
            if len(parts) >= 7:
                try:
                    qvals = [float(x) for x in parts[1:7]]
                    # Build symmetric 3x3 traceless quadrupole tensor [xx, xy, yy, xz, yz, zz]
                    Q = np.array([
                        [qvals[0], qvals[1], qvals[3]],
                        [qvals[1], qvals[2], qvals[4]],
                        [qvals[3], qvals[4], qvals[5]],
                    ], dtype=np.float64)
                    eig = np.sort(np.linalg.eigvalsh(Q))
                    out["quad_eig_max"] = float(eig[-1])
                    out["quad_eig_min"] = float(eig[0])
                    out["quad_aniso"] = float(eig[-1] - eig[0])
                except ValueError:
                    pass

        jp = os.path.join(td, "xtbout.json")
        if os.path.exists(jp):
            try:
                jd = json.load(open(jp))
                qs = jd.get("partial charges", [])
                if qs:
                    out["partial_charges"] = np.array([float(x) for x in qs], dtype=np.float64)
            except Exception:
                pass
        return out


def compute_surface_esp_gipf(pos: np.ndarray, atomic_nums: list, charges: np.ndarray, hba_indices: list, scale: float = 1.15) -> dict:
    """Compute Politzer-Murray GIPF Quantum Surface Electrostatic Potential descriptors on the molecular vdW surface."""
    n_atoms = len(atomic_nums)
    if len(charges) != n_atoms or n_atoms == 0:
        return {}
    radii = np.array([VDW_RADII.get(z, 1.70) * scale for z in atomic_nums], dtype=np.float64)

    # Generate solvent-exposed Fibonacci surface points around every atom
    pts_list = []
    areas_list = []
    owner_list = []
    for i in range(n_atoms):
        cand = pos[i] + radii[i] * UNIT_SPHERE  # (32, 3)
        # Keep only points outside all other atoms' scaled vdW spheres
        d2 = np.sum((cand[:, None, :] - pos[None, :, :]) ** 2, axis=-1)  # (32, n_atoms)
        d2[:, i] = 1e9
        inside = np.any(d2 < (radii[None, :] ** 2 - 1e-6), axis=1)
        exposed = cand[~inside]
        if len(exposed) > 0:
            pts_list.append(exposed)
            pt_area = 4.0 * math.pi * (radii[i] ** 2) / len(UNIT_SPHERE)
            areas_list.append(np.full(len(exposed), pt_area, dtype=np.float64))
            owner_list.append(np.full(len(exposed), i, dtype=np.int32))

    if not pts_list:
        return {}
    pts = np.vstack(pts_list)  # (M, 3)
    areas = np.concatenate(areas_list)
    owners = np.concatenate(owner_list)

    # Exact Coulomb ESP V(r) = sum_i q_i / |r - R_i| in kcal/mol (per unit +e test charge)
    dists = np.linalg.norm(pts[:, None, :] - pos[None, :, :], axis=-1)
    dists = np.maximum(dists, 0.5)
    esp = (COULOMB_KCAL_A * (1.0 / dists) @ charges)  # (M,)

    tot_area = float(areas.sum())
    w = areas / max(tot_area, 1e-6)
    v_mean = float(np.dot(w, esp))
    pi_pol = float(np.dot(w, np.abs(esp - v_mean)))

    pos_mask = esp > 0.0
    neg_mask = esp < 0.0
    if pos_mask.any():
        wp = areas[pos_mask] / areas[pos_mask].sum()
        vpos_mean = float(np.dot(wp, esp[pos_mask]))
        var_pos = float(np.dot(wp, (esp[pos_mask] - vpos_mean) ** 2))
        v_max = float(np.percentile(esp[pos_mask], 99.0))
        v_max_abs = float(esp[pos_mask].max())
        area_pos = float(areas[pos_mask].sum())
    else:
        vpos_mean = var_pos = v_max = v_max_abs = area_pos = 0.0

    if neg_mask.any():
        wn = areas[neg_mask] / areas[neg_mask].sum()
        vneg_mean = float(np.dot(wn, esp[neg_mask]))
        var_neg = float(np.dot(wn, (esp[neg_mask] - vneg_mean) ** 2))
        v_min = float(np.percentile(esp[neg_mask], 1.0))
        v_min_abs = float(esp[neg_mask].min())
        area_neg = float(areas[neg_mask].sum())
    else:
        vneg_mean = var_neg = v_min = v_min_abs = area_neg = 0.0

    var_tot = var_pos + var_neg
    nu_bal = float((var_pos * var_neg) / (var_tot ** 2)) if var_tot > 1e-6 else 0.0

    # High-polarity ESP surface areas (direct quantum H-bond donor/acceptor surface descriptors!)
    area_gt15 = float(areas[esp > 15.0].sum())
    area_gt25 = float(areas[esp > 25.0].sum())
    area_lt_m15 = float(areas[esp < -15.0].sum())
    area_lt_m25 = float(areas[esp < -25.0].sum())
    area_polar_esp = area_gt15 + area_lt_m15

    # ESP-weighted Seelig Type-II P-gp H-bond acceptor strength (ABCB1 7A69 Gln/Tyr donor cage!)
    # Each HBA's effective basicity beta_i = max(0, -min ESP on that HBA's surface) / 25.0
    esp_seelig2_weighted = 0.0
    esp_hba_beta_sum = 0.0
    if len(hba_indices) >= 1:
        betas = []
        for ai in hba_indices:
            amask = owners == ai
            if amask.any():
                b_i = max(0.0, -float(esp[amask].min())) / 25.0
            else:
                b_i = max(0.0, -float(charges[ai])) * 2.0
            betas.append(b_i)
        betas = np.array(betas, dtype=np.float64)
        esp_hba_beta_sum = float(betas.sum())
        if len(hba_indices) >= 2:
            hba_pos = pos[hba_indices]
            dmat = np.linalg.norm(hba_pos[:, None, :] - hba_pos[None, :, :], axis=-1)
            iu = np.triu_indices(len(hba_indices), k=1)
            pdists = dmat[iu]
            pair_mask = (pdists >= 3.95) & (pdists <= 5.25)
            if pair_mask.any():
                b_prod = betas[iu[0][pair_mask]] * betas[iu[1][pair_mask]]
                esp_seelig2_weighted = float(b_prod.sum())

    return {
        "esp_vmax": v_max,
        "esp_vmax_abs": v_max_abs,
        "esp_vmin": v_min,
        "esp_vmin_abs": v_min_abs,
        "esp_span": v_max - v_min,
        "esp_vpos_mean": vpos_mean,
        "esp_vneg_mean": vneg_mean,
        "esp_var_pos": var_pos,
        "esp_var_neg": var_neg,
        "esp_var_tot": var_tot,
        "esp_nu_balance": nu_bal,
        "esp_nu_x_vartot": nu_bal * var_tot,  # Politzer-Murray classic solvation interaction product!
        "esp_pi_polarity": pi_pol,
        "esp_area_gt15": area_gt15,
        "esp_area_gt25": area_gt25,
        "esp_area_lt_m15": area_lt_m15,
        "esp_area_lt_m25": area_lt_m25,
        "esp_area_polar15": area_polar_esp,
        "esp_frac_polar15": area_polar_esp / max(tot_area, 1.0),
        "esp_frac_neg": area_neg / max(tot_area, 1.0),
        "esp_hba_beta_sum": esp_hba_beta_sum,
        "esp_seelig2_weighted": esp_seelig2_weighted,
    }


def compute_one(args):
    idx, smi, gsolv_w_ref, gsolv_c_ref, gsolv_h_ref = args
    mol_base = Chem.MolFromSmiles(smi)
    if mol_base is None:
        return idx, {"xtb_v2_ok": 0.0}

    mol = Chem.AddHs(mol_base)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.pruneRmsThresh = 0.5
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = True
    params.numThreads = 1

    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=15, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=6, params=params))
    if not cids:
        return idx, {"xtb_v2_ok": 0.0}

    mmff_props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    radii_sasa = rdFreeSASA.classifyAtoms(mol)
    is_pol = [
        (a.GetAtomicNum() in (7, 8)) or (a.GetAtomicNum() == 1 and bool(a.GetNeighbors()) and a.GetNeighbors()[0].GetAtomicNum() in (7, 8))
        for a in mol.GetAtoms()
    ]
    atomic_nums = [a.GetAtomicNum() for a in mol.GetAtoms()]
    hba_indices = [
        a.GetIdx() for a in mol.GetAtoms()
        if (a.GetAtomicNum() == 8) or (a.GetAtomicNum() == 9)
        or (a.GetAtomicNum() == 7 and a.GetFormalCharge() <= 0 and not (a.GetIsAromatic() and a.GetTotalNumHs() > 0))
    ]

    conf_data = []
    for cid in cids:
        try:
            if mmff_props is not None:
                ff = AllChem.MMFFGetMoleculeForceField(mol, mmff_props, confId=cid)
                if ff is not None:
                    ff.Minimize(maxIts=250)
                    e = float(ff.CalcEnergy())
                else:
                    e = 0.0
            else:
                ff = AllChem.UFFGetMoleculeForceField(mol, confId=cid)
                if ff is not None:
                    ff.Minimize(maxIts=250)
                    e = float(ff.CalcEnergy())
                else:
                    e = 0.0
            rdFreeSASA.CalcSASA(mol, radii_sasa, confIdx=cid)
            psasa = sum(float(a.GetProp("SASA")) for a, p in zip(mol.GetAtoms(), is_pol) if p)
            if math.isfinite(e):
                conf_data.append((cid, e, psasa))
        except Exception:
            continue

    if not conf_data:
        conf_data = [(cids[0], 0.0, 0.0)]
    conf_data.sort(key=lambda x: x[1])
    e_min = conf_data[0][1]
    low_e = [c for c in conf_data if c[1] - e_min <= 6.0]
    cid_fold = low_e[0][0]
    cid_ext = max(low_e, key=lambda x: x[2])[0]

    xyz_fold = Chem.MolToXYZBlock(mol, confId=cid_fold)
    xyz_ext = Chem.MolToXYZBlock(mol, confId=cid_ext)
    chrg = int(Chem.GetFormalCharge(mol))

    res_oct_fold = run_xtb_sp(xyz_fold, "octanol", charge=chrg)
    if not res_oct_fold or "gsolv" not in res_oct_fold:
        return idx, {"xtb_v2_ok": 0.0}

    if cid_ext != cid_fold:
        res_oct_ext = run_xtb_sp(xyz_ext, "octanol", charge=chrg)
        if not res_oct_ext or "gsolv" not in res_oct_ext:
            res_oct_ext = res_oct_fold
    else:
        res_oct_ext = res_oct_fold

    # Octanol ALPB thermodynamics (kcal/mol)
    gsolv_oct_f = res_oct_fold["gsolv"] * HA_TO_KCAL
    gelec_oct_f = res_oct_fold.get("gelec", 0.0) * HA_TO_KCAL
    gsasa_oct_f = res_oct_fold.get("gsasa", 0.0) * HA_TO_KCAL
    ghb_oct_f = res_oct_fold.get("ghb", 0.0) * HA_TO_KCAL
    gsolv_oct_e = res_oct_ext["gsolv"] * HA_TO_KCAL
    ghb_oct_e = res_oct_ext.get("ghb", 0.0) * HA_TO_KCAL
    etot_oct_f = res_oct_fold["total_e"] * HA_TO_KCAL
    etot_oct_e = res_oct_ext["total_e"] * HA_TO_KCAL

    # First-principles Quantum logP_oct/wat and Seiler/Young/Abraham Delta-logP (octanol - hexadecane)!
    # Delta G(wat -> oct) = gsolv_oct - gsolv_wat -> logP_qm = (gsolv_wat - gsolv_oct) / 1.3642
    # Delta_logP_oct_hex = logP_oct - logP_hex = (gsolv_hex - gsolv_oct) / 1.3642 (pure H-bond desolvation penalty!)
    n_heavy = max(1.0, float(mol_base.GetNumHeavyAtoms()))
    qm_logp_oct_wat = (gsolv_w_ref - gsolv_oct_f) / RT_LN10_298
    qm_delta_logp_oct_hex = (gsolv_h_ref - gsolv_oct_f) / RT_LN10_298
    qm_delta_logp_oct_chcl3 = (gsolv_c_ref - gsolv_oct_f) / RT_LN10_298
    qm_ddg_oct_to_hex = gsolv_h_ref - gsolv_oct_f

    # Compute 3D Politzer-Murray GIPF Surface ESP on BOTH folded (membrane) and extended (aqueous/polar) conformers!
    pos_fold = mol.GetConformer(cid_fold).GetPositions()
    pos_ext = mol.GetConformer(cid_ext).GetPositions()
    q_fold = res_oct_fold.get("partial_charges", np.zeros(len(atomic_nums)))
    q_ext = res_oct_ext.get("partial_charges", q_fold)

    esp_fold = compute_surface_esp_gipf(pos_fold, atomic_nums, q_fold, hba_indices)
    esp_ext = compute_surface_esp_gipf(pos_ext, atomic_nums, q_ext, hba_indices) if cid_ext != cid_fold else esp_fold

    feats = {
        "xtb_v2_ok": 1.0,
        "xtb_gsolv_oct_fold": gsolv_oct_f,
        "xtb_gelec_oct_fold": gelec_oct_f,
        "xtb_gsasa_oct_fold": gsasa_oct_f,
        "xtb_ghb_oct_fold": ghb_oct_f,
        "xtb_gsolv_oct_ext": gsolv_oct_e,
        "xtb_ghb_oct_ext": ghb_oct_e,
        "xtb_cham_oct_etot_diff": etot_oct_f - etot_oct_e,
        "xtb_cham_oct_gsolv_diff": gsolv_oct_e - gsolv_oct_f,
        "xtb_dipole_oct_fold": float(res_oct_fold.get("dipole_debye", 0.0)),
        "xtb_quad_eig_max": float(res_oct_fold.get("quad_eig_max", 0.0)),
        "xtb_quad_eig_min": float(res_oct_fold.get("quad_eig_min", 0.0)),
        "xtb_quad_aniso": float(res_oct_fold.get("quad_aniso", 0.0)),
        "qm_logp_oct_wat": qm_logp_oct_wat,
        "qm_delta_logp_oct_hex": qm_delta_logp_oct_hex,
        "qm_delta_logp_oct_chcl3": qm_delta_logp_oct_chcl3,
        "qm_ddg_oct_to_hex": qm_ddg_oct_to_hex,
        "qm_delta_logp_per_heavy": qm_delta_logp_oct_hex / n_heavy,
    }
    for k, v in esp_fold.items():
        feats[f"{k}_fold"] = float(v)
    if esp_fold and esp_ext:
        feats["esp_cham_vmax_shield"] = float(esp_ext["esp_vmax"] - esp_fold["esp_vmax"])
        feats["esp_cham_vmin_shield"] = float(esp_fold["esp_vmin"] - esp_ext["esp_vmin"])
        feats["esp_cham_pi_shield"] = float(esp_ext["esp_pi_polarity"] - esp_fold["esp_pi_polarity"])
        feats["esp_cham_area15_shield"] = float(esp_ext["esp_area_polar15"] - esp_fold["esp_area_polar15"])
        feats["esp_cham_seelig2_diff"] = float(esp_ext["esp_seelig2_weighted"] - esp_fold["esp_seelig2_weighted"])

    for k, v in list(feats.items()):
        if not (isinstance(v, (int, float)) and math.isfinite(v)):
            feats[k] = 0.0
    return idx, feats


def main():
    t0 = time.time()
    tiers = pd.read_csv(CUR / "kpuu_tiers.csv")
    fxtb = pd.read_csv(FEAT_DIR / "kpuu_xtb_quantum_features.csv")
    assert list(tiers["ik14"]) == list(fxtb["ik14"])

    tasks = [
        (
            i,
            tiers["canonical_smiles"].iloc[i],
            float(fxtb["xtb_gsolv_water"].iloc[i]),
            float(fxtb["xtb_gsolv_chcl3"].iloc[i]),
            float(fxtb["xtb_gsolv_hex"].iloc[i]),
        )
        for i in range(len(tiers))
    ]
    results = [None] * len(tasks)
    print(f"Computing GFN2-xTB ALPB(octanol) + Quantum Delta-logP + 3D GIPF Surface ESP on {len(tasks)} molecules (14 workers)...", flush=True)
    done = 0
    with ProcessPoolExecutor(max_workers=14) as ex:
        for idx, d in ex.map(compute_one, tasks, chunksize=4):
            results[idx] = d
            done += 1
            if done % 150 == 0 or done == len(tasks):
                print(f"  progress: {done}/{len(tasks)} ({time.time()-t0:.1f}s)", flush=True)

    df = pd.DataFrame(results).fillna(0.0)
    df.insert(0, "ik14", tiers["ik14"].values)
    out_csv = FEAT_DIR / "kpuu_xtb_octanol_esp_v2.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nDONE GFN2-xTB Octanol + 3D ESP: shape={df.shape}, ok={100*df['xtb_v2_ok'].mean():.2f}% in {time.time()-t0:.1f}s -> {out_csv.name}", flush=True)

    # Diagnostic correlations on WT Rat (N=663)
    m = tiers["y_wt_rat"].notna().values
    y = tiers["y_wt_rat"].values[m]
    corrs = []
    for c in df.columns[1:]:
        if c == "xtb_v2_ok":
            continue
        v = df[c].values[m]
        if np.std(v) > 1e-9:
            corrs.append((c, float(np.corrcoef(v, y)[0, 1])))
    corrs.sort(key=lambda x: -abs(x[1]))
    print("Top 15 New Quantum Octanol / Delta-logP / 3D Surface ESP correlations with WT Rat log10(Kp,uu):")
    for c, r in corrs[:15]:
        print(f"  {c:32s}: r={r:+.4f}")


if __name__ == "__main__":
    main()
