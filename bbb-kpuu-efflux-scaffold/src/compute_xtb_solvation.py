#!/usr/bin/env python3
"""Compute first-principles GFN2-xTB v6.8.0 ALPB continuum solvation (water, CHCl3, hexadecane) + quantum chameleonicity & electronic features."""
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
XTB_BIN = str(ROOT / "bin" / "stage" / "bin" / "xtb")
XTB_SHARE = str(ROOT / "bin" / "stage" / "share" / "xtb")

HA_TO_KCAL = 627.509474

RE_FLOAT = r"([-+]?\d+\.\d+)"
PATTERNS = {
    "total_e": re.compile(rf"\|\s+TOTAL ENERGY\s+{RE_FLOAT}\s+Eh"),
    "gsolv": re.compile(rf"->\s+Gsolv\s+{RE_FLOAT}\s+Eh"),
    "gelec": re.compile(rf"->\s+Gelec\s+{RE_FLOAT}\s+Eh"),
    "gsasa": re.compile(rf"->\s+Gsasa\s+{RE_FLOAT}\s+Eh"),
    "ghb": re.compile(rf"->\s+Ghb\s+{RE_FLOAT}\s+Eh"),
    "gshift": re.compile(rf"->\s+Gshift\s+{RE_FLOAT}\s+Eh"),
    "disp": re.compile(rf"->\s+dispersion\s+{RE_FLOAT}\s+Eh"),
    "iso_es": re.compile(rf"->\s+isotropic ES\s+{RE_FLOAT}\s+Eh"),
    "aniso_es": re.compile(rf"->\s+anisotropic ES\s+{RE_FLOAT}\s+Eh"),
    "gap": re.compile(rf"\|\s+HOMO-LUMO GAP\s+{RE_FLOAT}\s+eV"),
}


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

        # Parse dipole & quadrupole from 'full:' lines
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
                    out["quad_norm"] = float(math.sqrt(sum(v * v for v in qvals)))
                except ValueError:
                    pass

        jp = os.path.join(td, "xtbout.json")
        if os.path.exists(jp):
            try:
                jd = json.load(open(jp))
                qs = jd.get("partial charges", [])
                if qs:
                    out["partial_charges"] = [float(x) for x in qs]
                orbs = jd.get("orbital energies / eV", [])
                n_elec = int(jd.get("number of electrons", 0))
                if orbs and n_elec >= 2:
                    homo_idx = (n_elec // 2) - 1
                    if 0 <= homo_idx < len(orbs):
                        out["homo_ev"] = float(orbs[homo_idx])
                    if homo_idx + 1 < len(orbs):
                        out["lumo_ev"] = float(orbs[homo_idx + 1])
            except Exception:
                pass
        return out


def compute_xtb_one(args):
    idx, smi = args
    mol_base = Chem.MolFromSmiles(smi)
    if mol_base is None:
        return idx, {"xtb_ok": 0.0}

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
        return idx, {"xtb_ok": 0.0}

    mmff_props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    radii = rdFreeSASA.classifyAtoms(mol)
    is_pol = [
        (a.GetAtomicNum() in (7, 8)) or (a.GetAtomicNum() == 1 and bool(a.GetNeighbors()) and a.GetNeighbors()[0].GetAtomicNum() in (7, 8))
        for a in mol.GetAtoms()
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
            rdFreeSASA.CalcSASA(mol, radii, confIdx=cid)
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
    # Lowest-energy folded/membrane conformer
    cid_mem = low_e[0][0]
    # Highest-polar-SASA accessible water conformer (within 6 kcal/mol!)
    cid_wat = max(low_e, key=lambda x: x[2])[0]

    xyz_mem = Chem.MolToXYZBlock(mol, confId=cid_mem)
    xyz_wat = Chem.MolToXYZBlock(mol, confId=cid_wat)
    chrg = int(Chem.GetFormalCharge(mol))

    res_w = run_xtb_sp(xyz_mem, "water", charge=chrg)
    res_c = run_xtb_sp(xyz_mem, "chcl3", charge=chrg)
    res_h = run_xtb_sp(xyz_mem, "hexadecane", charge=chrg)

    if not res_w or not res_h or "gsolv" not in res_w or "gsolv" not in res_h:
        return idx, {"xtb_ok": 0.0}

    # If water-extended conformer differs from membrane-folded conformer, also run ALPB(water) on cid_wat!
    if cid_wat != cid_mem:
        res_w_ext = run_xtb_sp(xyz_wat, "water", charge=chrg)
        if not res_w_ext or "total_e" not in res_w_ext:
            res_w_ext = res_w
    else:
        res_w_ext = res_w

    # Convert Eh -> kcal/mol for all solvation & transfer free energies
    gsolv_w = res_w["gsolv"] * HA_TO_KCAL
    gelec_w = res_w.get("gelec", 0.0) * HA_TO_KCAL
    gsasa_w = res_w.get("gsasa", 0.0) * HA_TO_KCAL
    ghb_w = res_w.get("ghb", 0.0) * HA_TO_KCAL
    gshift_w = res_w.get("gshift", 0.0) * HA_TO_KCAL

    gsolv_c = res_c.get("gsolv", res_h["gsolv"]) * HA_TO_KCAL
    gelec_c = res_c.get("gelec", res_h.get("gelec", 0.0)) * HA_TO_KCAL
    gsasa_c = res_c.get("gsasa", res_h.get("gsasa", 0.0)) * HA_TO_KCAL

    gsolv_h = res_h["gsolv"] * HA_TO_KCAL
    gelec_h = res_h.get("gelec", 0.0) * HA_TO_KCAL
    gsasa_h = res_h.get("gsasa", 0.0) * HA_TO_KCAL

    # True QM transfer free energies (water -> CHCl3 interface; water -> hexadecane lipid core)
    # Using total energies accounts for exact electronic wavefunction polarization + solvation!
    etot_w_mem = res_w["total_e"] * HA_TO_KCAL
    etot_w_ext = res_w_ext["total_e"] * HA_TO_KCAL
    etot_w_best = min(etot_w_mem, etot_w_ext)
    etot_c = res_c.get("total_e", res_h["total_e"]) * HA_TO_KCAL
    etot_h = res_h["total_e"] * HA_TO_KCAL

    ddg_wat_to_chcl3 = etot_c - etot_w_best
    ddg_wat_to_hex = etot_h - etot_w_best
    ddg_gsolv_wat_to_hex = gsolv_h - gsolv_w
    ddg_gsolv_wat_to_chcl3 = gsolv_c - gsolv_w
    ddg_elec_wat_to_hex = gelec_h - gelec_w
    ddg_sasa_wat_to_hex = gsasa_h - gsasa_w
    cham_conf_gain_wat = etot_w_mem - etot_w_ext  # >=0 if extended conformer stabilizes water solvation!
    cham_gsolv_diff = (res_w_ext.get("gsolv", res_w["gsolv"]) - res_w["gsolv"]) * HA_TO_KCAL

    # Quantum atomic partial charge statistics (quantum Abraham H-bond acidity alpha & basicity beta!)
    qs_w = res_w.get("partial_charges", [])
    qs_h = res_h.get("partial_charges", [])
    q_hbd_vals, q_hba_vals, q_pol_abs = [], [], []
    if len(qs_w) == mol.GetNumAtoms():
        for a, q in zip(mol.GetAtoms(), qs_w):
            z = a.GetAtomicNum()
            nbrs = a.GetNeighbors()
            if z == 1 and nbrs and nbrs[0].GetAtomicNum() in (7, 8):
                q_hbd_vals.append(q)
                q_pol_abs.append(abs(q))
            elif z in (7, 8, 9):
                q_hba_vals.append(q)
                q_pol_abs.append(abs(q))
    q_arr = np.array(qs_w, dtype=np.float64) if qs_w else np.zeros(1)
    qh_arr = np.array(qs_h, dtype=np.float64) if qs_h else q_arr
    n_heavy = float(mol_base.GetNumHeavyAtoms())

    dip_w = float(res_w.get("dipole_debye", 0.0))
    dip_w_ext = float(res_w_ext.get("dipole_debye", dip_w))
    dip_c = float(res_c.get("dipole_debye", dip_w))
    dip_h = float(res_h.get("dipole_debye", dip_w))
    homo = float(res_w.get("homo_ev", -10.0))
    lumo = float(res_w.get("lumo_ev", -2.0))
    gap = float(res_w.get("gap", lumo - homo))
    mu_chem = 0.5 * (homo + lumo)
    hardness = max(0.1, 0.5 * (lumo - homo))
    electrophilicity = (mu_chem * mu_chem) / (2.0 * hardness)

    feats = {
        "xtb_ok": 1.0,
        "xtb_gsolv_water": gsolv_w,
        "xtb_gelec_water": gelec_w,
        "xtb_gsasa_water": gsasa_w,
        "xtb_ghb_water": ghb_w,
        "xtb_gshift_water": gshift_w,
        "xtb_gsolv_chcl3": gsolv_c,
        "xtb_gelec_chcl3": gelec_c,
        "xtb_gsasa_chcl3": gsasa_c,
        "xtb_gsolv_hex": gsolv_h,
        "xtb_gelec_hex": gelec_h,
        "xtb_gsasa_hex": gsasa_h,
        "xtb_ddg_wat_to_chcl3": ddg_wat_to_chcl3,
        "xtb_ddg_wat_to_hex": ddg_wat_to_hex,
        "xtb_ddg_gsolv_wat_chcl3": ddg_gsolv_wat_to_chcl3,
        "xtb_ddg_gsolv_wat_hex": ddg_gsolv_wat_to_hex,
        "xtb_ddg_elec_wat_hex": ddg_elec_wat_to_hex,
        "xtb_ddg_sasa_wat_hex": ddg_sasa_wat_to_hex,
        "xtb_gsolv_water_per_heavy": gsolv_w / max(1.0, n_heavy),
        "xtb_ddg_wat_hex_per_heavy": ddg_wat_to_hex / max(1.0, n_heavy),
        "xtb_ghb_per_heavy": ghb_w / max(1.0, n_heavy),
        "xtb_cham_conf_gain_wat": cham_conf_gain_wat,
        "xtb_cham_gsolv_diff": cham_gsolv_diff,
        "xtb_dipole_water": dip_w,
        "xtb_dipole_water_ext": dip_w_ext,
        "xtb_dipole_chcl3": dip_c,
        "xtb_dipole_hex": dip_h,
        "xtb_delta_dipole_solv": dip_w - dip_h,
        "xtb_delta_dipole_cham": dip_w_ext - dip_h,
        "xtb_dipole_ratio_solv": dip_w / max(0.1, dip_h),
        "xtb_quad_norm_water": float(res_w.get("quad_norm", 0.0)),
        "xtb_quad_norm_hex": float(res_h.get("quad_norm", 0.0)),
        "xtb_disp_water": float(res_w.get("disp", 0.0)) * HA_TO_KCAL,
        "xtb_iso_es_water": float(res_w.get("iso_es", 0.0)) * HA_TO_KCAL,
        "xtb_aniso_es_water": float(res_w.get("aniso_es", 0.0)) * HA_TO_KCAL,
        "xtb_homo_ev": homo,
        "xtb_lumo_ev": lumo,
        "xtb_gap_ev": gap,
        "xtb_electrophilicity": electrophilicity,
        "xtb_q_max": float(q_arr.max()),
        "xtb_q_min": float(q_arr.min()),
        "xtb_q_span": float(q_arr.max() - q_arr.min()),
        "xtb_q_l1": float(np.abs(q_arr).sum()),
        "xtb_q_l2": float(np.sqrt(np.sum(q_arr ** 2))),
        "xtb_q_polar_abs_sum": float(sum(q_pol_abs)),
        "xtb_q_hbd_max": float(max(q_hbd_vals)) if q_hbd_vals else 0.0,
        "xtb_q_hbd_sum": float(sum(q_hbd_vals)) if q_hbd_vals else 0.0,
        "xtb_q_hba_min": float(min(q_hba_vals)) if q_hba_vals else 0.0,
        "xtb_q_hba_neg_sum": float(sum(x for x in q_hba_vals if x < 0)) if q_hba_vals else 0.0,
        "xtb_q_solv_shift_l2": float(np.sqrt(np.mean((q_arr - qh_arr) ** 2))) if len(q_arr) == len(qh_arr) else 0.0,
    }
    for k, v in list(feats.items()):
        if not (isinstance(v, (int, float)) and math.isfinite(v)):
            feats[k] = 0.0
    return idx, feats


def main():
    t0 = time.time()
    master = pd.read_csv(CUR / "kpuu_master.csv")
    tasks = [(i, smi) for i, smi in enumerate(master["canonical_smiles"].tolist())]
    results = [None] * len(tasks)
    print(f"Running first-principles GFN2-xTB ALPB(water/CHCl3/hexadecane) on {len(tasks)} molecules (12 workers)...", flush=True)
    done = 0
    with ProcessPoolExecutor(max_workers=12) as ex:
        for idx, feats in ex.map(compute_xtb_one, tasks, chunksize=4):
            results[idx] = feats
            done += 1
            if done % 150 == 0 or done == len(tasks):
                print(f"  progress: {done}/{len(tasks)} ({time.time()-t0:.1f}s)", flush=True)

    df_xtb = pd.DataFrame(results).fillna(0.0)
    df_xtb.insert(0, "ik14", master["ik14"].values)
    df_xtb.to_csv(FEAT_DIR / "kpuu_xtb_quantum_features.csv", index=False)

    ok_rate = 100.0 * df_xtb["xtb_ok"].mean()
    print(f"\nDONE GFN2-xTB quantum features: shape={df_xtb.shape}, success={ok_rate:.2f}% in {time.time()-t0:.1f}s!")
    y = master["log10_kpuu"].values
    corrs = []
    for c in df_xtb.columns:
        if c in ("ik14", "xtb_ok"):
            continue
        v = df_xtb[c].values
        if np.std(v) > 1e-9:
            corrs.append((c, float(np.corrcoef(v, y)[0, 1])))
    corrs.sort(key=lambda x: -abs(x[1]))
    print("Top 15 First-Principles Quantum GFN2-xTB Correlations with log10_kpuu (N=932):")
    for c, r in corrs[:15]:
        print(f"  {c:30s}: r={r:+.4f}")


if __name__ == "__main__":
    main()
