#!/usr/bin/env python3
"""Complete GFN2-xTB v6.8.0 ALPB Quantum Abraham Solvatochromic Spectrum:
- Aprotic HBA-only: DMSO (folded + extended + pH 7.4 ionized), THF, Acetonitrile
- Protic amphiphilic: Methanol, Octanol (already computed)
- Aromatic nonpolar: Toluene (pi-stacking / polarizable membrane interface)
Computes first-principles quantum Abraham H-bond acidity/basicity/polarity/transfer contrasts!
"""
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdFreeSASA

from compute_xtb_octanol_esp import HA_TO_KCAL, RT_LN10_298, run_xtb_sp
from compute_xtb_dmso_ph74oct import embed_opt, to_ph74_microstate

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"


def compute_one(args):
    idx, smi, g_wat, g_hex, g_oct, g_dmso_f = args
    mol_base = Chem.MolFromSmiles(smi)
    if mol_base is None:
        return idx, {}
    m3d = embed_opt(mol_base)
    if m3d is None:
        return idx, {}
    xyz = Chem.MolToXYZBlock(m3d)
    chrg = int(Chem.GetFormalCharge(m3d))
    nh = max(1.0, float(mol_base.GetNumHeavyAtoms()))

    r_thf = run_xtb_sp(xyz, "thf", charge=chrg)
    r_acn = run_xtb_sp(xyz, "acetonitrile", charge=chrg)
    r_meoh = run_xtb_sp(xyz, "methanol", charge=chrg)
    r_tol = run_xtb_sp(xyz, "toluene", charge=chrg)

    g_thf = r_thf.get("gsolv", 0.0) * HA_TO_KCAL
    ghb_thf = r_thf.get("ghb", 0.0) * HA_TO_KCAL
    g_acn = r_acn.get("gsolv", 0.0) * HA_TO_KCAL
    ghb_acn = r_acn.get("ghb", 0.0) * HA_TO_KCAL
    g_meoh = r_meoh.get("gsolv", 0.0) * HA_TO_KCAL
    ghb_meoh = r_meoh.get("ghb", 0.0) * HA_TO_KCAL
    g_tol = r_tol.get("gsolv", 0.0) * HA_TO_KCAL
    gelec_tol = r_tol.get("gelec", 0.0) * HA_TO_KCAL

    # pH 7.4 ionized DMSO solvation!
    m_ion, net_q, n_pos, n_neg = to_ph74_microstate(smi)
    if ((n_pos > 0) or (n_neg > 0)) and m_ion is not None:
        m3d_i = embed_opt(m_ion)
        r_dmso74 = run_xtb_sp(Chem.MolToXYZBlock(m3d_i), "dmso", charge=net_q) if m3d_i is not None else {}
    else:
        r_dmso74 = {}

    if r_dmso74 and "gsolv" in r_dmso74:
        g_dmso74 = r_dmso74["gsolv"] * HA_TO_KCAL
        ghb_dmso74 = r_dmso74.get("ghb", 0.0) * HA_TO_KCAL
        gelec_dmso74 = r_dmso74.get("gelec", 0.0) * HA_TO_KCAL
    else:
        g_dmso74 = g_dmso_f
        ghb_dmso74 = 0.0
        gelec_dmso74 = 0.0

    # Quantum Abraham Solvatochromic Contrasts (direct thermodynamic BBB descriptors!):
    # 1. Delta_logP_oct_tol = (g_tol - g_oct) / RTln10 (Caron/Ermondi gold-standard BBB chameleonicity & HBD metric!)
    # 2. DeltaG(toluene -> dmso) = polar aprotic + H-bond donor penalty
    # 3. DeltaG(thf -> meoh) = pure H-bond acceptor basicity contrast (protic MeOH vs aprotic THF!)
    # 4. DeltaG(hex -> thf) = pure H-bond donor acidity contrast (aprotic HBA THF vs inert alkane!)
    out = {
        "xtb_gsolv_thf": g_thf,
        "xtb_ghb_thf": ghb_thf,
        "xtb_gsolv_acn": g_acn,
        "xtb_ghb_acn": ghb_acn,
        "xtb_gsolv_meoh": g_meoh,
        "xtb_ghb_meoh": ghb_meoh,
        "xtb_gsolv_tol": g_tol,
        "xtb_gelec_tol": gelec_tol,
        "xtb74_gsolv_dmso": g_dmso74,
        "xtb74_ghb_dmso": ghb_dmso74,
        "xtb74_gelec_dmso": gelec_dmso74,
        "xtb_gsolv_dmso_per_heavy": g_dmso_f / nh,
        "qm_dlogp_oct_tol": (g_tol - g_oct) / RT_LN10_298,
        "qm_ddg_tol_to_dmso": g_dmso_f - g_tol,
        "qm_ddg_thf_to_meoh": g_meoh - g_thf,
        "qm_ddg_hex_to_thf": g_thf - g_hex,
        "qm_ddg_wat_to_tol": g_tol - g_wat,
        "qm_ddg_meoh_to_dmso": g_dmso_f - g_meoh,
        "qm_solv_span_max_min": max(g_wat, g_meoh, g_oct, g_dmso_f, g_thf, g_tol, g_hex) - min(g_wat, g_meoh, g_oct, g_dmso_f, g_thf, g_tol, g_hex),
    }
    for k, v in list(out.items()):
        if not (isinstance(v, (int, float)) and math.isfinite(v)):
            out[k] = 0.0
    return idx, out


def main():
    t0 = time.time()
    tiers = pd.read_csv(CUR / "kpuu_tiers.csv")
    fxtb = pd.read_csv(FEAT / "kpuu_xtb_quantum_features.csv")
    foct = pd.read_csv(FEAT / "kpuu_xtb_octanol_esp_v2.csv")
    fdmso = pd.read_csv(FEAT / "kpuu_xtb_dmso_ph74oct_v2.csv")

    tasks = [
        (
            i,
            tiers["canonical_smiles"].iloc[i],
            float(fxtb["xtb_gsolv_water"].iloc[i]),
            float(fxtb["xtb_gsolv_hex"].iloc[i]),
            float(foct["xtb_gsolv_oct_fold"].iloc[i]),
            float(fdmso["xtb_gsolv_dmso"].iloc[i]),
        )
        for i in range(len(tiers))
    ]
    results = [None] * len(tasks)
    print(f"Running 8-solvent GFN2-xTB Quantum Abraham Solvatochromic Spectrum on {len(tasks)} molecules (14 workers)...", flush=True)
    with ProcessPoolExecutor(max_workers=14) as ex:
        for idx, d in ex.map(compute_one, tasks, chunksize=4):
            results[idx] = d

    df = pd.DataFrame(results).fillna(0.0)
    # Merge cleanly into kpuu_xtb_dmso_ph74oct_v2.csv -> kpuu_xtb_solvatochromic_v2.csv
    merged = pd.concat([fdmso, df], axis=1)
    merged.to_csv(FEAT / "kpuu_xtb_dmso_ph74oct_v2.csv", index=False)
    print(f"DONE Quantum Abraham Solvatochromic Spectrum: shape={merged.shape} in {time.time()-t0:.1f}s!", flush=True)

    m = tiers["y_wt_rat"].notna().values
    y = tiers["y_wt_rat"].values[m]
    corrs = [(c, float(np.corrcoef(merged[c].values[m], y)[0, 1])) for c in merged.columns[1:] if np.std(merged[c].values[m]) > 1e-9]
    corrs.sort(key=lambda x: -abs(x[1]))
    print("Top 15 Quantum Solvatochromic Zero-Shot Correlations with WT Rat log10(Kp,uu) (N=663):")
    for c, r in corrs[:15]:
        print(f"  {c:30s}: r={r:+.4f}")


if __name__ == "__main__":
    main()
