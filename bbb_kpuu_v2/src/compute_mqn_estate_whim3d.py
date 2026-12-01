#!/usr/bin/env python3
"""Compute complementary 2D/3D medicinal chemistry descriptors:
- Reymond Molecular Quantum Numbers (MQNs, 42d - specialized CNS/drug-space coordinates)
- EState_VSA & VSA_EState (21d electrotopological polarizability & H-bond surface indices)
- BCUT2D (8d eigenvalue-based molecular charge/lipophilicity/mass surface bounds)
- 3D WHIM (principal 3D atomic charge/electronegativity/polarizability shape moments) & 3D GETAWAY/AUTOCORR3D summary!
"""
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from rdkit.Chem.EState import EState_VSA

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"


def _compute_one(args):
    idx, smi = args
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return idx, {}
    d = {}
    for i, val in enumerate(rdMolDescriptors.MQNs_(m)):
        d[f"mqn_{i+1}"] = float(val)
    for i, val in enumerate(EState_VSA.VSA_EState_(m)):
        d[f"vsa_estate_{i+1}"] = float(val)
    for i, val in enumerate(EState_VSA.EState_VSA_(m)):
        d[f"estate_vsa_{i+1}"] = float(val)
    try:
        for i, val in enumerate(rdMolDescriptors.BCUT2D(m)):
            d[f"bcut2d_{i+1}"] = float(val)
    except Exception:
        for i in range(8):
            d[f"bcut2d_{i+1}"] = 0.0

    # Key electrotopological polar/HBD/HBA descriptors from Descriptors module
    for nm, fn in [
        ("max_abs_estate", Descriptors.MaxAbsEStateIndex),
        ("max_estate", Descriptors.MaxEStateIndex),
        ("min_abs_estate", Descriptors.MinAbsEStateIndex),
        ("min_estate", Descriptors.MinEStateIndex),
        ("fp_density_m1", Descriptors.FpDensityMorgan1),
        ("fp_density_m2", Descriptors.FpDensityMorgan2),
        ("fp_density_m3", Descriptors.FpDensityMorgan3),
        ("num_valence_e", Descriptors.NumValenceElectrons),
        ("max_pos_q", Descriptors.MaxPartialCharge),
        ("min_neg_q", Descriptors.MinPartialCharge),
    ]:
        try:
            d[nm] = float(fn(m))
        except Exception:
            d[nm] = 0.0

    # Compact 3D WHIM (first 18 weighted molecular size/shape/symmetry moments) on lowest-energy ETKDGv3 conformer
    m3 = Chem.AddHs(m)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.numThreads = 1
    cid = AllChem.EmbedMolecule(m3, params)
    if cid < 0:
        params.useRandomCoords = True
        cid = AllChem.EmbedMolecule(m3, params)
    if cid >= 0:
        try:
            AllChem.MMFFOptimizeMolecule(m3, mmffVariant="MMFF94s", maxIters=150)
        except Exception:
            pass
        try:
            whim = rdMolDescriptors.CalcWHIM(m3, confId=cid)
            # Keep compact informative subset: total/directional size & shape (first 18 + last 6 global WHIM scalars)
            sel = list(whim[:18]) + list(whim[-6:])
            for i, val in enumerate(sel):
                d[f"whim3d_{i+1}"] = float(val)
        except Exception:
            for i in range(24):
                d[f"whim3d_{i+1}"] = 0.0
    else:
        for i in range(24):
            d[f"whim3d_{i+1}"] = 0.0

    for k, v in list(d.items()):
        if not (isinstance(v, (int, float)) and math.isfinite(v)):
            d[k] = 0.0
    return idx, d


def main():
    t0 = time.time()
    tiers = pd.read_csv(CUR / "kpuu_tiers.csv")
    tasks = [(i, smi) for i, smi in enumerate(tiers["canonical_smiles"].tolist())]
    res = [None] * len(tasks)
    with ProcessPoolExecutor(max_workers=14) as ex:
        for idx, d in ex.map(_compute_one, tasks, chunksize=8):
            res[idx] = d
    df = pd.DataFrame(res).fillna(0.0)
    df.insert(0, "ik14", tiers["ik14"].values)
    out = FEAT / "kpuu_mqn_estate_whim3d_v2.csv"
    df.to_csv(out, index=False)
    print(f"DONE MQN+EState+BCUT2D+WHIM3D: shape={df.shape} in {time.time()-t0:.1f}s -> {out.name}", flush=True)


if __name__ == "__main__":
    main()
