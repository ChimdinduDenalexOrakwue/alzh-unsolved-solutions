#!/usr/bin/env python3
"""True 3D structure-based docking of all Kp,uu molecules into human cryo-EM
ABCB1 (PDB 7A69 inward-occluded + PDB 6C0V outward-facing ATP-bound) and
ABCG2 (PDB 6ETI PHE439-PHE439' clamp) using AutoDock Vina v1.2.7 + Meeko,
plus 3D docked-pose contact decomposition (Gln/Tyr H-bond cage, GLU875, PHE439 sandwich, ASN436).
"""
import math
import os
import re
import shutil
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
STRUCT = ROOT / "data" / "structures"
FEAT = ROOT / "data" / "features"
SCRATCH_DOCK = ROOT / "scratch" / "docking"
VINA_BIN = str(ROOT / "bin" / "vina")

AROM_RES_ATOMS = {
    "PHE": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TYR": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TRP": {"CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "HIS": {"CG", "ND1", "CD2", "CE1", "NE2"},
}


def get_center(pdb_path: Path, het_res=None, ca_res_list=None) -> np.ndarray:
    pts = []
    for ln in pdb_path.read_text().splitlines():
        if het_res and ln.startswith("HETATM") and ln[17:20].strip() == het_res:
            pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        if ca_res_list and ln.startswith("ATOM  ") and ln[12:16].strip() == "CA":
            try:
                resseq = int(ln[22:26])
            except ValueError:
                continue
            if resseq in ca_res_list:
                pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    return np.mean(pts, axis=0)


def pdb_to_receptor_pdbqt(pdb_path: Path, out_pdbqt: Path, box_center: np.ndarray, pad: float = 21.0) -> int:
    cx, cy, cz = box_center
    lines = []
    for ln in pdb_path.read_text().splitlines():
        if not ln.startswith("ATOM  "):
            continue
        if ln[16] not in (" ", "A"):
            continue
        try:
            x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
        except ValueError:
            continue
        if abs(x - cx) > pad or abs(y - cy) > pad or abs(z - cz) > pad:
            continue
        aname = ln[12:16].strip()
        resname = ln[17:20].strip()
        elem = (ln[76:78].strip() or aname[0]).upper()
        if elem == "H":
            continue
        if elem == "C":
            atype = "A" if (resname in AROM_RES_ATOMS and aname in AROM_RES_ATOMS[resname]) else "C"
        elif elem == "O":
            atype = "OA"
        elif elem == "N":
            atype = "NA" if (resname == "HIS" and aname in ("ND1", "NE2")) else "N"
        elif elem == "S":
            atype = "SA"
        else:
            atype = elem[:2]
        lines.append(f"{ln[:54]}  1.00  0.00    +0.000 {atype:<2s}")
    out_pdbqt.write_text("\n".join(lines) + "\n")
    return len(lines)


def extract_key_receptor_atoms(pdb_path: Path):
    """Extract coordinates of pharmacologically critical ABCB1 & ABCG2 pocket residues."""
    abcb1_hbd = []
    abcb1_arom = []
    abcb1_glu875 = []
    abcg2_phe439_a = []
    abcg2_phe439_b = []
    abcg2_asn436 = []

    hbd_resnums = {195, 307, 310, 347, 721, 725, 946, 953, 990}
    for ln in pdb_path.read_text().splitlines():
        if not ln.startswith("ATOM  ") or ln[16] not in (" ", "A"):
            continue
        aname = ln[12:16].strip()
        resname = ln[17:20].strip()
        chain = ln[21].strip()
        try:
            resseq = int(ln[22:26])
            xyz = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
        except ValueError:
            continue
        elem = (ln[76:78].strip() or aname[0]).upper()
        if elem == "H":
            continue
        if resseq in hbd_resnums and elem in ("N", "O") and aname not in ("N", "O", "C", "CA"):
            abcb1_hbd.append(xyz)
        if resname in ("PHE", "TYR", "TRP") and aname in AROM_RES_ATOMS.get(resname, set()):
            abcb1_arom.append(xyz)
        if resname == "GLU" and resseq == 875 and aname in ("OE1", "OE2", "CD"):
            abcb1_glu875.append(xyz)
        if resname == "PHE" and resseq == 439 and aname in AROM_RES_ATOMS["PHE"]:
            if chain == "A":
                abcg2_phe439_a.append(xyz)
            else:
                abcg2_phe439_b.append(xyz)
        if resname == "ASN" and resseq == 436 and elem in ("N", "O") and aname not in ("N", "O", "C", "CA"):
            abcg2_asn436.append(xyz)

    def to_arr(lst):
        return np.array(lst, dtype=np.float64) if lst else np.zeros((0, 3), dtype=np.float64)

    return {
        "abcb1_hbd": to_arr(abcb1_hbd),
        "abcb1_arom": to_arr(abcb1_arom),
        "abcb1_glu875": to_arr(abcb1_glu875),
        "abcg2_phe439_a": to_arr(abcg2_phe439_a),
        "abcg2_phe439_b": to_arr(abcg2_phe439_b),
        "abcg2_asn436": to_arr(abcg2_asn436),
    }


def prep_one_ligand(args):
    idx, ik14, smi, lig_dir_str = args
    out_p = Path(lig_dir_str) / f"{idx:04d}_{ik14}.pdbqt"
    if out_p.exists() and out_p.stat().st_size > 50:
        return idx, True
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return idx, False
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.numThreads = 1
    cid = AllChem.EmbedMolecule(mol, params)
    if cid < 0:
        params.useRandomCoords = True
        cid = AllChem.EmbedMolecule(mol, params)
    if cid < 0:
        return idx, False
    try:
        AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=200)
    except Exception:
        pass
    try:
        prep = MoleculePreparation()
        setups = prep.prepare(mol)
        pdbqt_str, is_ok, _ = PDBQTWriterLegacy.write_string(setups[0])
        if is_ok and pdbqt_str:
            out_p.write_text(pdbqt_str)
            return idx, True
    except Exception:
        pass
    return idx, False


def dock_shard(args):
    rec_pdbqt, center, box_sz, shard_files, out_dir, exhaustiveness = args
    out_p = Path(out_dir)
    out_p.mkdir(parents=True, exist_ok=True)
    cmd = [
        VINA_BIN,
        "--receptor", str(rec_pdbqt),
        "--center_x", f"{center[0]:.2f}",
        "--center_y", f"{center[1]:.2f}",
        "--center_z", f"{center[2]:.2f}",
        "--size_x", f"{box_sz}",
        "--size_y", f"{box_sz}",
        "--size_z", f"{box_sz}",
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", "3",
        "--spacing", "0.5",
        "--cpu", "1",
        "--seed", "42",
        "--verbosity", "0",
        "--dir", str(out_p),
        "--batch",
    ] + [str(p) for p in shard_files]
    r = subprocess.run(cmd, capture_output=True, text=True)
    return r.returncode, len(shard_files), r.stderr[:200]


def parse_docked_pdbqt(pdbqt_path: Path):
    """Parse AutoDock Vina energies (top 3 modes) and best-pose heavy & polar coordinates."""
    if not pdbqt_path.exists():
        return [], np.zeros((0, 3)), np.zeros((0, 3))
    energies = []
    heavy_xyz = []
    polar_xyz = []
    in_model1 = False
    seen_model1 = False
    for ln in pdbqt_path.read_text().splitlines():
        if ln.startswith("REMARK VINA RESULT:"):
            parts = ln.split()
            try:
                energies.append(float(parts[3]))
            except Exception:
                pass
        elif ln.startswith("MODEL 1"):
            in_model1 = True
            seen_model1 = True
        elif ln.startswith("ENDMDL"):
            if in_model1:
                in_model1 = False
        elif (in_model1 or not seen_model1) and ln.startswith(("ATOM  ", "HETATM")):
            atype = ln[77:79].strip().upper() if len(ln) >= 79 else ""
            if atype in ("H", "HD"):
                continue
            try:
                xyz = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
            except ValueError:
                continue
            heavy_xyz.append(xyz)
            if atype in ("OA", "NA", "N", "O", "SA", "F"):
                polar_xyz.append(xyz)
    return (
        energies,
        np.array(heavy_xyz, dtype=np.float64) if heavy_xyz else np.zeros((0, 3)),
        np.array(polar_xyz, dtype=np.float64) if polar_xyz else np.zeros((0, 3)),
    )


def count_contacts(pts_a: np.ndarray, pts_b: np.ndarray, cutoff: float) -> float:
    if len(pts_a) == 0 or len(pts_b) == 0:
        return 0.0
    d = np.linalg.norm(pts_a[:, None, :] - pts_b[None, :, :], axis=-1)
    return float(np.sum(d <= cutoff))


def min_dist(pts_a: np.ndarray, pts_b: np.ndarray, default: float = 15.0) -> float:
    if len(pts_a) == 0 or len(pts_b) == 0:
        return default
    d = np.linalg.norm(pts_a[:, None, :] - pts_b[None, :, :], axis=-1)
    return float(d.min())


def main():
    t0 = time.time()
    tiers = pd.read_csv(CUR / "kpuu_tiers.csv")
    n = len(tiers)

    lig_dir = SCRATCH_DOCK / "ligands"
    rec_dir = SCRATCH_DOCK / "receptors"
    lig_dir.mkdir(parents=True, exist_ok=True)
    rec_dir.mkdir(parents=True, exist_ok=True)

    # 1. Prepare 3 Cryo-EM Receptors (7A69 ABCB1 inward, 6C0V ABCB1 outward, 6ETI ABCG2 Phe439 slit)
    receptors = {
        "7a69": (STRUCT / "7A69.pdb", get_center(STRUCT / "7A69.pdb", het_res="R1Q"), 22),
        "6eti": (STRUCT / "6ETI.pdb", get_center(STRUCT / "6ETI.pdb", het_res="BWQ"), 22),
        "6c0v": (STRUCT / "6C0V.pdb", get_center(STRUCT / "6C0V.pdb", ca_res_list={303, 307, 725, 983, 986, 336, 340}), 22),
    }
    rec_pdbqts = {}
    rec_key_atoms = {}
    for tag, (pdb_p, ctr, bsz) in receptors.items():
        rp = rec_dir / f"{tag}.pdbqt"
        n_at = pdb_to_receptor_pdbqt(pdb_p, rp, ctr, pad=20.0)
        rec_pdbqts[tag] = rp
        rec_key_atoms[tag] = extract_key_receptor_atoms(pdb_p)
        print(f"Prepared receptor {tag}: {n_at} heavy atoms, center={np.round(ctr, 2)}", flush=True)

    # 2. Prepare all 932 Ligand PDBQTs in parallel (Meeko + ETKDGv3/MMFF94s)
    print(f"Preparing {n} ligand PDBQTs with Meeko (14 workers)...", flush=True)
    tasks_lig = [(i, tiers["ik14"].iloc[i], tiers["canonical_smiles"].iloc[i], str(lig_dir)) for i in range(n)]
    ok_lig = 0
    with ProcessPoolExecutor(max_workers=14) as ex:
        for _, ok in ex.map(prep_one_ligand, tasks_lig, chunksize=8):
            if ok:
                ok_lig += 1
    print(f"Prepared {ok_lig}/{n} ligands in {time.time()-t0:.1f}s", flush=True)

    lig_files = sorted(lig_dir.glob("*.pdbqt"))
    n_workers = 14

    # 3. Batch-dock across all 3 cryo-EM receptors using 14 parallel AutoDock Vina v1.2.7 processes
    # (Each worker computes the receptor affinity grid ONCE for its ~66 ligands -> blazing fast!)
    for tag in ("7a69", "6eti", "6c0v"):
        t_rec = time.time()
        _, ctr, bsz = receptors[tag]
        out_dir = SCRATCH_DOCK / f"out_{tag}"
        out_dir.mkdir(parents=True, exist_ok=True)
        # Skip already docked files
        todo = [p for p in lig_files if not (out_dir / f"{p.stem}_out.pdbqt").exists()]
        if todo:
            shards = [todo[k::n_workers] for k in range(n_workers)]
            shards = [s for s in shards if s]
            exhaust = 3 if tag in ("7a69", "6eti") else 2
            jobs = [(rec_pdbqts[tag], ctr, bsz, s, out_dir, exhaust) for s in shards]
            print(f"Docking {len(todo)} ligands into cryo-EM {tag.upper()} ({len(jobs)} parallel Vina workers, exh={exhaust})...", flush=True)
            with ProcessPoolExecutor(max_workers=len(jobs)) as ex:
                for rc, cnt, err in ex.map(dock_shard, jobs):
                    if rc != 0:
                        print(f"  WARN shard {tag} rc={rc}: {err}", flush=True)
        print(f"  Finished cryo-EM {tag.upper()} docking in {time.time()-t_rec:.1f}s", flush=True)

    # 4. Parse all docked poses & compute 3D energy + pocket-residue contact features!
    rows = []
    heavy_counts = [Chem.MolFromSmiles(s).GetNumHeavyAtoms() for s in tiers["canonical_smiles"]]
    ka7 = rec_key_atoms["7a69"]
    ka6e = rec_key_atoms["6eti"]

    for i in range(n):
        ik14 = tiers["ik14"].iloc[i]
        nh = max(1.0, float(heavy_counts[i]))
        stem = f"{i:04d}_{ik14}_out.pdbqt"

        e7, h7, p7 = parse_docked_pdbqt(SCRATCH_DOCK / "out_7a69" / stem)
        e6e, h6e, p6e = parse_docked_pdbqt(SCRATCH_DOCK / "out_6eti" / stem)
        e6c, h6c, p6c = parse_docked_pdbqt(SCRATCH_DOCK / "out_6c0v" / stem)

        ok_dock = float(bool(e7) and bool(e6e))
        dg_7a69 = float(e7[0]) if e7 else -6.0
        dg_7a69_m3 = float(np.mean(e7[:3])) if e7 else dg_7a69
        dg_6eti = float(e6e[0]) if e6e else -6.0
        dg_6eti_m3 = float(np.mean(e6e[:3])) if e6e else dg_6eti
        dg_6c0v = float(e6c[0]) if e6c else -5.0

        # 3D pocket contact counts
        hb_7a69 = count_contacts(p7, ka7["abcb1_hbd"], 3.8)
        arom_7a69 = count_contacts(h7, ka7["abcb1_arom"], 4.2)
        glu875_d = min_dist(h7, ka7["abcb1_glu875"], 15.0)

        phe439_a = count_contacts(h6e, ka6e["abcg2_phe439_a"], 4.2)
        phe439_b = count_contacts(h6e, ka6e["abcg2_phe439_b"], 4.2)
        asn436_c = count_contacts(p6e, ka6e["abcg2_asn436"], 3.8)

        # Dual-transporter thermodynamic efflux metrics
        kt = 0.616
        dg_min = min(dg_7a69, dg_6eti)
        # Boltzmann combined affinity (numerically stable log-sum-exp)
        dg_boltz = dg_min - kt * math.log(math.exp(-(dg_7a69 - dg_min) / kt) + math.exp(-(dg_6eti - dg_min) / kt))

        rows.append({
            "ik14": ik14,
            "vina_ok": ok_dock,
            "vina_7a69_best": dg_7a69,
            "vina_7a69_mean3": dg_7a69_m3,
            "vina_7a69_le": dg_7a69 / nh,
            "vina_7a69_hb_cage": hb_7a69,
            "vina_7a69_arom_cage": arom_7a69,
            "vina_7a69_glu875_dist": glu875_d,
            "vina_6eti_best": dg_6eti,
            "vina_6eti_mean3": dg_6eti_m3,
            "vina_6eti_le": dg_6eti / nh,
            "vina_6eti_phe439_tot": phe439_a + phe439_b,
            "vina_6eti_phe439_sandwich": float(phe439_a > 0 and phe439_b > 0),
            "vina_6eti_asn436_hb": asn436_c,
            "vina_6c0v_best": dg_6c0v,
            "vina_6c0v_le": dg_6c0v / nh,
            "vina_abcb1_peristaltic_ddg": dg_6c0v - dg_7a69,
            "vina_dual_min_dg": dg_min,
            "vina_dual_boltz_dg": dg_boltz,
            "vina_dual_le_min": dg_min / nh,
            "vina_pgp_minus_bcrp_dg": dg_7a69 - dg_6eti,
        })

    df_dock = pd.DataFrame(rows)
    out_csv = FEAT / "kpuu_cryoem_vina_docking_v2.csv"
    df_dock.to_csv(out_csv, index=False)
    print(f"\nDONE Cryo-EM AutoDock Vina v1.2.7 Docking: shape={df_dock.shape}, ok={100*df_dock['vina_ok'].mean():.2f}% in {time.time()-t0:.1f}s -> {out_csv.name}", flush=True)

    # Diagnostic correlations on WT Rat (N=663)
    m = tiers["y_wt_rat"].notna().values
    y = tiers["y_wt_rat"].values[m]
    print("Cryo-EM Docking Correlations with WT Rat log10(Kp,uu) (N=663):")
    for c in df_dock.columns[2:]:
        v = df_dock[c].values[m]
        if np.std(v) > 1e-9:
            print(f"  {c:30s}: r={np.corrcoef(v, y)[0,1]:+.4f}")

    # Clean up large temporary docked PDBQT folders to keep disk lean!
    shutil.rmtree(SCRATCH_DOCK, ignore_errors=True)


if __name__ == "__main__":
    main()
