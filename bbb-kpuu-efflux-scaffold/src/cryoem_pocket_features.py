#!/usr/bin/env python3
"""Extract quantitative binding-cavity geometry from human cryo-EM ABCB1 (6C0V/7A69) & ABCG2 (6ETI) PDBs."""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
STRUCT_DIR = ROOT / "data" / "structures"
CUR_DIR = ROOT / "data" / "curated"

AROMATIC_RES = {"PHE", "TYR", "TRP"}
HBD_RES = {"TYR", "GLN", "ASN", "SER", "THR", "TRP", "HIS", "ARG", "LYS"}
ANIONIC_RES = {"GLU", "ASP"}
HYDROPHOBIC_RES = {"PHE", "LEU", "ILE", "VAL", "MET", "ALA", "TRP", "PRO"}


def parse_pdb_atoms(pdb_path: Path):
    protein = []
    hetatms = []
    with open(pdb_path) as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            atom_name = line[12:16].strip()
            resname = line[17:20].strip()
            chain = line[21].strip()
            try:
                resseq = int(line[22:26])
                xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
            except ValueError:
                continue
            elem = (line[76:78].strip() or atom_name[0]).upper()
            row = (chain, resseq, resname, atom_name, elem, xyz)
            if rec == "ATOM":
                protein.append(row)
            else:
                hetatms.append(row)
    return protein, hetatms


def analyze_ligand_cavity(pdb_name: str, target_resname: str, radius_cutoff: float = 5.5):
    protein, hetatms = parse_pdb_atoms(STRUCT_DIR / f"{pdb_name}.pdb")
    lig_atoms = [h for h in hetatms if h[2] == target_resname]
    if not lig_atoms:
        raise RuntimeError(f"Ligand {target_resname} not found in {pdb_name}")
    lig_xyz = np.array([a[5] for a in lig_atoms])
    lig_center = lig_xyz.mean(axis=0)
    # PCA extents of co-crystallized ligand / binding pocket
    centered = lig_xyz - lig_center
    _, svals, vh = np.linalg.svd(centered, full_matrices=False)
    proj = centered @ vh.T
    lig_extents = (proj.max(axis=0) - proj.min(axis=0)) + 3.4  # +2*vdW carbon radius

    # Protein atoms within radius_cutoff of any ligand atom
    near_atoms = []
    near_res = {}
    hbd_heavy_xyz = []
    arom_ring_centers = {}
    for a in protein:
        if np.linalg.norm(a[5] - lig_center) < 16.0:
            dmin = float(np.min(np.linalg.norm(lig_xyz - a[5], axis=1)))
            if dmin <= radius_cutoff:
                near_atoms.append(a)
                key = (a[0], a[1], a[2])
                near_res[key] = a[2]
                if a[2] in HBD_RES and a[4] in ("N", "O") and a[3] not in ("N", "O", "C", "CA"):
                    hbd_heavy_xyz.append(a[5])
                if a[2] in AROMATIC_RES and a[3] in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ"):
                    arom_ring_centers.setdefault(key, []).append(a[5])

    # Pairwise distances between cavity H-bond donor sidechain heavy atoms (for Seelig Type I/II calibration!)
    hbd_xyz = np.array(hbd_heavy_xyz) if hbd_heavy_xyz else np.zeros((0, 3))
    hbd_pair_dists = []
    for i in range(len(hbd_xyz)):
        for j in range(i + 1, len(hbd_xyz)):
            d = float(np.linalg.norm(hbd_xyz[i] - hbd_xyz[j]))
            if 2.5 <= d <= 10.0:
                hbd_pair_dists.append(d)

    # Aromatic wall geometry (e.g. PHE439-PHE439' clamp in ABCG2 6ETI!)
    arom_centers = {k: np.mean(v, axis=0) for k, v in arom_ring_centers.items()}
    phe439_gap = None
    if pdb_name == "6ETI":
        p439 = [c for k, c in arom_centers.items() if k[1] == 439 and k[2] == "PHE"]
        if len(p439) == 2:
            phe439_gap = float(np.linalg.norm(p439[0] - p439[1]))

    # Cavity principal axes from pocket lining atoms
    pocket_xyz = np.array([a[5] for a in near_atoms])
    p_centered = pocket_xyz - pocket_xyz.mean(axis=0)
    _, _, p_vh = np.linalg.svd(p_centered, full_matrices=False)
    p_proj = p_centered @ p_vh.T
    pocket_extents = p_proj.max(axis=0) - p_proj.min(axis=0)
    # Effective inner cavity volume (ellipsoid inscribed inside lining atoms minus ~2.8 A van der Waals shell)
    inner_axes = np.maximum(pocket_extents - 3.4, 3.0)
    cavity_volume_a3 = float((np.pi / 6.0) * np.prod(inner_axes))

    res_names = list(near_res.values())
    n_res = len(res_names)
    return {
        "pdb_id": pdb_name,
        "co_ligand": target_resname,
        "n_ligand_heavy_atoms": len(lig_atoms),
        "n_pocket_residues_5p5A": n_res,
        "aromatic_residue_count": sum(r in AROMATIC_RES for r in res_names),
        "aromatic_residue_fraction": round(sum(r in AROMATIC_RES for r in res_names) / max(1, n_res), 4),
        "hbd_sidechain_residue_count": sum(r in HBD_RES for r in res_names),
        "anionic_residue_count": sum(r in ANIONIC_RES for r in res_names),
        "hydrophobic_residue_count": sum(r in HYDROPHOBIC_RES for r in res_names),
        "ligand_pca_extents_A": [round(float(x), 2) for x in sorted(lig_extents, reverse=True)],
        "cavity_inner_axes_A": [round(float(x), 2) for x in sorted(inner_axes, reverse=True)],
        "cavity_volume_est_A3": round(cavity_volume_a3, 1),
        "n_hbd_sidechain_atoms": len(hbd_xyz),
        "hbd_donor_pair_median_dist_A": round(float(np.median(hbd_pair_dists)), 2) if hbd_pair_dists else None,
        "hbd_donor_pairs_3p5_to_6p5A": sum(3.5 <= d <= 6.5 for d in hbd_pair_dists),
        "phe439_clamp_distance_A": round(phe439_gap, 2) if phe439_gap is not None else None,
        "pocket_residues": sorted(f"{k[0]}:{k[2]}{k[1]}" for k in near_res),
    }


def main():
    abcb1_7a69 = analyze_ligand_cavity("7A69", "R1Q", radius_cutoff=5.5)
    abcg2_6eti = analyze_ligand_cavity("6ETI", "BWQ", radius_cutoff=5.5)

    # Also inspect 6C0V outward-facing ATP-bound ABCB1 (collapses inner cavity!)
    prot_6c0v, _ = parse_pdb_atoms(STRUCT_DIR / "6C0V.pdb")
    # Measure TM4/TM6/TM10/TM12 Phe303-Phe983 closing distance between 7A69 (inward/occluded) vs 6C0V (outward-facing)
    def ca_dist(atoms, r1, r2):
        c1 = [a[5] for a in atoms if a[1] == r1 and a[3] == "CA"]
        c2 = [a[5] for a in atoms if a[1] == r2 and a[3] == "CA"]
        if c1 and c2:
            return round(float(np.linalg.norm(c1[0] - c2[0])), 2)
        return None

    prot_7a69, _ = parse_pdb_atoms(STRUCT_DIR / "7A69.pdb")
    peristaltic_shift = {
        "inward_occluded_7A69_PHE303_PHE983_CA_A": ca_dist(prot_7a69, 303, 983),
        "outward_ATP_6C0V_PHE303_PHE983_CA_A": ca_dist(prot_6c0v, 303, 983),
        "inward_occluded_7A69_TYR307_GLN725_CA_A": ca_dist(prot_7a69, 307, 725),
        "outward_ATP_6C0V_TYR307_GLN725_CA_A": ca_dist(prot_6c0v, 307, 725),
    }

    out = {
        "ABCB1_7A69_vincristine_cavity": abcb1_7a69,
        "ABCB1_peristaltic_conformational_shift_7A69_vs_6C0V": peristaltic_shift,
        "ABCG2_6ETI_MZ29_slit_cavity": abcg2_6eti,
    }
    (CUR_DIR / "cryoem_pocket_metrics.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
