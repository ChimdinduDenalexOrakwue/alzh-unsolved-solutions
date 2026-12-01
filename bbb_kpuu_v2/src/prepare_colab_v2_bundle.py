#!/usr/bin/env python3
"""Pack a clean, zero-PII, zero-leakage bundle for Colab T4 GPU v2 execution."""
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"
OUT_TAR = ROOT / "scratch" / "colab_v2_bundle.tar.gz"
OUT_TAR.parent.mkdir(parents=True, exist_ok=True)

FILES = [
    (CUR / "kpuu_tiers.csv", "kpuu_tiers.csv"),
    (CUR / "kpuu_multispecies_aligned.csv", "kpuu_multispecies_aligned.csv"),
    (CUR / "sato2021_multispecies.csv", "sato2021_multispecies.csv"),
    (CUR / "alzh_map_small_molecules.csv", "alzh_map_small_molecules.csv"),
    (CUR / "aux_multitask_v2.csv", "aux_multitask_v2.csv"),
    (FEAT / "kpuu_mechanistic_features.csv", "kpuu_3d.csv"),
    (FEAT / "kpuu_xtb_quantum_features.csv", "kpuu_xtb.csv"),
    (FEAT / "kpuu_xtb_ph74_features.csv", "kpuu_xtb74.csv"),
    (FEAT / "kpuu_xtb_octanol_esp_v2.csv", "kpuu_xtb_oct_esp.csv"),
    (FEAT / "kpuu_xtb_dmso_ph74oct_v2.csv", "kpuu_xtb_solvato.csv"),
    (FEAT / "kpuu_cryoem_vina_docking_v2.csv", "kpuu_docking.csv"),
]

with tarfile.open(OUT_TAR, "w:gz") as tar:
    for src, arc in FILES:
        assert src.exists(), f"Missing bundle file: {src}"
        tar.add(src, arcname=arc)

print(f"Packed {OUT_TAR.name}: {OUT_TAR.stat().st_size / 1e6:.2f} MB ({len(FILES)} files)")
