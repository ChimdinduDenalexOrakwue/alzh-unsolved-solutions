#!/usr/bin/env python3
"""Fetch verified ChEMBL Kp,uu,brain, Efflux Ratio (MDR1/BCRP), and ABCB1/ABCG2 data via chembl_api.py."""
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CHEMBL_SCRIPT = os.environ.get(
    "CHEMBL_API_SCRIPT",
    str(Path.home() / ".gemini" / "config" / "plugins" / "chemistry" / "skills" / "chembl_database" / "scripts" / "chembl_api.py"),
)
OUT_DIR = ROOT / "data" / "raw" / "chembl"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_chembl(args, out_file: Path):
    if out_file.exists() and out_file.stat().st_size > 100:
        return json.loads(out_file.read_text())
    cmd = ["uv", "run", CHEMBL_SCRIPT] + args + ["--output", str(out_file)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return json.loads(out_file.read_text())


def fetch_kpuu_activities():
    assay_ids = json.loads((OUT_DIR / "kpuu_assay_ids.json").read_text())
    print(f"Fetching activities for {len(assay_ids)} ChEMBL Kp,uu assays...", flush=True)
    all_acts = []
    chunk_size = 45
    for i in range(0, len(assay_ids), chunk_size):
        chunk = assay_ids[i : i + chunk_size]
        offset = 0
        page = 0
        while True:
            out_f = OUT_DIR / f"kpuu_acts_c{i//chunk_size}_p{page}.json"
            data = run_chembl(
                [
                    "activity",
                    "--filter",
                    f"assay_chembl_id__in={','.join(chunk)}",
                    "--limit",
                    "1000",
                    "--offset",
                    str(offset),
                ],
                out_f,
            )
            acts = data.get("activities", [])
            all_acts.extend(acts)
            if not data.get("page_meta", {}).get("next"):
                break
            offset += 1000
            page += 1
    print(f"Total raw ChEMBL Kp,uu activities fetched: {len(all_acts)}", flush=True)
    (OUT_DIR / "kpuu_activities_all.json").write_text(json.dumps(all_acts))
    return all_acts


def fetch_efflux_ratio_activities():
    # Fetch MDR1 and BCRP efflux ratio assays
    print("Fetching ChEMBL MDR1 & BCRP efflux ratio assays...", flush=True)
    er_assays = {}
    for kw, tag in [
        ("MDR1", "mdr1_er"),
        ("P-gp", "pgp_er"),
        ("BCRP", "bcrp_er"),
        ("ABCG2", "abcg2_er"),
    ]:
        offset = 0
        for page in range(3):  # up to 1500 assays per keyword
            out_f = OUT_DIR / f"assays_{tag}_p{page}.json"
            data = run_chembl(
                [
                    "assay",
                    "--filter",
                    f"description__icontains={kw}",
                    "--filter",
                    "description__icontains=efflux ratio",
                    "--limit",
                    "500",
                    "--offset",
                    str(offset),
                ],
                out_f,
            )
            for a in data.get("assays", []):
                er_assays[a["assay_chembl_id"]] = {
                    "id": a["assay_chembl_id"],
                    "tag": tag,
                    "description": a.get("description", ""),
                }
            if not data.get("page_meta", {}).get("next"):
                break
            offset += 500

    print(f"Found {len(er_assays)} MDR1/P-gp/BCRP efflux ratio assays.", flush=True)
    (OUT_DIR / "efflux_ratio_assays.json").write_text(json.dumps(er_assays, indent=2))

    # Fetch activities for these assays in chunks (cap at ~800 assays -> rich ER dataset!)
    aids = sorted(er_assays.keys())
    all_er = []
    chunk_size = 50
    for i in range(0, len(aids), chunk_size):
        chunk = aids[i : i + chunk_size]
        out_f = OUT_DIR / f"er_acts_c{i//chunk_size}.json"
        data = run_chembl(
            [
                "activity",
                "--filter",
                f"assay_chembl_id__in={','.join(chunk)}",
                "--limit",
                "1000",
            ],
            out_f,
        )
        all_er.extend(data.get("activities", []))
    print(f"Total raw ChEMBL Efflux Ratio activities fetched: {len(all_er)}", flush=True)
    (OUT_DIR / "er_activities_all.json").write_text(json.dumps(all_er))


def fetch_target_activities(target_id: str, tag: str, max_pages: int = 5):
    print(f"Fetching ChEMBL {tag} ({target_id}) IC50/Ki/EC50/Ratio activities...", flush=True)
    all_acts = []
    offset = 0
    for page in range(max_pages):
        out_f = OUT_DIR / f"{tag}_acts_p{page}.json"
        data = run_chembl(
            [
                "activity",
                "--filter",
                f"target_chembl_id={target_id}",
                "--filter",
                "pchembl_value__isnull=false",
                "--limit",
                "1000",
                "--offset",
                str(offset),
            ],
            out_f,
        )
        acts = data.get("activities", [])
        all_acts.extend(acts)
        if not data.get("page_meta", {}).get("next"):
            break
        offset += 1000
    print(f"Total {tag} ({target_id}) pChEMBL activities fetched: {len(all_acts)}", flush=True)
    (OUT_DIR / f"{tag}_pchembl_all.json").write_text(json.dumps(all_acts))


if __name__ == "__main__":
    fetch_kpuu_activities()
    fetch_efflux_ratio_activities()
    fetch_target_activities("CHEMBL4302", "abcb1", max_pages=5)
    fetch_target_activities("CHEMBL5393", "abcg2", max_pages=4)
    print("DONE_CHEMBL_FETCH")
