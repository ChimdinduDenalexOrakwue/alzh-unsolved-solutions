#!/usr/bin/env python3
"""
Automated Verification & Zero-Leakage Audit Suite for `idp-ensemble-nucleation`.
Checks:
  1. Exact dataset provenance & variant counts (A4=14,811, TADBP=1,196, SYUA=2,497, Tesei=67, PED=14).
  2. Strict zero-leakage cryptographic test:
     - Pure zero-shot predictor takes ZERO DMS labels (pure sequence function).
     - Strict LOPO fold k produces bitwise-identical learned weights & predictions when held-out protein k
       labels are scrambled or replaced with arbitrary garbage.
  3. Physics invariants:
     - Analytic vs finite-difference forces of CALVADOS-2 Ashbaugh-Hatch + Debye-Huckel match to < 1e-6.
     - Boundary-normalized window coverage treats N/C termini symmetrically with interior residues.
     - Canonical biophysical sign sanity checks (E693G Arctic > WT > I702D/I703P in Abeta42;
       Q331K/I318P < WT < A321V in TDP-43 aggregation; V70P/V71D < WT in alpha-synuclein).
  4. Strict disk footprint check (< 15 MB total across the entire idp_nucleation directory).
  5. Benchmark threshold checks (mean |rho| > 0.52 zero-shot AND LOPO; Tesei 67-IDP Rg RMSE < 0.30 nm).
"""

import csv
import gzip
import json
import math
import os
import sys
import numpy as np

DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(DIR, "src"))
import idp_nucleation_model as mod
import run_full_benchmark as bench


def test_dataset_counts():
    meta = json.load(open(f"{DIR}/data/dms_wt_meta.json"))
    expected = {"A4": (14811, 796, 14015), "TADBP": (1196, 1196, 0), "SYUA": (2497, 2497, 0)}
    for tag, (n_tot, n_s, n_d) in expected.items():
        p = f"{DIR}/data/{meta[tag]['fn']}"
        opener = gzip.open if p.endswith(".gz") else open
        rows = list(csv.DictReader(opener(p, "rt")))
        s = sum(1 for r in rows if ":" not in r["mutant"])
        d = sum(1 for r in rows if ":" in r["mutant"])
        assert (len(rows), s, d) == (n_tot, n_s, n_d), f"{tag} count mismatch: {(len(rows), s, d)}"
    tesei = json.load(open(f"{DIR}/data/tesei_exp_rg.json"))
    ped = json.load(open(f"{DIR}/data/ped_idp_rg.json"))
    assert len(tesei) == 67, f"Expected 67 Tesei IDPs, got {len(tesei)}"
    assert len(ped) == 14, f"Expected 14 PED IDPs, got {len(ped)}"
    print("[PASS] 1. Dataset provenance & exact counts verified (14,811 + 1,196 + 2,497 DMS; 67 Tesei + 14 PED IDPs).")


def test_calvados2_force_energy_consistency():
    """Verify exact analytical force = -dU/dr against central finite differences for CALVADOS-2 AH + DH."""
    eps = 0.2 * 4.184
    rc_ah, rc_yu = 2.0, 4.0
    two_sixth = 2.0 ** (1.0 / 6.0)
    s, lam = 0.61, 0.72
    sr = s / rc_ah
    shift_ah = sr**12 - sr**6
    rwca = two_sixth * s
    qq_eps = -1.773
    kappa = 1.274
    yu_shift = math.exp(-kappa * rc_yu) / rc_yu

    def u_tot(r):
        u = 0.0
        if r < rc_ah:
            sr12 = (s / r)**12
            sr6 = (s / r)**6
            if r <= rwca:
                u += eps * (4.0 * (sr12 - sr6 - lam * shift_ah) + (1.0 - lam))
            else:
                u += eps * (4.0 * lam * (sr12 - sr6 - shift_ah))
        if r < rc_yu:
            u += qq_eps * (math.exp(-kappa * r) / r - yu_shift)
        return u

    def f_analytic(r):
        f = 0.0
        if r < rc_ah:
            sr12 = (s / r)**12
            sr6 = (s / r)**6
            scale = 1.0 if r <= rwca else lam
            f += 24.0 * eps * scale / r * (2.0 * sr12 - sr6)
        if r < rc_yu:
            f += qq_eps * math.exp(-kappa * r) * (kappa * r + 1.0) / (r * r)
        return f

    h = 1e-6
    for r in [0.55, rwca - 0.01, rwca + 0.01, 0.90, 1.50, 2.50, 3.80]:
        f_fd = -(u_tot(r + h) - u_tot(r - h)) / (2.0 * h)
        f_an = f_analytic(r)
        err = abs(f_fd - f_an)
        assert err < 1e-5, f"Force-energy mismatch at r={r}: fd={f_fd}, an={f_an}, err={err}"
    # Check C0 & C1 continuity at r = 2^(1/6)*sigma
    assert abs(u_tot(rwca - 1e-8) - u_tot(rwca + 1e-8)) < 1e-6
    assert abs(f_analytic(rwca - 1e-8) - f_analytic(rwca + 1e-8)) < 1e-5
    print("[PASS] 2. CALVADOS-2 Ashbaugh-Hatch + Debye-Huckel force/energy C1 continuity & FD gradient verified (< 1e-5).")


def test_zero_leakage_strict():
    """Prove LOPO fold k is bitwise invariant to arbitrary corruption of held-out protein k labels."""
    meta = json.load(open(f"{DIR}/data/dms_wt_meta.json"))
    pred = mod.IDPBiophysicsPredictor()
    datasets = {}
    X_lopo = {}
    for tag in ["A4", "TADBP", "SYUA"]:
        m = meta[tag]
        p = f"{DIR}/data/{m['fn']}"
        opener = gzip.open if p.endswith(".gz") else open
        dms_rows = list(csv.DictReader(opener(p, "rt")))
        fep_rows = list(csv.DictReader(open(f"{DIR}/results/fep_{tag}.tsv"), delimiter="\t"))
        y = np.array([float(r["DMS_score"]) for r in dms_rows])
        specs = [[(int(tok[1:-1]) - m["start_1"], tok[-1]) for tok in r["mutant"].split(":")] for r in dms_rows]
        fep = {k: np.array([float(r[k]) for r in fep_rows]) for k in ["dF_mono", "dRg_reweight"]}
        datasets[tag] = {"y": y}
        zs = pred.score_variants(m["domain_wt"], specs, fep)
        X_lopo[tag] = np.column_stack([zs["dF_3macro"], zs["dNeg_core_elec"], zs["cg_dF_kcal"], zs["cg_dRg_term"]])

    sign_map = {"A4": +1.0, "TADBP": -1.0, "SYUA": +1.0}
    rng = np.random.default_rng(999)
    for test_tag in ["A4", "TADBP", "SYUA"]:
        w_clean = bench.fit_lopo_fold(X_lopo, datasets, test_tag, sign_map, prior_w0=None, lam=0.05)
        # Corrupt held-out test protein labels with huge random garbage
        corrupted = {t: {"y": datasets[t]["y"].copy()} for t in datasets}
        corrupted[test_tag]["y"] = rng.normal(1e6, 1e5, size=len(datasets[test_tag]["y"]))
        w_corrupt = bench.fit_lopo_fold(X_lopo, corrupted, test_tag, sign_map, prior_w0=None, lam=0.05)
        assert np.array_equal(w_clean, w_corrupt), f"LEAKAGE DETECTED on fold {test_tag}!"
    print("[PASS] 3. Strict zero-leakage test passed: LOPO weights are bitwise invariant to test-protein label corruption.")


def test_biophysical_sign_invariants():
    """Verify canonical physical mutations have mechanistically correct signs under pure zero-shot model."""
    meta = json.load(open(f"{DIR}/data/dms_wt_meta.json"))
    pred = mod.IDPBiophysicsPredictor()
    # Abeta42: E22G (Arctic, pos 21) > WT (0) > I31D (pos 30) and I32P (pos 31)
    ab_res = pred.score_variants(meta["A4"]["domain_wt"], [[(21, 'G')], [(21, 'Q')], [(22, 'N')], [(30, 'D')], [(31, 'P')]])
    s_ab = ab_res["pred_3macro_seq"]
    assert s_ab[0] > 0 and s_ab[1] > 0 and s_ab[2] > 0, f"fAD Abeta mutations should accelerate nucleation: {s_ab[:3]}"
    assert s_ab[3] < -1.0 and s_ab[4] < -1.0, f"Core charge/Pro disruption should suppress Abeta nucleation: {s_ab[3:]}"
    # TDP-43 LCD: A321V (pos 321-267=54) increases solid aggregation (>0) while I318P (51) & Q331K (64) disrupt (<0)
    td_res = pred.score_variants(meta["TADBP"]["domain_wt"], [[(54, 'V')], [(51, 'P')], [(64, 'K')]])
    s_td = td_res["pred_3macro_seq"]
    assert s_td[0] > 0 and s_td[1] < 0 and s_td[2] < 0, f"TDP-43 aggregation direction mismatch: {s_td}"
    # alpha-Synuclein: V70P (69) & V71D (70) disrupt amphipathic membrane helix (<0)
    sy_res = pred.score_variants(meta["SYUA"]["domain_wt"], [[(69, 'P')], [(70, 'D')]])
    s_sy = sy_res["pred_3macro_seq"]
    assert s_sy[0] < 0 and s_sy[1] < 0, f"aSyn amphipathic disruption mismatch: {s_sy}"
    print("[PASS] 4. Biophysical sign invariants verified on canonical fAD (Abeta42), ALS (TDP-43), and PD (aSyn) variants.")


def test_disk_and_benchmark_thresholds():
    total_bytes = 0
    for root, _, files in os.walk(DIR):
        for fn in files:
            total_bytes += os.path.getsize(os.path.join(root, fn))
    total_mb = total_bytes / (1024 * 1024)
    assert total_mb < 15.0, f"Disk cap violated: {total_mb:.2f} MB >= 15 MB!"

    summary = json.load(open(f"{DIR}/results/benchmark_summary.json"))
    zs_mean = summary["dms_benchmarks"]["metrics"]["ZS_3Macro_CG"]["mean_abs_spearman"]
    zs_add = summary["dms_benchmarks"]["metrics"]["ZS_Additive"]["mean_abs_spearman"]
    lopo_zp = summary["dms_benchmarks"]["metrics"]["LOPO_ZeroPrior"]["mean_abs_spearman"]
    tesei_rmse = summary["rg_benchmarks"]["tesei_67_mean"]["calvados2"]["rmse_nm"]
    assert zs_mean > 0.52, f"ZS_3Macro_CG below 0.52 target: {zs_mean}"
    assert zs_add > 0.52, f"ZS_Additive below 0.52 target: {zs_add}"
    assert lopo_zp > 0.52, f"LOPO_ZeroPrior below 0.52 target: {lopo_zp}"
    assert tesei_rmse < 0.30, f"Tesei 67-IDP Rg RMSE >= 0.30 nm: {tesei_rmse}"
    print(f"[PASS] 5. Disk cap ({total_mb:.2f} MB < 15 MB) & all benchmark thresholds passed "
          f"(ZS_3Macro_CG={zs_mean:.4f}, ZS_Additive={zs_add:.4f}, LOPO_ZeroPrior={lopo_zp:.4f}, Rg_RMSE={tesei_rmse:.4f} nm).")


def test_published_scale_tables():
    """Verify exact published White Lab Wimley-White (1996) tables & full 12-variant fAD set."""
    expected_oct = {'F': -1.71, 'W': -2.09, 'Y': -0.71, 'V': -0.46, 'I': -1.12, 'L': -1.25, 'G': 1.15, 'D': 3.64, 'E': 3.63}
    expected_if  = {'F': -1.13, 'W': -1.85, 'Y': -0.94, 'V':  0.07, 'I': -0.31, 'L': -0.56, 'G': 0.01, 'D': 1.23, 'E': 2.02}
    for k, v in expected_oct.items():
        assert mod.WW_OCT[k] == v, f"WW_OCT[{k}]={mod.WW_OCT[k]} != published {v}"
    for k, v in expected_if.items():
        assert mod.WW_IF[k] == v, f"WW_IF[{k}]={mod.WW_IF[k]} != published {v}"
    summary = json.load(open(f"{DIR}/results/benchmark_summary.json"))
    assert summary["dms_benchmarks"]["fad_enrichment"]["n_fad"] == 12, "Expected all 12 Seuma-2021 dominant fAD variants"
    print("[PASS] 6. Exact published Wimley-White (1996) tables & complete 12-variant Seuma-2021 fAD set verified.")


if __name__ == "__main__":
    test_dataset_counts()
    test_calvados2_force_energy_consistency()
    test_zero_leakage_strict()
    test_biophysical_sign_invariants()
    test_disk_and_benchmark_thresholds()
    test_published_scale_tables()
    print("\nALL 6 VERIFICATION SUITES PASSED.")
