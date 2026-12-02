#!/usr/bin/env python3
"""
INDEPENDENT, RIGOROUS A POSTERIORI FORWARD-ERROR VERIFIER FOR THEOREM 2:
    D_4(7, 2) <= 86.601766...  =>  D_4(7, 2) <= 86
    (strictly improving the unrestricted hypergraph LP bound D_4(7, 2) <= 87.6478 => <= 87)

Rebuilds G_7^core (V = 15,084 after exact monochromatic + strict 2-deletion-ball
subset dominance) and the 10 real orthogonal irreps of S_4 x C_2 from scratch, loads
the compact upper-triangular dual certificate sdp_cert_n7_theta.npz, and verifies
strictly in exact real arithmetic using conservative IEEE-754 float64 forward-error
roundoff envelopes (Higham 2002; Rump 2006):
  1. Matrix-multiplication + diagonal-shift forward-error Cholesky PD check on ALL 10
     blocks B_k - delta*I = L_k L_k^T + E_k (bounding ||E_k||_2 via BOTH conservative
     row-sum Gershgorin eps_inf and Frobenius eps_fro, accounting for |L_k||L_k|^T
     matmul roundoff, subtraction roundoff, and shift roundoff).
  2. Exact all-entry S_4 x C_2 basis equivariance bound across ALL 48 group elements
     and ALL 15,085 x 15,085 entries, plus Higham matrix-multiplication reconstruction
     error for S_rep = sum_{k,a} (U_{k,rep}^{(a)} B_k) (U_k^{(a)})^T.
  3. Conservative scalar summation/arithmetic roundoff on non-edge positive leakage,
     c_min_lo > 0, and final bound 4 + S_00_hi / c_min_lo < 87.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import warnings
import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)
DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)
from sdp_n7_theta import SymSDP7

U_MACH = 2.0 ** -53  # IEEE-754 float64 unit roundoff (~1.110223e-16)


def gamma_n(n: int) -> float:
    nu = float(n) * U_MACH
    assert nu < 0.01, f"n={n} too large for gamma_n bound"
    return nu / (1.0 - nu)


def verify_block_pd_forward_error(B: np.ndarray, delta: float = 1e-8) -> dict:
    """
    Rigorous IEEE-754 float64 forward-error Cholesky positive-definiteness check.
    Proves B > 0 in exact real arithmetic by bounding E = L L^T - (B - delta*I)
    via Higham's forward-error matrix-multiplication bound (|L||L|^T) plus
    subtraction and diagonal-shift roundoff.
    """
    m = B.shape[0]
    assert B.shape == (m, m) and np.all(np.isfinite(B)), "Invalid/non-finite matrix"
    assert float(np.max(np.abs(B - B.T))) == 0.0, "Block matrix must be exact symmetric"

    B_chk = B - delta * np.eye(m, dtype=np.float64)
    L = np.linalg.cholesky(B_chk)  # lower triangular, strict upper triangle is exact 0
    assert np.all(np.isfinite(L)), "Non-finite Cholesky factor"

    P_hat = L @ L.T
    absL = np.abs(L)
    A_hat = absL @ absL.T
    R_hat = np.abs(P_hat - B_chk)

    gm = gamma_n(m)
    c_res = (1.0 + 4.0 * U_MACH) / (1.0 - U_MACH)
    c_mm = (1.0 + 4.0 * U_MACH) * (gm / (1.0 - gm))
    c_sub = (1.0 + 4.0 * U_MACH) * (U_MACH / (1.0 - U_MACH))

    E_bar = c_res * R_hat + c_mm * A_hat
    diag_idx = np.diag_indices(m)
    E_bar[diag_idx] += c_sub * np.abs(B_chk[diag_idx])

    raw_max_res = float(np.max(R_hat))
    raw_dim_err = float(m) * raw_max_res
    eps_inf = float(np.max(np.sum(E_bar, axis=1))) / (1.0 - gm)
    row_sq = np.sum(E_bar * E_bar, axis=1)
    eps_fro = float(np.sqrt(np.sum(row_sq))) / ((1.0 - gm) ** 2)
    eps_pd = min(eps_inf, eps_fro)

    assert raw_dim_err < delta, f"Raw Gershgorin check failed: m*res={raw_dim_err:.3e} >= delta={delta:.3e}"
    assert eps_inf < delta, f"Forward-error Gershgorin check failed: eps_inf={eps_inf:.3e} >= delta={delta:.3e}"
    assert eps_fro < delta, f"Forward-error Frobenius check failed: eps_fro={eps_fro:.3e} >= delta={delta:.3e}"

    return {
        "m": m,
        "delta": delta,
        "raw_max_res": raw_max_res,
        "raw_dim_err": raw_dim_err,
        "raw_dim_margin": delta - raw_dim_err,
        "raw_dim_ratio": delta / raw_dim_err if raw_dim_err > 0 else float("inf"),
        "eps_inf": eps_inf,
        "eps_fro": eps_fro,
        "eps_pd": eps_pd,
        "fwd_margin_inf": delta - eps_inf,
        "fwd_margin_fro": delta - eps_fro,
        "fwd_margin": delta - eps_pd,
        "fwd_ratio_inf": delta / eps_inf,
        "fwd_ratio_fro": delta / eps_fro,
        "fwd_ratio": delta / eps_pd,
    }


def compute_basis_equivariance_bound(sdp: SymSDP7, S_blocks: list[np.ndarray]) -> dict:
    """
    Rigorous all-entry S_4 x C_2 equivariance bound across ALL 48 group elements
    and ALL N x N entries of S_exact = sum_{k,a} U_k^{(a)} B_k (U_k^{(a)})^T.
    """
    g3 = gamma_n(3)
    eta_R = 0.0
    max_norm_R = 0.0
    for _name, d, mats in sdp.irreps:
        gd = gamma_n(d)
        for M in mats:
            diff = M.T @ M - np.eye(d, dtype=np.float64)
            # Conservative bound on ||M^T M - I||_2 <= ||M^T M - I||_F + matmul roundoff
            err_mm = (gd / (1.0 - gd)) * (np.abs(M).T @ np.abs(M))
            e_R = float(np.linalg.norm(np.abs(diff) / (1.0 - U_MACH) + err_mm, "fro")) / ((1.0 - gd) ** 2)
            eta_R = max(eta_R, e_R)
            # ||M||_2 <= ||M||_1 (column-sum norm, upper-bounded cleanly)
            n1 = float(np.max(np.sum(np.abs(M), axis=0))) / (1.0 - gd)
            # Tighter: ||M||_2 = sqrt(||M^T M||_2) <= sqrt(1 + e_R)
            max_norm_R = max(max_norm_R, float(np.sqrt(1.0 + e_R)) * (1.0 + 2.0 * U_MACH))

    max_U_norm = np.zeros(10, dtype=np.float64)
    max_delta_U = np.zeros(10, dtype=np.float64)
    B_norm_ub = np.zeros(10, dtype=np.float64)

    for k, (blk, B, (_name, d, mats)) in enumerate(zip(sdp.blocks, S_blocks, sdp.irreps)):
        mk = blk["m"]
        gmk = gamma_n(mk)
        # Rigorous spectral norm upper bound ||B_k||_2 <= ||B_k||_1 = max_j sum_i |B_{ij}|
        B_norm_ub[k] = float(np.max(np.sum(np.abs(B), axis=0))) / (1.0 - gmk)

        sq = np.zeros(sdp.N, dtype=np.float64)
        for Ua in blk["U"]:
            sq += np.sum(Ua * Ua, axis=1)
        # Conservative upper bound on max_u ||U_k(u)||_F
        max_U_norm[k] = float(np.sqrt(np.max(sq))) / (1.0 - gamma_n(d * 3 + 1))

        gd = gamma_n(d)
        for orb in sdp.orbits:
            sub0 = blk["U"][0][orb, :]
            act = np.where(np.sum(sub0 * sub0, axis=0) > 0.0)[0]
            if len(act) == 0:
                continue
            Q_orb = np.stack([Ua[np.ix_(orb, act)] for Ua in blk["U"]], axis=0)  # (d, sz, mr)
            absQ = np.abs(Q_orb)
            local_pos = {int(v): j for j, v in enumerate(orb)}
            for gi in range(48):
                pr = [local_pos[int(sdp.perm_tab[gi, v])] for v in orb]
                lhs = Q_orb[:, pr, :]
                rhs = np.einsum("ab,bsm->asm", mats[gi], Q_orb)
                rhs_err = (gd / (1.0 - gd)) * np.einsum("ab,bsm->asm", np.abs(mats[gi]), absQ)
                tot_diff = np.abs(lhs - rhs) / (1.0 - U_MACH) + rhs_err
                err_f = np.sqrt(np.sum(tot_diff * tot_diff, axis=(0, 2))) / ((1.0 - g3) ** 2)
                mx = float(np.max(err_f))
                if mx > max_delta_U[k]:
                    max_delta_U[k] = mx

    eq_entry = 0.0
    for k in range(10):
        u_n = max_U_norm[k]
        d_u = max_delta_U[k]
        eq_entry += B_norm_ub[k] * (eta_R * u_n * u_n + d_u * max_norm_R * u_n + u_n * d_u)
    eq_entry *= (1.0 + 16.0 * U_MACH)
    return {
        "eta_R": eta_R,
        "max_norm_R": max_norm_R,
        "max_delta_U": float(np.max(max_delta_U)),
        "eq_entry_bound": eq_entry,
    }


def verify_n7(cert_path: str, delta: float = 1e-8) -> dict:
    t0 = time.time()
    print("=== Rebuilding G_7^core and 10-Block S_4 x C_2 Irrep Basis from Scratch ===", flush=True)
    sdp = SymSDP7()

    d = np.load(cert_path)
    assert int(d["V_core"]) == sdp.V
    assert int(d["R_orbits"]) == sdp.R

    S_blocks = []
    block_stats = []
    for k in range(10):
        m = int(d[f"S_dim_{k}"])
        assert m == sdp.blocks[k]["m"], f"Block {k} dim mismatch"
        triu = d[f"S_triu_{k}"].astype(np.float64)
        B = np.zeros((m, m), dtype=np.float64)
        iu = np.triu_indices(m)
        B[iu] = triu
        B[(iu[1], iu[0])] = triu
        st = verify_block_pd_forward_error(B, delta=delta)
        st["block"] = k
        st["name"] = sdp.blocks[k]["name"]
        block_stats.append(st)
        S_blocks.append(B)

    # Rigorous basis equivariance bound across ALL 15,085 x 15,085 entries
    eq_info = compute_basis_equivariance_bound(sdp, S_blocks)
    eq_entry = eq_info["eq_entry_bound"]

    # Reconstruct S_rep AND its conservative Higham matmul forward-error bound
    S_rep = np.zeros((sdp.R, sdp.N), dtype=np.float64)
    mm_err_rep = np.zeros((sdp.R, sdp.N), dtype=np.float64)
    g20 = gamma_n(20)  # sum_k d_k = 20 terms accumulated into S_rep
    for blk, B in zip(sdp.blocks, S_blocks):
        mk = blk["m"]
        gmk = gamma_n(mk)
        fac = (2.0 * gmk + gmk * gmk) / ((1.0 - gmk) ** 2)
        absB = np.abs(B)
        for Ua, Ua_rep in zip(blk["U"], blk["U_rep"]):
            term = (Ua_rep @ B) @ Ua.T
            S_rep += term
            term_err = fac * ((np.abs(Ua_rep) @ absB) @ np.abs(Ua).T)
            mm_err_rep += term_err + (g20 / (1.0 - g20)) * np.abs(term)
    mm_err_rep *= (1.0 + 4.0 * U_MACH)

    s_p = sdp.rep_to_pairs(S_rep)
    sym_err = float(np.max(np.abs(S_rep - s_p[sdp.cell_pid])))
    assert sym_err < 1e-12, f"Symmetry reconstruction error {sym_err} too large!"

    # Total conservative entrywise uncertainty covering EVERY vertex u in orbit r
    # (both matmul reconstruction of rep row AND basis equivariance to any g(rep))
    entry_err = mm_err_rep + eq_entry

    # Non-edge positive leakage (nominal and conservative upper bound)
    ne_rep = sdp.is_nonedge_pid[sdp.cell_pid[1:, 1:]]
    pos_leak_nom = np.sum(np.where(ne_rep, np.maximum(0.0, S_rep[1:, 1:]), 0.0), axis=1)
    gv = gamma_n(sdp.V)
    pos_leak_hi = np.sum(np.where(ne_rep, np.maximum(0.0, S_rep[1:, 1:] + entry_err[1:, 1:]), 0.0), axis=1) / (1.0 - gv)

    rows_idx = np.arange(1, sdp.R)
    reps_idx = sdp.reps[1:]
    s_uu = S_rep[rows_idx, reps_idx]
    s_0u = S_rep[0, reps_idx]
    e_uu = entry_err[rows_idx, reps_idx]
    e_0u = entry_err[0, reps_idx]

    c_r_nom = -(s_uu + 2.0 * s_0u) - pos_leak_nom
    c_min_nom = float(np.min(c_r_nom))

    # Conservative lower bound on c_u for EVERY vertex u in V_7^core
    lin_hi = (s_uu + 2.0 * s_0u) + (e_uu + 2.0 * e_0u) + U_MACH * (np.abs(s_uu) + 2.0 * np.abs(s_0u))
    c_r_lo = -lin_hi - pos_leak_hi - (1.0 + 4.0 * U_MACH) * U_MACH * (np.abs(lin_hi) + pos_leak_hi)
    c_min_lo = float(np.min(c_r_lo))
    assert c_min_nom > 0.0 and c_min_lo > 0.0, f"Non-positive c_min_lo={c_min_lo}"

    s00_nom = float(S_rep[0, 0])
    s00_hi = (s00_nom + float(entry_err[0, 0])) * (1.0 + 4.0 * U_MACH)

    bound_nom = 4.0 + s00_nom / c_min_nom
    bound_rig = 4.0 + (s00_hi / c_min_lo) * (1.0 + 4.0 * U_MACH)
    assert bound_rig < 87.0, f"Conservative bound {bound_rig} not strictly < 87!"

    worst_raw_dim = max(block_stats, key=lambda x: x["raw_dim_err"])
    worst_fwd_fro = max(block_stats, key=lambda x: x["eps_fro"])
    worst_fwd_inf = max(block_stats, key=lambda x: x["eps_inf"])
    max_chol_res = max(x["raw_max_res"] for x in block_stats)
    min_gersh = min(x["raw_dim_margin"] for x in block_stats)

    elapsed = time.time() - t0
    print("\n======================================================================")
    print(f"  N=7 CONSERVATIVE FORWARD-ERROR VERIFICATION PASSED IN {elapsed:.2f}s!")
    print(f"  All 10 S_4 x C_2 blocks passed exact float64 Cholesky (delta={delta:.1e}):")
    print(f"    max raw |LL^T - (B-dI)|_inf  = {max_chol_res:.3e}")
    print(f"    worst dim-scaled m*res       = {worst_raw_dim['raw_dim_err']:.3e} (block {worst_raw_dim['block']}, m={worst_raw_dim['m']}, ratio={worst_raw_dim['raw_dim_ratio']:.0f}x)")
    print(f"    worst fwd-error Frobenius    = {worst_fwd_fro['eps_fro']:.3e} (block {worst_fwd_fro['block']}, m={worst_fwd_fro['m']}, ratio={worst_fwd_fro['fwd_ratio_fro']:.1f}x)")
    print(f"    worst fwd-error Gershgorin   = {worst_fwd_inf['eps_inf']:.3e} (block {worst_fwd_inf['block']}, m={worst_fwd_inf['m']}, ratio={worst_fwd_inf['fwd_ratio_inf']:.1f}x)")
    print(f"    all-entry basis equiv. err   = {eq_entry:.3e} (max_delta_U={eq_info['max_delta_U']:.2e}, eta_R={eq_info['eta_R']:.2e})")
    print(f"    max S_rep matmul row sum err = {float(np.max(np.sum(mm_err_rep, axis=1))):.3e}")
    print(f"    sym_err                      = {sym_err:.3e}")
    print(f"    nominal   : S_00={s00_nom:.8f}, c_min={c_min_nom:.8f} => D_4(7,2) <= {bound_nom:.8f}")
    print(f"    rigorous  : S_00_hi={s00_hi:.8f}, c_min_lo={c_min_lo:.8f} => D_4(7,2) <= {bound_rig:.8f} < 87")
    print(f"  THEREFORE (in exact real arithmetic):  D_4(7, 2) <= {int(np.floor(bound_rig))}  Q.E.D.")
    print("======================================================================")

    return {
        "n": 7,
        "V_core": sdp.V,
        "delta": delta,
        "max_chol_res": max_chol_res,
        "min_raw_dim_margin": min_gersh,
        "worst_raw_dim_err": worst_raw_dim["raw_dim_err"],
        "worst_raw_dim_ratio": worst_raw_dim["raw_dim_ratio"],
        "worst_fwd_eps_fro": worst_fwd_fro["eps_fro"],
        "worst_fwd_ratio_fro": worst_fwd_fro["fwd_ratio_fro"],
        "worst_fwd_eps_inf": worst_fwd_inf["eps_inf"],
        "worst_fwd_ratio_inf": worst_fwd_inf["fwd_ratio_inf"],
        "basis_equivariance_entry_err": eq_entry,
        "max_srep_matmul_row_err": float(np.max(np.sum(mm_err_rep, axis=1))),
        "sym_err": sym_err,
        "s00_nominal": s00_nom,
        "c_min_nominal": c_min_nom,
        "bound_nominal": bound_nom,
        "s00_hi": s00_hi,
        "c_min_lo": c_min_lo,
        "bound_rigorous": bound_rig,
        "blocks": block_stats,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Conservative forward-error verifier for D_4(7,2) <= 86.")
    ap.add_argument("--cert", default=os.path.join(DIR, "sdp_cert_n7_theta.npz"),
                    help="Path to sdp_cert_n7_theta.npz")
    ap.add_argument("--json-out", default="", help="Optional path to write verification summary JSON")
    args = ap.parse_args()
    summary = verify_n7(args.cert)
    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2)
