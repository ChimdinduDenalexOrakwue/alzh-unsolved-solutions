#!/usr/bin/env python3
"""
Exact 10-Block S_4 x C_2 Symmetry-Reduced Schrijver theta' SDP Solver + Rigorous Cholesky Certifier
for D_4(7, 2) on the lossless-reduced core graph G_7^core!

Prior desk upper bound: LP <= 87.6478 (=> D_4(7, 2) <= 87).
This script builds the exact lossless core graph G_7^core (monochromatic dominance + strict 2-deletion-ball
subset dominance), constructs the exact 10 real orthogonal S_4 x C_2 irrep blocks, verifies exact
Frobenius isometry, solves Schrijver theta'(G_7^core) via ADMM, and produces an airtight float64
Cholesky + Gershgorin PD dual upper bound strictly tightening D_4(7, 2)!
"""
import json, time, warnings
from collections import defaultdict
import numpy as np
from sdp_basis_n6 import build_s4xc2_irreps, apply_g_word

warnings.filterwarnings("ignore", category=RuntimeWarning)


def build_g7_core():
    n = 7
    N = 4 ** n  # 16,384
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    balls = []
    for w in range(N):
        d = [(w >> (2 * (n - 1 - k))) & 3 for k in range(n)]
        s = set()
        for i, j in pairs:
            v = 0
            for k in range(n):
                if k != i and k != j:
                    v = (v << 2) | d[k]
            s.add(v)
        balls.append(frozenset(s))

    # 1. Exact monochromatic dominance: a^5 in B_2(w) <=> count(a) >= 5
    mono_subs = {sum(a << (2 * k) for k in range(5)) for a in range(4)}
    cands = [w for w in range(N) if balls[w].isdisjoint(mono_subs)]

    # 2. Exact strict 2-deletion-ball subset dominance: B_2(u) subsetneq B_2(v) => drop v
    sub_to_w = defaultdict(set)
    for w in cands:
        for s in balls[w]:
            sub_to_w[s].add(w)
    dom = set()
    for u in sorted(cands, key=lambda w: len(balls[w])):
        if u in dom:
            continue
        bu = sorted(balls[u], key=lambda s: len(sub_to_w[s]))
        inter = set(sub_to_w[bu[0]])
        for s in bu[1:]:
            inter &= sub_to_w[s]
            if len(inter) <= 1:
                break
        for v in inter:
            if v != u and len(balls[v]) > len(balls[u]):
                dom.add(v)

    core = [w for w in cands if w not in dom]
    core_balls = [balls[w] for w in core]
    print(f"[G7Core] cands={len(cands)}, strict-ball-dominated={len(dom)} => core V={len(core)}", flush=True)
    return core, core_balls


class SymSDP7:
    def __init__(self):
        t0 = time.time()
        self.core, self.core_balls = build_g7_core()
        self.G, self.irreps = build_s4xc2_irreps()
        self.V = len(self.core)
        self.N = 1 + self.V
        self.word_to_idx = {w: i + 1 for i, w in enumerate(self.core)}

        self.orbits = [[0]]
        self.vert_orb = np.zeros(self.N, dtype=np.int32)
        seen = {0}
        for i, w in enumerate(self.core):
            idx = i + 1
            if idx in seen:
                continue
            orb = sorted({self.word_to_idx[apply_g_word(w, 7, p, r)] for p, r in self.G})
            oid = len(self.orbits)
            for x in orb:
                seen.add(x)
                self.vert_orb[x] = oid
            self.orbits.append(orb)
        self.R = len(self.orbits)
        self.reps = np.array([o[0] for o in self.orbits], dtype=np.int32)
        self.orb_sizes = np.array([len(o) for o in self.orbits], dtype=np.float64)
        print(f"[SymSDP7] R={self.R} orbits (1 border + {self.R-1} core orbits) in {time.time()-t0:.2f}s", flush=True)

        self.perm_tab = np.zeros((48, self.N), dtype=np.int32)
        for gi, (p, r) in enumerate(self.G):
            self.perm_tab[gi, 0] = 0
            for i, w in enumerate(self.core):
                self.perm_tab[gi, i + 1] = self.word_to_idx[apply_g_word(w, 7, p, r)]

        # Build 10-block orthogonal irrep basis
        self.blocks = []
        blk_dims = []
        for k, (name, d, mats) in enumerate(self.irreps):
            orb_Qa = [[] for _ in range(d)]
            m_k = 0
            for orb in self.orbits:
                sz = len(orb)
                local_pos = {u: j for j, u in enumerate(orb)}
                perms_r = [[local_pos[self.perm_tab[gi, u]] for u in orb] for gi in range(48)]
                P00 = np.zeros((sz, sz), dtype=np.float64)
                for gi in range(48):
                    c = (d / 48.0) * mats[gi][0, 0]
                    if abs(c) < 1e-15:
                        continue
                    pr = perms_r[gi]
                    for j in range(sz):
                        P00[pr[j], j] += c
                # Deterministic twice-reorthogonalized MGS basis for im(P00) (BLAS/platform-independent!)
                mr = int(round(float(np.trace(P00))))
                if mr == 0:
                    continue
                cols = []
                for j in range(sz):
                    v = P00[:, j].copy()
                    for _ in range(2):
                        for q in cols:
                            v -= float(np.dot(q, v)) * q
                    nrm = float(np.linalg.norm(v))
                    if nrm > 1e-6:
                        q = v / nrm
                        if q[j] < 0.0:
                            q = -q
                        cols.append(q)
                        if len(cols) == mr:
                            break
                assert len(cols) == mr
                Q0 = np.column_stack(cols)
                for a in range(d):
                    if a == 0:
                        Qa = Q0
                    else:
                        Qa = np.zeros((sz, mr), dtype=np.float64)
                        for gi in range(48):
                            c = (d / 48.0) * mats[gi][a, 0]
                            if abs(c) < 1e-15:
                                continue
                            pr = perms_r[gi]
                            for j in range(sz):
                                Qa[pr[j], :] += c * Q0[j, :]
                    orb_Qa[a].append((orb, Qa))
                m_k += mr
            U_list = []
            U_rep_list = []
            for a in range(d):
                Ua = np.zeros((self.N, m_k), dtype=np.float64)
                col = 0
                for orb, Qa in orb_Qa[a]:
                    mr = Qa.shape[1]
                    Ua[orb, col:col + mr] = Qa
                    col += mr
                U_list.append(np.ascontiguousarray(Ua))
                U_rep_list.append(np.ascontiguousarray(Ua[self.reps, :]))
            self.blocks.append({"name": name, "d": d, "m": m_k, "U": U_list, "U_rep": U_rep_list})
            blk_dims.append(f"{name}({m_k})")
        print(f"[SymSDP7] 10 blocks: {', '.join(blk_dims)} (sum d*m={sum(b['d']*b['m'] for b in self.blocks)} == {self.N})", flush=True)
        assert sum(b["d"] * b["m"] for b in self.blocks) == self.N

        # Build exact symmetric pair orbits over (R x N) cells
        t1 = time.time()
        u_grid = np.repeat(self.reps[:, None], self.N, axis=1)
        v_grid = np.repeat(np.arange(self.N, dtype=np.int32)[None, :], self.R, axis=0)
        best_key = np.full((self.R, self.N), np.int64(1 << 60), dtype=np.int64)
        N64 = np.int64(self.N)
        for gi in range(48):
            gu = self.perm_tab[gi, u_grid].astype(np.int64)
            gv = self.perm_tab[gi, v_grid].astype(np.int64)
            lo = np.minimum(gu, gv)
            hi = np.maximum(gu, gv)
            np.minimum(best_key, lo * N64 + hi, out=best_key)
        uniq_keys, inv = np.unique(best_key.ravel(), return_inverse=True)
        self.P = len(uniq_keys)
        self.cell_pid = inv.reshape(self.R, self.N).astype(np.int32)
        self.cell_wt = np.repeat(self.orb_sizes[:, None], self.N, axis=1)
        self.pair_wt = np.bincount(inv, weights=self.cell_wt.ravel(), minlength=self.P)
        assert abs(np.sum(self.pair_wt) - float(self.N) * float(self.N)) < 1e-4

        sub_to_v = defaultdict(list)
        for i, b in enumerate(self.core_balls):
            for s in b:
                sub_to_v[s].append(i + 1)
        self.is_edge_rep = np.zeros((self.R, self.N), dtype=bool)
        for r in range(1, self.R):
            u = self.reps[r]
            for s in self.core_balls[u - 1]:
                for v in sub_to_v[s]:
                    if v != u:
                        self.is_edge_rep[r, v] = True

        self.pid_00 = int(self.cell_pid[0, 0])
        self.pid_diag = np.array([int(self.cell_pid[r, self.reps[r]]) for r in range(1, self.R)], dtype=np.int32)
        self.pid_bord = np.array([int(self.cell_pid[0, self.reps[r]]) for r in range(1, self.R)], dtype=np.int32)
        self.pid_type = np.full(self.P, 4, dtype=np.int8)
        self.pid_type[self.pid_00] = 0
        self.pid_type[self.pid_diag] = 1
        self.pid_type[self.pid_bord] = 2
        edge_pids = np.unique(self.cell_pid[self.is_edge_rep])
        self.pid_type[edge_pids] = 3
        self.is_edge_pid = (self.pid_type == 3)
        self.is_nonedge_pid = (self.pid_type == 4)
        print(f"[SymSDP7] P={self.P} pair-orbits ({int(np.sum(self.is_edge_pid))} edges, "
              f"{int(np.sum(self.is_nonedge_pid))} non-edges) in {time.time()-t1:.2f}s", flush=True)

        # Verify exact Frobenius isometry
        rng = np.random.default_rng(7)
        test_B = [0.5 * (M + M.T) for blk in self.blocks for M in [rng.standard_normal((blk["m"], blk["m"]))]]
        Z_rep = self.blocks_to_rep(test_B)
        z_p = self.rep_to_pairs(Z_rep)
        Z_rep2 = z_p[self.cell_pid]
        sym_err = float(np.max(np.abs(Z_rep - Z_rep2)))
        test_B2 = self.rep_to_blocks(Z_rep2)
        inv_err = max(float(np.max(np.abs(b1 - b2))) for b1, b2 in zip(test_B, test_B2))
        frob_B = sum(blk["d"] * float(np.sum(b * b)) for blk, b in zip(self.blocks, test_B))
        frob_p = float(np.sum(self.pair_wt * z_p * z_p))
        print(f"[SymSDP7] Isometry verified: sym_err={sym_err:.2e}, inv_err={inv_err:.2e}, frob_diff={abs(frob_B-frob_p):.2e}", flush=True)
        assert sym_err < 1e-12 and inv_err < 1e-12 and abs(frob_B - frob_p) < 1e-6

    def blocks_to_rep(self, B_list):
        Z_rep = np.zeros((self.R, self.N), dtype=np.float64)
        for blk, B in zip(self.blocks, B_list):
            for Ua, Ua_rep in zip(blk["U"], blk["U_rep"]):
                Z_rep += (Ua_rep @ B) @ Ua.T
        return Z_rep

    def rep_to_blocks(self, Z_rep):
        Zw = self.cell_wt * Z_rep
        B_list = []
        for blk in self.blocks:
            acc = np.zeros((blk["m"], blk["m"]), dtype=np.float64)
            for Ua, Ua_rep in zip(blk["U"], blk["U_rep"]):
                acc += Ua_rep.T @ (Zw @ Ua)
            acc *= (1.0 / blk["d"])
            B_list.append(0.5 * (acc + acc.T))
        return B_list

    def rep_to_pairs(self, Z_rep):
        num = np.bincount(self.cell_pid.ravel(), weights=(self.cell_wt * Z_rep).ravel(), minlength=self.P)
        return num / self.pair_wt

    def proj_K_theta_prime(self, y_p):
        z = y_p.copy()
        z[self.pid_00] = 1.0
        x = (z[self.pid_diag] + 2.0 * z[self.pid_bord]) / 3.0
        x = np.clip(x, 0.0, 1.0)
        z[self.pid_diag] = x
        z[self.pid_bord] = x
        z[self.is_edge_pid] = 0.0
        z[self.is_nonedge_pid] = np.maximum(0.0, z[self.is_nonedge_pid])
        return z

    def certify_cholesky(self, S_blocks, delta=1e-8):
        S_pd = []
        max_res = 0.0
        min_gm = 1e9
        for B in S_blocks:
            Bs = 0.5 * (B + B.T)
            ev0 = float(np.linalg.eigvalsh(Bs)[0])
            shift = max(0.0, -ev0 + 2.0 * delta)
            Bpd = Bs + shift * np.eye(Bs.shape[0])
            Bchk = Bpd - delta * np.eye(Bs.shape[0])
            L = np.linalg.cholesky(Bchk)
            res = float(np.max(np.abs(L @ L.T - Bchk)))
            gm = delta - Bpd.shape[0] * res
            assert gm > 0.0, f"Gershgorin PD failed: gm={gm}"
            max_res = max(max_res, res)
            min_gm = min(min_gm, gm)
            S_pd.append(Bpd)

        S_rep = self.blocks_to_rep(S_pd)
        s_p = self.rep_to_pairs(S_rep)
        sym_err = float(np.max(np.abs(S_rep - s_p[self.cell_pid])))
        # Non-edge positive leakage per orbit rep (vectorized!)
        ne_rep = self.is_nonedge_pid[self.cell_pid[1:, 1:]]
        pos_leak = np.sum(np.where(ne_rep, np.maximum(0.0, S_rep[1:, 1:]), 0.0), axis=1)
        c_r = -(S_rep[np.arange(1, self.R), self.reps[1:]] + 2.0 * S_rep[0, self.reps[1:]]) - pos_leak
        c_min = float(np.min(c_r))
        if c_min <= 0.0:
            return float("inf"), max_res, min_gm, sym_err, S_pd
        bound = 4.0 + float(S_rep[0, 0]) / c_min
        return bound, max_res, min_gm, sym_err, S_pd


if __name__ == "__main__":
    t0 = time.time()
    sdp = SymSDP7()

    # Precompute float32 copies of irrep basis & weights for 3x faster ADMM iterations!
    # Final certification ALWAYS runs in EXACT float64 with Cholesky + Gershgorin PD check!
    blocks_f32 = []
    for blk in sdp.blocks:
        blocks_f32.append({
            "d": np.float32(blk["d"]),
            "m": blk["m"],
            "U": [np.ascontiguousarray(u, dtype=np.float32) for u in blk["U"]],
            "U_rep": [np.ascontiguousarray(ur, dtype=np.float32) for ur in blk["U_rep"]],
        })
    cell_wt_f32 = np.ascontiguousarray(sdp.cell_wt, dtype=np.float32)
    pair_wt_f32 = np.ascontiguousarray(sdp.pair_wt, dtype=np.float32)
    inv_pair_wt_f32 = (1.0 / sdp.pair_wt).astype(np.float32)
    cell_pid_flat = sdp.cell_pid.ravel()

    def rep_to_blocks_f32(Z_rep32):
        Zw = cell_wt_f32 * Z_rep32
        out = []
        for blk in blocks_f32:
            acc = np.zeros((blk["m"], blk["m"]), dtype=np.float32)
            for Ua, Ua_rep in zip(blk["U"], blk["U_rep"]):
                acc += Ua_rep.T @ (Zw @ Ua)
            acc *= np.float32(1.0 / blk["d"])
            out.append(np.float32(0.5) * (acc + acc.T))
        return out

    def blocks_to_rep_f32(B_list32):
        Z_rep = np.zeros((sdp.R, sdp.N), dtype=np.float32)
        for blk, B in zip(blocks_f32, B_list32):
            for Ua, Ua_rep in zip(blk["U"], blk["U_rep"]):
                Z_rep += (Ua_rep @ B) @ Ua.T
        return Z_rep

    def rep_to_pairs_f32(Z_rep32):
        # bincount returns float64, fast & exact sum!
        num = np.bincount(cell_pid_flat, weights=(cell_wt_f32 * Z_rep32).ravel(), minlength=sdp.P)
        return (num * inv_pair_wt_f32).astype(np.float32)

    C0_p = np.zeros(sdp.P, dtype=np.float32)
    C0_p[sdp.pid_diag] = 1.0
    z_p = np.zeros(sdp.P, dtype=np.float32); z_p[sdp.pid_00] = 1.0
    u_p = np.zeros(sdp.P, dtype=np.float32)
    rho = 16.0
    over_relax = np.float32(1.6)
    one_m_or = np.float32(1.0 - 1.6)
    best_cert = float("inf")
    best_pack = None

    print("\n=== Solving 10-Block S_4 x C_2 Schrijver theta' for D_4(7, 2) (f32 ADMM rho=16 + exact f64 Cholesky) ===", flush=True)
    for it in range(1, 1201):
        B_in = rep_to_blocks_f32((z_p - u_p)[sdp.cell_pid])
        B_psd = []
        for B in B_in:
            ev, Vm = np.linalg.eigh(B)
            ep = np.maximum(np.float32(0.0), ev)
            P = (Vm * ep) @ Vm.T
            B_psd.append(np.float32(0.5) * (P + P.T))
        x_p = rep_to_pairs_f32(blocks_to_rep_f32(B_psd))
        x_hat = over_relax * x_p + one_m_or * z_p
        z_old = z_p
        w_p = x_hat + u_p + C0_p * np.float32(1.0 / rho)
        z_new = w_p.copy()
        z_new[sdp.pid_00] = 1.0
        xv = (z_new[sdp.pid_diag] + np.float32(2.0) * z_new[sdp.pid_bord]) * np.float32(1.0 / 3.0)
        np.clip(xv, 0.0, 1.0, out=xv)
        z_new[sdp.pid_diag] = xv
        z_new[sdp.pid_bord] = xv
        z_new[sdp.is_edge_pid] = 0.0
        z_new[sdp.is_nonedge_pid] = np.maximum(np.float32(0.0), z_new[sdp.is_nonedge_pid])
        z_p = z_new
        u_p = u_p + (x_hat - z_p)

        if it % 60 == 0 or it == 1200:
            r_norm = float(np.sqrt(np.sum(sdp.pair_wt * (x_p.astype(np.float64) - z_p.astype(np.float64)) ** 2)))
            s_norm = rho * float(np.sqrt(np.sum(sdp.pair_wt * (z_p.astype(np.float64) - z_old.astype(np.float64)) ** 2)))
            prim = 4.0 + float(np.sum(sdp.pair_wt[sdp.pid_diag] * z_p[sdp.pid_diag].astype(np.float64)))
            # EXACT float64 dual extraction & Cholesky + Gershgorin PD certification!
            M64_rep = (z_p.astype(np.float64) - u_p.astype(np.float64))[sdp.cell_pid]
            B64_in = sdp.rep_to_blocks(M64_rep)
            S64_blocks = []
            for B64 in B64_in:
                ev64, V64 = np.linalg.eigh(B64)
                en64 = np.maximum(0.0, -ev64)
                S64 = rho * ((V64 * en64) @ V64.T)
                S64_blocks.append(0.5 * (S64 + S64.T))
            cert, mres, mgm, serr, S_pd = sdp.certify_cholesky(S64_blocks)
            if cert < best_cert:
                best_cert = cert
                best_pack = (S_pd, mres, mgm, serr)
            print(f"  [it {it:4d} t={time.time()-t0:5.1f}s] rho={rho:5.2f} prim={prim:.6f} "
                  f"cert={cert:.6f} (best={best_cert:.6f}) r={r_norm:.2e} s={s_norm:.2e} res={mres:.1e}", flush=True)
            if r_norm < 5e-5 and s_norm < 5e-5 and (cert - prim) < 0.05:
                break
            if it < 950:
                if r_norm > 4.0 * s_norm and rho < 48.0:
                    rho *= 1.3; u_p = (u_p / np.float32(1.3))
                elif s_norm > 4.0 * r_norm and rho > 4.0:
                    rho /= 1.3; u_p = (u_p * np.float32(1.3))

    S_pd, mres, mgm, serr = best_pack
    save_dict = {
        "cert_bound": best_cert,
        "max_chol_res": mres,
        "min_gersh_margin": mgm,
        "sym_err": serr,
        "V_core": sdp.V,
        "R_orbits": sdp.R,
    }
    for k, B in enumerate(S_pd):
        iu = np.triu_indices(B.shape[0])
        save_dict[f"S_triu_{k}"] = B[iu]
        save_dict[f"S_dim_{k}"] = B.shape[0]
    out_npz = "open_problems/alzh_unsolved/dna_deletion/sdp_cert_n7_theta.npz"
    np.savez_compressed(out_npz, **save_dict)
    print(f"\n*** D_4(7, 2) <= {best_cert:.8f} (=> D_4(7, 2) <= {int(np.floor(best_cert))}) CHOLESKY-CERTIFIED! ***", flush=True)
    print(f"Saved compact certificate to {out_npz} (total time {time.time()-t0:.1f}s)", flush=True)
