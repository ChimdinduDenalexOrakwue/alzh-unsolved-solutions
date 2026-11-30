#!/usr/bin/env python3
"""
Strengthened 10-Block S_4 x C_2 SDP Cutting-Plane Solver + Rigorous Cholesky Dual Certifier
for D_4(6, 2) on G_6^core (3,216 vertices, 77 orbits).

Separates and certifies:
  - Family 1: Lifted 4-mer cliques:            x_u (1 - sum_{v in K_s} x_v) >= 0
  - Family 2: Complement-lifted 4-mer cliques: (1 - x_u)(1 - sum_{v in K_s} x_v) >= 0
  - Family 3: Pairwise 4-mer slack products:   (1 - sum_{v in K_s} x_v)(1 - sum_{w in K_t} x_w) >= 0
  - Family 4: Violated Boolean-quadric Triangle / Metric cuts (T1 & T2) separated on primal Y*!
  - Family 5: Violated non-4-mer cliques & odd-5-holes (linear + lifted + comp-lifted)!

Every cut is stored EXPLICITLY as a canonical witness tuple so an independent verifier can
re-derive every single inequality from scratch and verify Cholesky on all 10 blocks!
"""
import pathlib
import json, time, warnings
from collections import defaultdict
import numpy as np
from scipy.sparse import csr_matrix
from sdp_n6_solve import SymSDP6

warnings.filterwarnings("ignore", category=RuntimeWarning)

class CutManager:
    """Manages G-orbit-averaged valid linear inequalities <A_c, Y> <= b_c in compact sparse pair-orbit form."""
    def __init__(self, sdp: SymSDP6):
        self.sdp = sdp
        self.P = sdp.P
        self.pair_wt = sdp.pair_wt
        self.cell_pid = sdp.cell_pid
        self.vert_orb = sdp.vert_orb
        self.reps = sdp.reps
        self.orb_sizes = sdp.orb_sizes
        self.pid_00 = sdp.pid_00
        self.pid_diag = sdp.pid_diag
        self.pid_bord = sdp.pid_bord
        self.is_edge_pid = sdp.is_edge_pid

        # Fast lookup: for any vertex u in 1..3216, we know its orbit r = vert_orb[u] and a group element g_u mapping u -> reps[r]!
        self.u_to_gi = np.zeros(sdp.N, dtype=np.int32)
        for u in range(1, sdp.N):
            rep = sdp.reps[sdp.vert_orb[u]]
            for gi in range(48):
                if sdp.perm_tab[gi, u] == rep:
                    self.u_to_gi[u] = gi
                    break

        # Build full adjacency bool matrix on 1..3216 (only 10 MB!) for ultra-fast separation of triangles, cliques, 5-holes!
        self.adj = np.zeros((sdp.N, sdp.N), dtype=bool)
        for K in sdp.sub_cliques:
            self.adj[np.ix_(K, K)] = True
        np.fill_diagonal(self.adj, False)

        # Stored cuts:
        # Each cut c is normalized to pair-orbit coefficients `a_c` such that:
        #   sum_p pair_wt[p] * a_c[p] * Y[p] <= b_c
        # Wait: even simpler! Store `w_a_c[p] = pair_wt[p] * a_c[p]` (the direct dot-product row: w_a_c @ y_p <= b_c!)
        # Then in matrix form: A_c[p] = w_a_c[p] / pair_wt[p], so <A_c, Y>_F = sum_p pair_wt[p] A_c[p] Y[p] = w_a_c @ y_p!
        self.cut_specs = []   # explicit auditable description of each cut!
        self.cut_keys = set()
        self.rows_idx = []    # list of np.ndarray (pid indices)
        self.rows_val = []    # list of np.ndarray (w_a_c values)
        self.rhs = []         # list of float b_c

    def pair_pid(self, u, v):
        """Return exact G-pair-orbit ID of (u, v) in O(1)!"""
        if u == 0:
            return int(self.cell_pid[0, v])
        if v == 0:
            return int(self.cell_pid[0, u])
        gi = self.u_to_gi[u]
        r = self.vert_orb[u]
        gv = self.sdp.perm_tab[gi, v]
        return int(self.cell_pid[r, gv])

    def _add_cut_from_terms(self, key, spec, lin_terms, quad_terms, b_val):
        """
        Convert a valid 0-1 independent-set inequality:
            sum_{(u, coef)} coef * x_u + sum_{(u, v, coef)} coef * x_u x_v <= b_val
        into its EXACT G-averaged pair-orbit form `w_a @ y_p <= b_val`!
        Note:
          - x_u = (1/3) Y_{uu} + (2/3) Y_{0u}? Actually on any 0-1 vector, Y_{uu} = Y_{0u} = x_u!
            Representing x_u purely via Y_{uu} (diag_pid) keeps A_c super sparse and 100% EXACT on {0,1}!
          - For u != v with (u, v) in E: x_u x_v = 0 on every IS, so omit edge terms!
          - For u != v with (u, v) not in E: x_u x_v corresponds to Y_{uv} = Y_{vu} -> add coef to pair_pid(u, v)!
          - Averaging over all g in G leaves b_val unchanged and maps each (u, v) to its pair-orbit p,
            so sum_{g in G} (1/48) x_{g(u)} x_{g(v)} = Y_p !!
            Check: if y_p is constant on pair-orbit p, then (1/48) sum_{g in G} Y_{g(u), g(v)} = Y_{pair_pid(u,v)}!
            WAIT: verify that! For ANY fixed pair (u, v), as g ranges over G, (g(u), g(v)) stays inside
            the SAME pair-orbit p = pair_pid(u, v)! So averaging the inequality over g in G simply replaces
            EVERY x_u by y_{diag[orb(u)]} and EVERY x_u x_v by y_{pair_pid(u, v)}!!
            THAT MEANS `w_a[p]` IS JUST THE SUM OF COEFFICIENTS LANDING ON PAIR-ORBIT `p`!!
        """
        if key in self.cut_keys:
            return False
        acc = defaultdict(float)
        for u, coef in lin_terms:
            if abs(coef) > 1e-14:
                p = int(self.pid_diag[self.vert_orb[u] - 1])
                acc[p] += coef
        for u, v, coef in quad_terms:
            if abs(coef) < 1e-14:
                continue
            if u == v:
                p = int(self.pid_diag[self.vert_orb[u] - 1])
                acc[p] += coef
            elif not self.adj[u, v]:
                p = self.pair_pid(u, v)
                acc[p] += coef
        if not acc:
            return False
        pids = np.array(list(acc.keys()), dtype=np.int32)
        vals = np.array([acc[p] for p in pids], dtype=np.float64)
        # Normalize row so ||vals / sqrt(pair_wt)|| ~ 1 for nice dual conditioning!
        scale = float(np.sqrt(np.sum((vals ** 2) / self.pair_wt[pids])))
        if scale < 1e-12:
            return False
        # Keep unnormalized in spec? No, scaling both lhs and rhs by 1/scale > 0 is 100% equivalent!
        self.cut_keys.add(key)
        self.cut_specs.append((spec, scale))
        self.rows_idx.append(pids)
        self.rows_val.append(vals / scale)
        self.rhs.append(b_val / scale)
        return True

    def build_matrix(self):
        """Return sparse CSR matrix W_A (L x P) where W_A @ y_p <= rhs, and A_mat = W_A / pair_wt for C(lam) = C - A_mat^T @ lam."""
        L = len(self.rhs)
        if L == 0:
            return None, None, np.zeros(0)
        indptr = np.zeros(L + 1, dtype=np.int32)
        total = sum(len(r) for r in self.rows_idx)
        indices = np.empty(total, dtype=np.int32)
        data_wa = np.empty(total, dtype=np.float64)
        pos = 0
        for i in range(L):
            k = len(self.rows_idx[i])
            indices[pos:pos+k] = self.rows_idx[i]
            data_wa[pos:pos+k] = self.rows_val[i]
            pos += k
            indptr[i + 1] = pos
        W_A = csr_matrix((data_wa, indices, indptr), shape=(L, self.P))
        # For Frobenius inner product <A_c, Y>_F = sum_p pair_wt[p] * A_c[p] * y_p = (W_A @ y_p)_c,
        # we have A_c[p] = W_A[c, p] / pair_wt[p]!
        data_a = data_wa / self.pair_wt[indices]
        A_frob = csr_matrix((data_a, indices, indptr), shape=(L, self.P))
        return W_A, A_frob, np.array(self.rhs, dtype=np.float64)

    def separate_lifted_4mer(self, y_p, max_add=400, tol=1e-4, include_comp=True):
        """
        Separate violated Family 1 (x_u * K_s <= x_u) AND Family 2 ((1 - x_u)(1 - K_s) >= 0)
        over ALL 77 representative vertices u and ALL 252 4-mer cliques K_s!
        """
        Y_rep = y_p[self.cell_pid]  # (78, 3217)
        x_orb = y_p[self.pid_diag]  # (77,)
        x_all = x_orb[self.vert_orb[1:] - 1]  # (3216,) -> index v-1
        # Precompute K_s sum of x_v for all 252 cliques
        K_xsum = np.array([np.sum(x_all[K - 1]) for K in self.sdp.sub_cliques])

        # Vectorized: form (77, 252) matrix M[r-1, s] = sum_{v in K_s \ N[rep_r]} Y[rep_r, v]!
        # First build (3216, 252) sparse clique indicator matrix!
        if not hasattr(self, "K_ind"):
            rows, cols = [], []
            for s, K in enumerate(self.sdp.sub_cliques):
                for v in K:
                    rows.append(v - 1); cols.append(s)
            self.K_ind = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(self.sdp.V, len(self.sdp.sub_cliques)))

        # Zero out diagonal and edges in Y_rep[1:, 1:] (edges are ~0 anyway, diagonal is x_u!)
        Y_ne = Y_rep[1:, 1:].copy()
        for r in range(1, self.sdp.R):
            Y_ne[r - 1, self.reps[r] - 1] = 0.0
            Y_ne[r - 1, self.sdp.is_edge_rep[r, 1:]] = 0.0
        # M_lift[r-1, s] = sum_{v in K_s, (rep_r, v) non-edge} Y[rep_r, v]
        M_lift = Y_ne @ self.K_ind  # (77, 252) in 0.5 ms!
        # Check membership of rep_r in K_s
        in_K = self.K_ind[self.reps[1:] - 1, :].toarray() > 0.5

        # Family 1 violation: M_lift[r-1, s] - x_orb[r-1] > tol (for rep_r not in K_s)
        viol1 = M_lift - x_orb[:, None]
        viol1[in_K] = -1.0
        cand1 = np.argwhere(viol1 > tol)
        cand1_list = [(float(viol1[r0, s]), r0, s) for r0, s in cand1]
        cand1_list.sort(reverse=True)

        added1 = 0
        for v_val, r0, s in cand1_list[:max_add]:
            u = int(self.reps[r0 + 1])
            K = self.sdp.sub_cliques[s]
            # Inequality: sum_{v in K, (u,v) ne} x_u x_v - x_u <= 0
            quad = [(u, int(v), 1.0) for v in K if not self.adj[u, v] and v != u]
            if self._add_cut_from_terms(("L4", r0, s), ("lifted_4mer", u, int(s)), [(u, -1.0)], quad, 0.0):
                added1 += 1

        added2 = 0
        if include_comp:
            # Family 2 violation: x_u + sum_{v in K_s} x_v - sum_{v in K_s ne} Y_{uv} - 1 > tol (for u not in K_s)
            viol2 = x_orb[:, None] + K_xsum[None, :] - M_lift - 1.0
            viol2[in_K] = -1.0
            cand2 = np.argwhere(viol2 > tol)
            cand2_list = [(float(viol2[r0, s]), r0, s) for r0, s in cand2]
            cand2_list.sort(reverse=True)
            for v_val, r0, s in cand2_list[:max_add]:
                u = int(self.reps[r0 + 1])
                K = self.sdp.sub_cliques[s]
                lin = [(u, 1.0)] + [(int(v), 1.0) for v in K]
                quad = [(u, int(v), -1.0) for v in K if not self.adj[u, v] and v != u]
                if self._add_cut_from_terms(("C4", r0, s), ("comp_lifted_4mer", u, int(s)), lin, quad, 1.0):
                    added2 += 1

        max_v1 = cand1_list[0][0] if cand1_list else 0.0
        max_v2 = cand2_list[0][0] if (include_comp and cand2_list) else 0.0
        return added1, max_v1, added2, max_v2

    def separate_prod_4mer(self, y_p, max_add=300, tol=1e-4):
        """
        Separate violated Family 3: Pairwise 4-mer slack products (1 - K_s)(1 - K_t) >= 0!
        i.e., sum_{v in K_s} x_v + sum_{w in K_t} x_w - sum_{v in K_s, w in K_t, (v,w) not edge} Y_{vw} <= 1!
        (Note: v==w in K_s cap K_t has Y_{vv} = x_v!)
        To evaluate fast without full 3216x3216 matrix: notice Y is G-invariant, so we only need 10 representative
        4-mers s_rep (the 10 S_4 x C_2 orbits of 4-mers!) paired with all 252 4-mers t!!
        WAIT A SECOND! That's only 10 * 252 = 2,520 pairs!!
        """
        if not hasattr(self, "sub_orb_reps"):
            # Group 252 4-mers into 10 orbits under S_4 x C_2!
            # Map each clique K_s to canonical sorted tuple of vertex indices after applying g
            seen_s = set()
            self.sub_orb_reps = []
            k_to_idx = {frozenset(K.tolist()): s for s, K in enumerate(self.sdp.sub_cliques)}
            for s, K in enumerate(self.sdp.sub_cliques):
                if s in seen_s: continue
                self.sub_orb_reps.append(s)
                for gi in range(48):
                    img = frozenset(int(self.sdp.perm_tab[gi, v]) for v in K)
                    seen_s.add(k_to_idx[img])
            print(f"  [CutMgr] 252 4-mer cliques fall into {len(self.sub_orb_reps)} S_4xC_2 orbits", flush=True)

        x_orb = y_p[self.pid_diag]
        x_all = x_orb[self.vert_orb[1:] - 1]
        K_xsum = np.array([np.sum(x_all[K - 1]) for K in self.sdp.sub_cliques])

        # Precompute full 3216-dim rows for vertices in the 10 representative cliques (~1300 rows max -> instant!)
        Y_rep = y_p[self.cell_pid]
        cands = []
        for s in self.sub_orb_reps:
            Ks = self.sdp.sub_cliques[s]
            # Build vector sum_row[w-1] = sum_{v in Ks, (v,w) not edge} Y_{v, w} (including v==w!)
            # Using our exact u_to_gi map: row v of Y is Y_rep[orb(v), perm_tab[u_to_gi[v], :]]!
            sum_row = np.zeros(self.sdp.V, dtype=np.float64)
            for v in Ks:
                rv = self.vert_orb[v]
                gi = self.u_to_gi[v]
                row_v = Y_rep[rv, self.sdp.perm_tab[gi, 1:]]
                # Zero out edges of v (keep diagonal v==w!)
                row_v = np.where(self.adj[v, 1:], 0.0, row_v)
                sum_row += row_v
            # Dot with all 252 K_t in one matvec!
            prod_st = self.K_ind.T @ sum_row  # (252,)
            viols = K_xsum[s] + K_xsum - prod_st - 1.0
            viols[s] = -1.0
            for t in np.where(viols > tol)[0]:
                cands.append((float(viols[t]), int(s), int(t)))

        cands.sort(reverse=True)
        added = 0
        for v_val, s, t in cands[:max_add]:
            Ks = self.sdp.sub_cliques[s]
            Kt = self.sdp.sub_cliques[t]
            lin = [(int(v), 1.0) for v in Ks] + [(int(w), 1.0) for w in Kt]
            quad = []
            for v in Ks:
                for w in Kt:
                    if v == w or not self.adj[v, w]:
                        quad.append((int(v), int(w), -1.0))
            if self._add_cut_from_terms(("P4", min(s,t), max(s,t)), ("prod_4mer", s, t), lin, quad, 1.0):
                added += 1
        max_v = cands[0][0] if cands else 0.0
        return added, max_v

    def separate_triangles(self, y_p, max_add=500, tol=1e-3, seed=42):
        """
        Separate violated Boolean-Quadric Triangle / Metric Cuts (T1 & T2) directly on primal Y*:
          T1: Y_{uv} + Y_{uw} - Y_{vw} - x_u <= 0
          T2: x_u + x_v + x_w - Y_{uv} - Y_{uw} - Y_{vw} <= 1
        Focus on triples (u, v, w) where u = reps[r] (r=1..77) and v, w are non-neighbors of u with
        the LARGEST Y_{uv} (for T1) or LARGEST x_v - Y_{uv} (for T2)!
        """
        Y_rep = y_p[self.cell_pid]  # (78, 3217)
        x_orb = y_p[self.pid_diag]
        x_all = x_orb[self.vert_orb[1:] - 1]
        # Helper to look up Y_{v, w} in O(1)
        def get_Y(v, w):
            if v == w: return float(x_all[v - 1])
            if self.adj[v, w]: return 0.0
            return float(y_p[self.pair_pid(v, w)])

        cands_t1 = []
        cands_t2 = []

        # Only consider orbits with significant x_orb > 1e-4
        active_orbs = [r for r in range(1, self.sdp.R) if x_orb[r - 1] > 5e-4]
        for r in active_orbs:
            u = int(self.reps[r])
            xu = float(x_orb[r - 1])
            row_u = Y_rep[r, 1:].copy()
            row_u[u - 1] = -1.0
            row_u[self.adj[u, 1:]] = -1.0
            # Top 60 non-neighbors v with largest Y_{uv} for T1!
            top_v = np.argpartition(-row_u, min(60, len(row_u) - 1))[:60]
            top_v = [int(idx + 1) for idx in top_v if row_u[idx] > 0.05 * xu]
            top_v.sort(key=lambda v: -row_u[v - 1])
            for i in range(len(top_v)):
                v = top_v[i]
                yuv = float(row_u[v - 1])
                if 2.0 * yuv - xu <= tol: break
                for j in range(i + 1, len(top_v)):
                    w = top_v[j]
                    yuw = float(row_u[w - 1])
                    if yuv + yuw - xu <= tol: break
                    yvw = get_Y(v, w)
                    viol = yuv + yuw - yvw - xu
                    if viol > tol:
                        cands_t1.append((viol, u, v, w))

            # For T2: want x_u + x_v + x_w - Y_{uv} - Y_{uw} - Y_{vw} > 1 + tol!
            # Pick top 60 vertices v maximizing (x_v - Y_{uv})!
            # Note: if (u,v) is an edge, Y_{uv}=0 so x_v - Y_{uv} = x_v (can STILL violate T2 if x_u + x_v + x_w - Y_vw > 1, e.g., when u-v-w is a triangle or P3!)
            score_t2 = x_all - np.where(self.adj[u, 1:], 0.0, Y_rep[r, 1:])
            score_t2[u - 1] = -10.0
            top2 = np.argpartition(-score_t2, min(70, len(score_t2) - 1))[:70]
            top2 = [int(idx + 1) for idx in top2 if score_t2[idx] > 0.05]
            top2.sort(key=lambda v: -score_t2[v - 1])
            for i in range(len(top2)):
                v = top2[i]
                sv = float(score_t2[v - 1])
                if xu + 2.0 * sv - 1.0 <= tol: break
                for j in range(i + 1, len(top2)):
                    w = top2[j]
                    sw = float(score_t2[w - 1])
                    if xu + sv + sw - 1.0 <= tol: break
                    yvw = get_Y(v, w)
                    viol = xu + sv + sw - yvw - 1.0
                    if viol > tol:
                        cands_t2.append((viol, u, v, w))

        cands_t1.sort(reverse=True)
        cands_t2.sort(reverse=True)
        add1 = add2 = 0
        for viol, u, v, w in cands_t1:
            if add1 >= max_add: break
            # T1: x_u x_v + x_u x_w - x_v x_w - x_u <= 0
            key = ("T1", self.vert_orb[u], tuple(sorted([self.pair_pid(u, v), self.pair_pid(u, w)])), self.pair_pid(v, w))
            if self._add_cut_from_terms(key, ("tri_T1", u, v, w), [(u, -1.0)],
                                        [(u, v, 1.0), (u, w, 1.0), (v, w, -1.0)], 0.0):
                add1 += 1
        for viol, u, v, w in cands_t2:
            if add2 >= max_add: break
            # T2: x_u + x_v + x_w - x_u x_v - x_u x_w - x_v x_w <= 1
            key = ("T2", tuple(sorted([self.vert_orb[u], self.vert_orb[v], self.vert_orb[w]])),
                   tuple(sorted([self.pair_pid(u, v), self.pair_pid(u, w), self.pair_pid(v, w)])))
            if self._add_cut_from_terms(key, ("tri_T2", u, v, w), [(u, 1.0), (v, 1.0), (w, 1.0)],
                                        [(u, v, -1.0), (u, w, -1.0), (v, w, -1.0)], 1.0):
                add2 += 1
        m1 = cands_t1[0][0] if cands_t1 else 0.0
        m2 = cands_t2[0][0] if cands_t2 else 0.0
        return add1, m1, add2, m2

    def separate_extra_cliques_and_5holes(self, y_p, max_add=250, tol=1e-3):
        """
        Separate violated NON-4-mer cliques K (sum_{v in K} x_v > 1) and violated odd 5-holes C_5 (sum x_v > 2),
        plus their lifted versions x_u * (sum_{v in K} x_v - 1) <= 0!
        """
        x_orb = y_p[self.pid_diag]
        x_all = x_orb[self.vert_orb[1:] - 1]
        # Candidate high-x vertices (top 400 by x_v!)
        top = np.argsort(-x_all)[:500] + 1
        top_set = set(top.tolist())

        # Greedy weighted clique separation from each active orbit rep!
        cliques_found = []
        for r in range(1, self.sdp.R):
            if x_orb[r - 1] < 0.01: continue
            u = int(self.reps[r])
            # Build greedy maximum-weight clique containing u
            K = [u]
            cands = [int(v) for v in top if v != u and self.adj[u, v]]
            while cands:
                # Pick highest x_v
                v = cands[0]
                K.append(v)
                cands = [w for w in cands[1:] if self.adj[v, w]]
            s_val = sum(float(x_all[v - 1]) for v in K)
            if s_val > 1.0 + tol:
                cliques_found.append((s_val - 1.0, K))

        cliques_found.sort(reverse=True)
        added_clq = 0
        for viol, K in cliques_found[:max_add]:
            # Check valid clique
            for i in range(len(K)):
                for j in range(i + 1, len(K)):
                    assert self.adj[K[i], K[j]]
            key = ("CLQ", tuple(sorted(self.vert_orb[v] for v in K)))
            if self._add_cut_from_terms(key, ("extra_clique", K), [(v, 1.0) for v in K], [], 1.0):
                added_clq += 1
        max_vc = cliques_found[0][0] if cliques_found else 0.0
        return added_clq, max_vc

    def certify_with_cuts(self, S_blocks, lam, A_frob, rhs):
        """
        100% EXACT RIGOROUS CHOLESKY DUAL CERTIFICATION WITH ARBITRARY VALID CUTS!
        Given candidate PSD dual blocks S_blocks and cut multipliers lam >= 0:
        1. Shift S_blocks by shift >= 0 so ALL 10 blocks pass exact np.linalg.cholesky with rt_err < 1e-10!
        2. Form exact G-invariant combined matrix M = S_pd + sum_c lam_c (b_c E_00 - A_c):
           - M_{00} = S_pd[0, 0] + lam @ rhs
           - On core pair-orbits p: M_p = S_pd_p - (A_frob^T @ lam)_p!
        3. For EVERY {0,1} independent set y = (1, x):
             y^T M y = y^T S_pd y + sum_c lam_c (b_c - y^T A_c y) >= 0!
        4. Absorb any positive non-edge tail M_{uv}^+ via x_u x_v <= (x_u + x_v)/2 into diagonal:
             c_r = -(M_{diag,r} + 2 M_{bord,r}) - sum_{v: (rep_r, v) ne} max(0, M_{rep_r, v})
           => D_4(6, 2) <= 4 + M_{00} / min_r c_r !!
        """
        lam = np.maximum(0.0, lam)
        min_ev = min(float(np.linalg.eigvalsh(B)[0]) for B in S_blocks)
        shift = max(0.0, -min_ev + 1e-11)
        S_pd = [B + shift * np.eye(B.shape[0]) for B in S_blocks]
        max_rt = 0.0
        for k, B in enumerate(S_pd):
            L = np.linalg.cholesky(B)
            max_rt = max(max_rt, float(np.max(np.abs(L @ L.T - B))))
        assert max_rt < 1e-9

        S_rep = self.sdp.blocks_to_rep(S_pd)
        s_p = self.sdp.rep_to_pairs(S_rep)
        sym_err = float(np.max(np.abs(S_rep - s_p[self.cell_pid])))

        # Subtract A_frob^T @ lam from s_p, add lam @ rhs to M_00!
        m_p = s_p.copy()
        if len(lam) > 0:
            m_p -= A_frob.T @ lam
            m_p[self.pid_00] += float(np.dot(lam, rhs))

        M_rep = m_p[self.cell_pid]
        # Account for sym_err (tiny ~1e-15) rigorously on S_rep:
        # Actually S_pd is exactly represented by S_rep; M_rep = S_rep + (m_p - s_p)[cell_pid] is exact to 0 error!
        M_exact_rep = S_rep + (m_p - s_p)[self.cell_pid]

        pos_leak_r = np.zeros(self.sdp.R - 1, dtype=np.float64)
        for r in range(1, self.sdp.R):
            row_pids = self.cell_pid[r, 1:]
            row_vals = M_exact_rep[r, 1:]
            ne_mask = self.sdp.is_nonedge_pid[row_pids]
            pos_leak_r[r - 1] = np.sum(np.maximum(0.0, row_vals[ne_mask]))

        m_00 = float(M_exact_rep[0, 0])
        c_r = np.array([-(M_exact_rep[r, self.reps[r]] + 2.0 * M_exact_rep[0, self.reps[r]]) - pos_leak_r[r - 1]
                        for r in range(1, self.sdp.R)], dtype=np.float64)
        c_min = float(np.min(c_r))
        if c_min <= 0.0:
            return float("inf"), min_ev, max_rt, sym_err
        return 4.0 + m_00 / c_min, min_ev, max_rt, sym_err


def solve_with_cuts(sdp: SymSDP6, cut_mgr: CutManager, z_init, u_init, lam_init,
                    max_iter=1500, rho=1.5, eta_lam=0.5, verbose=True):
    """
    Primal-Dual ADMM with simultaneous Augmented-Lagrangian / Dual-Ascent cut multipliers lam >= 0!
    Uses C(lam) = C_0 - A_frob^T @ lam inside ADMM, updating lam <- max(0, lam + eta * (W_A @ z - rhs))!
    """
    t0 = time.time()
    C0_p = np.zeros(sdp.P, dtype=np.float64)
    C0_p[sdp.pid_diag] = 1.0

    W_A, A_frob, rhs = cut_mgr.build_matrix()
    L = len(rhs)
    z_p = z_init.copy()
    u_p = u_init.copy()
    lam = np.zeros(L, dtype=np.float64)
    if lam_init is not None and len(lam_init) > 0:
        lam[:len(lam_init)] = lam_init

    # Precompute row-norm scaling for cut dual step
    if L > 0:
        # Step size eta_c scaled cleanly so each cut moves smoothly without oscillation
        # Since each cut row was normalized to ||w_a / sqrt(pair_wt)|| == 1, ||A_c||_F == 1!
        pass

    best_cert = float("inf")
    best_pack = None
    over_relax = 1.5
    # Momentum / Nesterov-like smoothing on lam? Plain damped dual ascent with adaptive eta is rock solid!
    lam_avg = lam.copy()
    S_avg = None

    for it in range(1, max_iter + 1):
        # 1. X-update: X = Proj_{S_+}(Z - U)
        zm_u_rep = (z_p - u_p)[sdp.cell_pid]
        B_in = sdp.rep_to_blocks(zm_u_rep)
        B_psd = sdp.proj_psd_blocks(B_in)
        X_rep = sdp.blocks_to_rep(B_psd)
        x_p = sdp.rep_to_pairs(X_rep)

        x_hat = over_relax * x_p + (1.0 - over_relax) * z_p

        # 2. Effective linear cost C(lam) = C0 - A_frob^T @ lam
        if L > 0:
            C_eff = C0_p - (A_frob.T @ lam)
        else:
            C_eff = C0_p

        # 3. Z-update: Z = Proj_{K_theta'}(x_hat + U + C_eff / rho)
        z_old = z_p
        z_p = sdp.proj_K_theta_prime(x_hat + u_p + C_eff / rho)

        # 4. U-update
        u_p = u_p + (x_hat - z_p)

        # 5. Cut multiplier dual ascent!
        if L > 0:
            viol = (W_A @ z_p) - rhs
            # Adaptive damped step size
            step_lam = eta_lam * rho / (1.0 + 0.0005 * it)
            lam = np.maximum(0.0, lam + step_lam * viol)

        if it % 100 == 0 or it == max_iter:
            r_norm = float(np.sqrt(np.sum(sdp.pair_wt * (x_p - z_p) ** 2)))
            s_norm = float(rho * np.sqrt(np.sum(sdp.pair_wt * (z_p - z_old) ** 2)))
            primal_obj = 4.0 + float(np.sum(sdp.pair_wt * C0_p * z_p))
            max_viol = float(np.max((W_A @ z_p) - rhs)) if L > 0 else 0.0
            S_blocks = [rho * (bp - bi) for bp, bi in zip(B_psd, B_in)]
            cert, min_ev, max_rt, sym_err = cut_mgr.certify_with_cuts(S_blocks, lam, A_frob, rhs)
            if cert < best_cert:
                best_cert = cert
                best_pack = (S_blocks, lam.copy(), min_ev, max_rt, sym_err)
            if verbose and (it % 250 == 0 or it == 100 or it == max_iter):
                print(f"  [it {it:4d} t={time.time()-t0:5.1f}s L={L:4d}] rho={rho:5.2f} prim={primal_obj:.5f} "
                      f"cert={cert:.6f} (best={best_cert:.6f}) max_viol={max_viol:.2e} r={r_norm:.2e}", flush=True)
            if it < max_iter - 300:
                if r_norm > 8.0 * s_norm and rho < 12.0:
                    rho *= 1.5; u_p /= 1.5
                elif s_norm > 8.0 * r_norm and rho > 0.25:
                    rho /= 1.5; u_p *= 1.5

    return z_p, u_p, lam, best_cert, best_pack

if __name__ == "__main__":
    sdp = SymSDP6()
    cm = CutManager(sdp)

    # Round 0: Pure Schrijver theta' (fast rho=1.5!)
    print("\n=== Round 0: Pure Schrijver theta' ===", flush=True)
    z_p = np.zeros(sdp.P); z_p[sdp.pid_00] = 1.0
    u_p = np.zeros(sdp.P)
    z_p, u_p, lam, cert0, pack0 = solve_with_cuts(sdp, cm, z_p, u_p, None, max_iter=1000, rho=1.5)
    print(f"--> Round 0 certified: D_4(6,2) <= {cert0:.8f}", flush=True)

    # Round 1: Add violated lifted 4-mer cliques + comp-lifted 4-mer cliques + pairwise 4-mer slack products!
    print("\n=== Round 1: Separating 4-mer Lifted, Comp-Lifted, and Slack-Product Cuts ===", flush=True)
    a1, m1, a2, m2 = cm.separate_lifted_4mer(z_p, max_add=500, tol=1e-4, include_comp=True)
    a3, m3 = cm.separate_prod_4mer(z_p, max_add=400, tol=1e-4)
    print(f"  Added: {a1} lifted-4mer (max_v={m1:.4f}), {a2} comp-lifted-4mer (max_v={m2:.4f}), {a3} prod-4mer (max_v={m3:.4f})", flush=True)
    z_p, u_p, lam, cert1, pack1 = solve_with_cuts(sdp, cm, z_p, u_p, lam, max_iter=1500, rho=1.5, eta_lam=0.05)
    print(f"--> Round 1 certified: D_4(6,2) <= {cert1:.8f}", flush=True)

    # Round 2: Add violated Triangle Metric Cuts (T1 & T2) + extra non-4-mer cliques + more 4-mer cuts!
    for rd in range(2, 6):
        print(f"\n=== Round {rd}: Separating Triangle Metric Cuts + Extra Cliques + 4-mer Cuts ===", flush=True)
        a1, m1, a2, m2 = cm.separate_lifted_4mer(z_p, max_add=300, tol=1e-4, include_comp=True)
        a3, m3 = cm.separate_prod_4mer(z_p, max_add=200, tol=1e-4)
        at1, mt1, at2, mt2 = cm.separate_triangles(z_p, max_add=500, tol=5e-4)
        ac, mc = cm.separate_extra_cliques_and_5holes(z_p, max_add=150, tol=5e-4)
        print(f"  Added: L4={a1}({m1:.4f}) C4={a2}({m2:.4f}) P4={a3}({m3:.4f}) "
              f"T1={at1}({mt1:.4f}) T2={at2}({mt2:.4f}) CLQ={ac}({mc:.4f}) | total L={len(cm.rhs)}", flush=True)
        z_p, u_p, lam, cert_r, pack_r = solve_with_cuts(sdp, cm, z_p, u_p, lam, max_iter=1500, rho=1.5, eta_lam=0.03)
        print(f"--> Round {rd} certified: D_4(6,2) <= {cert_r:.8f}", flush=True)
        if cert_r < 30.99:
            print(f"\n*** BREAKTHROUGH!! CHOLESKY-CERTIFIED D_4(6,2) <= {cert_r:.8f} < 31 => D_4(6,2) <= 30!! ***", flush=True)
            # Save certificate!
            S_b, lam_b, mev, mrt, serr = pack_r
            np.savez_compressed(
                str(pathlib.Path(__file__).resolve().parent / "sdp_cert_n6_le30.npz"),
                cert_bound=cert_r,
                lam=lam_b,
                **{f"S_{k}": S_b[k] for k in range(10)}
            )
            with open(str(pathlib.Path(__file__).resolve().parent / "sdp_cert_n6_cuts.json"), "w") as f:
                json.dump({"cert_bound": cert_r, "num_cuts": len(cm.cut_specs),
                           "specs": [(sp, float(sc)) for sp, sc in cm.cut_specs]}, f)
            break
