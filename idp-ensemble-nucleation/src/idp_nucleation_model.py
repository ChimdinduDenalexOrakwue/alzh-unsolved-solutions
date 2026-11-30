#!/usr/bin/env python3
"""
IDP-Boltzmann: Zero-Leakage Mechanistic Biophysical Predictor for
Intrinsically Disordered Protein Ensemble Compaction (R_g) and Amyloid Nucleation (Delta Delta G^dagger).

100% Published Pre-DMS Physical-Chemistry Scales (ZERO amyloid DMS fitting):
  1. Wimley & White (1996, Nat. Struct. Biol. 3:842) — water->POPC interface (dG_wif) transfer free
     energies; Wimley, Creamer & White (1996, Biochemistry 35:5109) & White & Wimley (1999, Annu. Rev.
     Biophys. Biomol. Struct. 28:319) — water->octanol (dG_woct) whole-residue transfer free energies
     in kcal/mol (measured on synthetic Ac-WL-X-LL pentapeptides; White Lab UC Irvine primary tables).
  2. Kyte & Doolittle (1982, J. Mol. Biol. 157:105) — hydropathy index (water-vapor + interior burial).
  3. Chou & Fasman (1978, Adv. Enzymol. 47:45) — globular-PDB statistical P_beta, P_alpha propensities.
  4. Pace & Scholtz (1998, Biophys. J. 75:422) — experimental alpha-helix propensity (kcal/mol; Ala=0, Pro=3.16).
  5. Tesei & Lindorff-Larsen (2023, Open Res. Europe 2:94) — CALVADOS-2 coarse-grained IDP force field
     parameters (lambda, sigma, MW, q) parameterized strictly on monomeric IDP SAXS/NMR Rg & PREs.
"""

import math
import numpy as np

RT_KCAL = 0.5921868  # R * 298 K in kcal/mol (8.3145 * 298 / 4184)
AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i for i, a in enumerate(AA20)}

# Wimley, Creamer & White (1996, Biochemistry 35:5109; White Lab UC Irvine) water -> octanol (kcal/mol, pH 7.4)
WW_OCT = {
    'A':  0.50, 'R':  1.81, 'N':  0.85, 'D':  3.64, 'C': -0.02,
    'Q':  0.77, 'E':  3.63, 'G':  1.15, 'H':  0.11, 'I': -1.12,
    'L': -1.25, 'K':  2.80, 'M': -0.67, 'F': -1.71, 'P':  0.14,
    'S':  0.46, 'T':  0.25, 'W': -2.09, 'Y': -0.71, 'V': -0.46,
}

# Wimley & White (1996, Nat. Struct. Biol. 3:842; White Lab UC Irvine) water -> POPC interface (kcal/mol, pH 7.4)
WW_IF = {
    'A':  0.17, 'R':  0.81, 'N':  0.42, 'D':  1.23, 'C': -0.24,
    'Q':  0.58, 'E':  2.02, 'G':  0.01, 'H':  0.17, 'I': -0.31,
    'L': -0.56, 'K':  0.99, 'M': -0.23, 'F': -1.13, 'P':  0.45,
    'S':  0.13, 'T':  0.14, 'W': -1.85, 'Y': -0.94, 'V':  0.07,
}

# Pace & Scholtz (1998) experimental alpha-helix propensity (kcal/mol relative to Ala=0)
PACE_HELIX = {
    'A': 0.00, 'R': 0.21, 'N': 0.65, 'D': 0.69, 'C': 0.68,
    'Q': 0.39, 'E': 0.40, 'G': 1.00, 'H': 0.61, 'I': 0.41,
    'L': 0.21, 'K': 0.26, 'M': 0.24, 'F': 0.54, 'P': 3.16,
    'S': 0.50, 'T': 0.66, 'W': 0.49, 'Y': 0.53, 'V': 0.61,
}

# Chou & Fasman (1978) conformational parameters
CF_BETA = {
    'A': 0.83, 'R': 0.93, 'N': 0.89, 'D': 0.54, 'C': 1.19,
    'Q': 1.10, 'E': 0.37, 'G': 0.75, 'H': 0.87, 'I': 1.60,
    'L': 1.30, 'K': 0.74, 'M': 1.05, 'F': 1.38, 'P': 0.55,
    'S': 0.75, 'T': 1.19, 'W': 1.37, 'Y': 1.47, 'V': 1.70,
}
CF_ALPHA = {
    'A': 1.42, 'R': 0.98, 'N': 0.67, 'D': 1.01, 'C': 0.70,
    'Q': 1.11, 'E': 1.51, 'G': 0.57, 'H': 1.00, 'I': 1.08,
    'L': 1.21, 'K': 1.14, 'M': 1.45, 'F': 1.13, 'P': 0.57,
    'S': 0.77, 'T': 0.83, 'W': 1.08, 'Y': 0.69, 'V': 1.06,
}

# Kyte & Doolittle (1982) hydropathy index
KD_HYDRO = {
    'A':  1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C':  2.5,
    'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I':  4.5,
    'L':  3.8, 'K': -3.9, 'M':  1.9, 'F':  2.8, 'P': -1.6,
    'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V':  4.2,
}

# CALVADOS-2 stickiness & charge at pH 7.4 (Tesei & Lindorff-Larsen 2023)
CALVADOS_LAM = {
    'R': 0.730762476752, 'D': 0.041604048061, 'N': 0.425585900979,
    'E': 0.000693546096, 'K': 0.179021173899, 'H': 0.466366729056,
    'Q': 0.393431855106, 'S': 0.462541681161, 'C': 0.561543509914,
    'G': 0.705884373367, 'T': 0.371316297627, 'A': 0.274329796904,
    'M': 0.530848113434, 'Y': 0.977461144934, 'V': 0.208376960817,
    'W': 0.989376474037, 'L': 0.644000500778, 'I': 0.542362361067,
    'P': 0.359312657636, 'F': 0.867235898206,
}
CALVADOS_Q = {aa: 0.0 for aa in AA20}
CALVADOS_Q.update({'R': 1.0, 'K': 1.0, 'D': -1.0, 'E': -1.0, 'H': 1.0 / (1.0 + 10.0**(7.4 - 6.0))})

def _vec(d):
    return np.array([d[a] for a in AA20], dtype=np.float64)

ARR_WW_OCT = _vec(WW_OCT)
ARR_WW_SC = ARR_WW_OCT - WW_OCT['G']         # Backbone-referenced side-chain octanol transfer (Gly = 0.00)
ARR_WW_IF = _vec(WW_IF)
ARR_KD_KCAL = -0.5 * _vec(KD_HYDRO)          # Dry-core hydropathy in ~kcal/mol (negative = hydrophobic)
ARR_IS_PRO = np.array([1.0 if a == 'P' else 0.0 for a in AA20], dtype=np.float64)
ARR_Q = _vec(CALVADOS_Q)
ARR_ABS_Q = np.abs(ARR_Q)
ARR_LAM = _vec(CALVADOS_LAM)

# Conformational free energies in kcal/mol (Pace & Scholtz Proline H-bond break = 3.16 kcal/mol)
ARR_DG_BETA = -RT_KCAL * np.log(_vec(CF_BETA)) + 3.16 * ARR_IS_PRO
ARR_DG_BA = -RT_KCAL * np.log(_vec(CF_BETA) / _vec(CF_ALPHA)) + 3.16 * ARR_IS_PRO
ARR_DG_HELIX_ABS = _vec(PACE_HELIX) - 0.40   # Zimm-Bragg poly-Ala backbone H-bond stabilization (-0.40 kcal/mol)

# Exact Debye-Huckel in-register parallel cross-beta stacking repulsion (d_beta = 0.48 nm, 2 axial neighbors)
# lB = 0.7155 nm, kappa = 1.274 nm^-1 at 298 K, 0.15 M NaCl
U_STACK_KCAL = 2.0 * 0.7155 * RT_KCAL / 0.48 * math.exp(-1.274 * 0.48)  # 0.958 kcal/mol

# Gouy-Chapman anionic membrane electrostatic stabilization per unit basic charge (-25 mV surface potential)
G_MEM_ANIONIC_KCAL = -0.58  # kcal/mol per +1 charge


def softplus(x):
    return np.where(x > 30.0, x, np.log1p(np.exp(np.clip(x, -50.0, 30.0))))


def seq_to_idx(seq):
    return np.array([AA_TO_IDX[c] for c in seq], dtype=np.int32)


def compute_polymer_descriptors(seq, pH=7.4):
    """Analytical IDP polymer scaling descriptors (Sawle-Ghosh SCD, Zheng SHD, FCR, NCPR, mean_lambda)."""
    idx = seq_to_idx(seq)
    L = len(idx)
    q = ARR_Q[idx].copy()
    q_his = 1.0 / (1.0 + 10.0**(pH - 6.0))
    for i, ch in enumerate(seq):
        if ch == 'H':
            q[i] = q_his
    q[0] += 1.0
    q[-1] -= 1.0
    lam = ARR_LAM[idx]
    ii, jj = np.triu_indices(L, k=1)
    sep = (jj - ii).astype(np.float64)
    scd = float(np.sum(q[ii] * q[jj] * np.sqrt(sep)) / L)
    shd = float(np.sum((lam[ii] + lam[jj]) * (sep ** -1.0)) / L)
    fcr = float(np.mean(np.abs(ARR_Q[idx])))
    ncpr = float(np.mean(ARR_Q[idx]))
    mean_lam = float(np.mean(lam))
    return {"L": L, "SCD": scd, "SHD": shd, "FCR": fcr, "NCPR": ncpr, "mean_lam": mean_lam}


class IDPBiophysicsPredictor:
    """
    Zero-parameter statistical-mechanical model computing competing self-assembly macrostate
    free energies (kcal/mol) for any disordered polypeptide sequence:
      1. Phi_dry_beta:  Dry aliphatic cross-beta steric zipper (KD82 + CF(beta/alpha) + Pro + stacking, k=13)
      2. Phi_int_beta:  Interfacial/aromatic cross-beta & condensate (WW_OCT - RT + CF_beta + Pro + stacking, k=13)
      3. Phi_mix_beta:  Combined dry/interfacial cross-beta (0.5*(KD82 + WW_SC) + CF_beta + Pro + stacking, k=13)
      4. Phi_amph_alpha: Amphipathic membrane-interface alpha-helix (WW_IF + Pace-Scholtz - 0.5*mu_H(100) - 0.58*q, k=11)
      5. -G_core_elec:  Core-coupled Debye-screened electrostatic barrier (l_s = 15 residues ~ 2 lambda_D)
    All window energies are boundary-normalized per residue (1/|W(i)|) to remove N/C-terminal truncation bias.
    """

    def __init__(self, k_b=13, k_a=11, hb_offset=RT_KCAL, l_s=15.0, T_macro=RT_KCAL,
                 stack_mult=1.5, beta_mode="sqrt_k", gate_cg=True):
        self.k_b = k_b
        self.k_a = k_a
        self.hb_offset = hb_offset
        self.l_s = l_s
        self.T_macro = T_macro
        self.stack_mult = stack_mult
        self.beta_mode = beta_mode
        self.gate_cg = gate_cg

        self.g_dry_b = ARR_KD_KCAL + ARR_DG_BA + stack_mult * U_STACK_KCAL * (ARR_Q ** 2)
        self.g_int_b = (ARR_WW_OCT - hb_offset) + ARR_DG_BETA + stack_mult * U_STACK_KCAL * (ARR_Q ** 2)
        self.g_mix_b = 0.5 * (ARR_KD_KCAL + ARR_WW_SC) + ARR_DG_BETA + stack_mult * U_STACK_KCAL * (ARR_Q ** 2)
        self.g_hel_a = ARR_WW_IF + ARR_DG_HELIX_ABS

    def _precompute_geometry(self, L):
        k_b, k_a = self.k_b, self.k_a
        lo_b = np.maximum(0, np.arange(L) - k_b + 1)
        hi_b = np.minimum(L - k_b, np.arange(L))
        cnt_b = (hi_b - lo_b + 1).astype(np.float64)

        lo_a = np.maximum(0, np.arange(L) - k_a + 1)
        hi_a = np.minimum(L - k_a, np.arange(L))
        cnt_a = (hi_a - lo_a + 1).astype(np.float64)

        angles = np.arange(L, dtype=np.float64) * (100.0 * math.pi / 180.0)
        if self.beta_mode == "k":
            b_b, b_a = float(k_b) / RT_KCAL, float(k_a) / RT_KCAL
        elif self.beta_mode == "1":
            b_b, b_a = 1.0 / RT_KCAL, 1.0 / RT_KCAL
        else:
            b_b, b_a = math.sqrt(k_b) / RT_KCAL, math.sqrt(k_a) / RT_KCAL
        return {
            "L": L,
            "lo_b": lo_b, "hi_b": hi_b, "cnt_b": cnt_b,
            "lo_a": lo_a, "hi_a": hi_a, "cnt_a": cnt_a,
            "cos_a": np.cos(angles), "sin_a": np.sin(angles),
            "a_exp": math.exp(-1.0 / self.l_s),
            "b_b": b_b,
            "b_a": b_a,
        }

    def eval_sequence_idx(self, idx, geom=None):
        L = len(idx)
        if geom is None:
            geom = self._precompute_geometry(L)
        k_b, k_a = self.k_b, self.k_a
        lo_b, hi_b, cnt_b = geom["lo_b"], geom["hi_b"], geom["cnt_b"]
        lo_a, hi_a, cnt_a = geom["lo_a"], geom["hi_a"], geom["cnt_a"]
        b_b, b_a, a_exp = geom["b_b"], geom["b_a"], geom["a_exp"]

        q = ARR_Q[idx]
        aq = ARR_ABS_Q[idx]
        cs_q = np.concatenate(([0.0], np.cumsum(q)))
        cs_aq = np.concatenate(([0.0], np.cumsum(aq)))

        # O(L) exact 1D Debye-screened local charge Q_scr[i] = sum_j q_j exp(-|i-j|/l_s)
        qf = np.empty(L, dtype=np.float64)
        qb = np.empty(L, dtype=np.float64)
        qf[0] = q[0]
        for i in range(1, L):
            qf[i] = q[i] + a_exp * qf[i - 1]
        qb[L - 1] = q[L - 1]
        for i in range(L - 2, -1, -1):
            qb[i] = q[i] + a_exp * qb[i + 1]
        Q_scr = qf + qb - q

        wqb = cs_q[k_b:] - cs_q[:-k_b]
        waqb = cs_aq[k_b:] - cs_aq[:-k_b]
        q_pen_b = 0.5 * U_STACK_KCAL * (wqb ** 2) + 0.5 * U_STACK_KCAL * waqb

        def _beta_phi(g_arr):
            cs = np.concatenate(([0.0], np.cumsum(g_arr[idx])))
            w = (cs[k_b:] - cs[:-k_b]) + q_pen_b
            csw = np.concatenate(([0.0], np.cumsum(w)))
            g_res = (csw[hi_b + 1] - csw[lo_b]) / (cnt_b * k_b)
            return float(np.sum(softplus(-b_b * g_res)) / b_b), g_res

        phi_dry, gd = _beta_phi(self.g_dry_b)
        phi_int, gi = _beta_phi(self.g_int_b)
        phi_mix, gm = _beta_phi(self.g_mix_b)

        # Amphipathic membrane-interface alpha-helix (k_a = 11, Eisenberg 100 deg + Gouy-Chapman)
        cs_h = np.concatenate(([0.0], np.cumsum(self.g_hel_a[idx])))
        hv = -ARR_WW_SC[idx]
        cs_hx = np.concatenate(([0.0], np.cumsum(hv * geom["cos_a"])))
        cs_hy = np.concatenate(([0.0], np.cumsum(hv * geom["sin_a"])))
        mu_H = np.sqrt((cs_hx[k_a:] - cs_hx[:-k_a]) ** 2 + (cs_hy[k_a:] - cs_hy[:-k_a]) ** 2)
        wqa = cs_q[k_a:] - cs_q[:-k_a]
        w_a = (cs_h[k_a:] - cs_h[:-k_a]) - 0.5 * mu_H + G_MEM_ANIONIC_KCAL * wqa
        cswa = np.concatenate(([0.0], np.cumsum(w_a)))
        ga = (cswa[hi_a + 1] - cswa[lo_a]) / (cnt_a * k_a)
        phi_amph = float(np.sum(softplus(-b_a * ga)) / b_a)

        # Core-coupled Debye-screened electrostatic barrier (kcal/mol)
        p_core = 1.0 / (1.0 + np.exp(np.clip(b_b * np.minimum(gd, gi), -40.0, 40.0)))
        g_celec = float(np.sum(p_core * (Q_scr ** 2)) / (np.sum(p_core) + 1.0)) * RT_KCAL

        return np.array([phi_dry, phi_int, phi_mix, phi_amph, -g_celec], dtype=np.float64)

    def eval_sequence(self, seq):
        return self.eval_sequence_idx(seq_to_idx(seq))

    def score_variants(self, wt_seq, mut_specs, calvados_fep=None):
        """
        Compute pure zero-shot predictions & component energies for all variants of wt_seq.
        ZERO DMS labels are passed to or used by this function.
        """
        wt_idx = seq_to_idx(wt_seq)
        geom = self._precompute_geometry(len(wt_idx))
        wt_v = self.eval_sequence_idx(wt_idx, geom)
        M = np.empty((len(mut_specs), 5), dtype=np.float64)
        arr = wt_idx.copy()
        for i, subs in enumerate(mut_specs):
            for p, ch in subs:
                arr[p] = AA_TO_IDX[ch]
            M[i] = self.eval_sequence_idx(arr, geom)
            for p, _ in subs:
                arr[p] = wt_idx[p]

        T = self.T_macro
        # Exact WT 3-macrostate Boltzmann probabilities (strictly from WT sequence alone)
        wt3 = np.array([wt_v[0], wt_v[1], wt_v[3]])
        w3 = np.exp((wt3 - np.max(wt3)) / T)
        w3 /= np.sum(w3)
        p_beta_wt = float(w3[0] + w3[1])

        def lse2(a, b):
            mx = np.maximum(a, b)
            return mx + T * np.log(np.exp((a - mx) / T) + np.exp((b - mx) / T))

        def lse3(a, b, c):
            mx = np.maximum(a, np.maximum(b, c))
            return mx + T * np.log(np.exp((a - mx) / T) + np.exp((b - mx) / T) + np.exp((c - mx) / T))

        dM = M - wt_v[None, :]

        # Tier 1: Pure Zero-Shot Additive (NO macrostate switching)
        pred_additive = dM[:, 2] + dM[:, 3] + dM[:, 4]
        # Tier 2: Pure Zero-Shot 2-Macrostate Boltzmann (cross-beta vs amphipathic-alpha at T=RT)
        pred_2macro = (lse2(M[:, 2], M[:, 3]) - lse2(wt_v[2], wt_v[3])) + dM[:, 4]
        # Tier 3a: Pure Zero-Shot 3-Macrostate Boltzmann (dry-beta vs int-beta vs amph-alpha at T=RT, sequence-only)
        dF_3macro = lse3(M[:, 0], M[:, 1], M[:, 3]) - lse3(wt_v[0], wt_v[1], wt_v[3])
        pred_3macro_seq = dF_3macro + dM[:, 4]

        # Tier 3b: Full IDP-Boltzmann-3Macro+CG (adds P_beta-gated or ungated 3D CALVADOS-2 monomer compaction -dF_mono)
        if calvados_fep is not None:
            cg_gate = p_beta_wt if self.gate_cg else 1.0
            cg_dF_kcal = cg_gate * (-calvados_fep["dF_mono"] / 4.184)
            cg_dRg_term = cg_gate * (-calvados_fep["dRg_reweight"] * 5.0)
            pred_3macro_cg = pred_3macro_seq + cg_dF_kcal
        else:
            cg_dF_kcal = np.zeros(len(mut_specs), dtype=np.float64)
            cg_dRg_term = np.zeros(len(mut_specs), dtype=np.float64)
            pred_3macro_cg = pred_3macro_seq.copy()

        return {
            "wt_macrostates": {
                "phi_dry_beta": float(wt_v[0]),
                "phi_int_beta": float(wt_v[1]),
                "phi_mix_beta": float(wt_v[2]),
                "phi_amph_alpha": float(wt_v[3]),
                "neg_g_core_elec": float(wt_v[4]),
                "P_dry_wt": float(w3[0]),
                "P_int_wt": float(w3[1]),
                "P_amph_wt": float(w3[2]),
                "P_beta_wt": p_beta_wt,
            },
            "pred_additive": pred_additive,
            "pred_2macro": pred_2macro,
            "pred_3macro_seq": pred_3macro_seq,
            "pred_3macro_cg": pred_3macro_cg,
            "dF_3macro": dF_3macro,
            "dNeg_core_elec": dM[:, 4],
            "dPhi_dry_beta": dM[:, 0],
            "dPhi_int_beta": dM[:, 1],
            "dPhi_mix_beta": dM[:, 2],
            "dPhi_amph_alpha": dM[:, 3],
            "cg_dF_kcal": cg_dF_kcal,
            "cg_dRg_term": cg_dRg_term,
        }
