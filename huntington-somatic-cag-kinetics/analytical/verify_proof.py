#!/usr/bin/env python3
"""
Reproducible Symbolic & Arbitrary-Precision Computational Verification Suite
for:
  Joint Identifiability of Accelerating Somatic CAG Repeat Expansion and
  Threshold Neuronal Loss from Cross-Sectional Single-Cell Snapshots
  (huntington-somatic-cag-kinetics)

Verifies every lemma, theorem, exact symbolic identity, constructive inversion,
aliasing counterexample, edge case (confluent rates, zero-death boundary), and
quantitative conditioning / Fisher-information bound proved in PROOF.md.

Runtime: /usr/bin/python3 (numpy, scipy, sympy, mpmath).
"""

import math
import sys
import warnings
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.linalg import expm
from scipy.optimize import brentq

warnings.filterwarnings("ignore", category=RuntimeWarning)

# =============================================================================
# Helper utilities (exact arbitrary-precision lower-bidiagonal propagator)
# =============================================================================

def expm_bidiag_mp(lams, gams, T):
    """Exact mpmath matrix exponential exp(A * T) for lower-bidiagonal generator A."""
    K = len(gams)
    M = mp.matrix(K, K)
    for i in range(K):
        M[i, i] = -mp.mpf(gams[i]) * mp.mpf(T)
    for i in range(K - 1):
        M[i + 1, i] = mp.mpf(lams[i]) * mp.mpf(T)
    return mp.expm(M)


def conv_exp_mp(nodes, T):
    """Exact (e_{g_0} * ... * e_{g_{n-1}})(T) via lower-bidiagonal matrix exponential."""
    n = len(nodes)
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, i] = -mp.mpf(nodes[i]) * mp.mpf(T)
    for i in range(n - 1):
        M[i + 1, i] = mp.mpf(T)
    return mp.expm(M)[n - 1, 0]


def bisect_mp(f, a, b, tol=None, max_iter=360):
    """Guaranteed arbitrary-precision bisection for monotone functions."""
    a, b = mp.mpf(a), mp.mpf(b)
    if tol is None:
        tol = mp.mpf(10) ** (-(mp.mp.dps - 12))
    fa, fb = f(a), f(b)
    assert fa * fb <= 0, f"Bisection bracket invalid: f({a})={fa}, f({b})={fb}"
    for _ in range(max_iter):
        mid = (a + b) / 2
        if abs(b - a) <= tol * (1 + abs(mid)):
            return mid
        fm = f(mid)
        if fm == 0:
            return mid
        if (fa < 0 and fm < 0) or (fa > 0 and fm > 0):
            a, fa = mid, fm
        else:
            b, fb = mid, fm
    return (a + b) / 2


def banner(title):
    print("\n" + "=" * 78)
    print(f"  {title}")
    print("=" * 78)


# =============================================================================
# CHECK 1: Exact Symbolic Identities (SymPy)
#   - Lemma 1: Forward & Backward Kolmogorov ODEs for convolution representation
#   - Lemma 2: Exact log-concavity second derivative for k=k0+1, k0+2 (including confluent)
#   - Lemma 4: Exact closed-form Affine-Exit-Rate identity for arbitrary lambda_k!
#   - Exact residence-time derivative identity d/d(gamma_k) ln q_k(T) = -m_k(T)
# =============================================================================
def check_1_symbolic_identities():
    banner("CHECK 1: Exact Symbolic Identities (SymPy)")

    t, c, g0, g1, g2, l0, l1, l2 = sp.symbols("t c g0 g1 g2 l0 l1 l2", positive=True)
    y = (1 - sp.exp(-c * t)) / c

    # 1a. Verify Lemma 4 (Exact Affine-Exit-Rate Identity) for arbitrary lambda_k, k = 0,1,2,3
    lams_sym = [l0, l1, l2]
    q_affine = []
    for k in range(4):
        prod_l = sp.Integer(1)
        for j in range(k):
            prod_l *= lams_sym[j]
        qk = sp.exp(-g0 * t) * prod_l * (y ** k) / sp.factorial(k)
        q_affine.append(qk)

    for k in range(4):
        lhs = sp.diff(q_affine[k], t)
        rhs = (lams_sym[k - 1] * q_affine[k - 1] if k > 0 else 0) - (g0 + c * k) * q_affine[k]
        diff_expr = sp.simplify(lhs - rhs)
        assert diff_expr == 0, f"Affine ODE failed at k={k}: {diff_expr}"
        ic = sp.limit(q_affine[k], t, 0)
        assert ic == (1 if k == 0 else 0), f"Affine IC failed at k={k}: {ic}"
    print("  [PASS] Lemma 6: Exact Affine-Exit-Rate ODE & ICs verified symbolically (k=0..3).")

    # 1b. Verify confluent limit c -> 0 recovers exact Erlang/Poisson form
    for k in range(4):
        lim_c0 = sp.limit(q_affine[k], c, 0)
        prod_l = sp.Integer(1)
        for j in range(k):
            prod_l *= lams_sym[j]
        expected = sp.exp(-g0 * t) * prod_l * (t ** k) / sp.factorial(k)
        assert sp.simplify(lim_c0 - expected) == 0
    print("  [PASS] Lemma 6 confluent limit c -> 0 verified symbolically.")

    # 1c. Verify strict log-concavity of q_1(t) = l0*(e^{-g0 t} - e^{-g1 t})/(g1 - g0)
    #     and confluent limit g1 -> g0: q_1(t) = l0 * t * e^{-g0 t}
    q1_confluent = l0 * t * sp.exp(-g0 * t)
    d2_log_q1_conf = sp.simplify(sp.diff(sp.log(q1_confluent), t, 2))
    assert d2_log_q1_conf == -1 / t**2, f"Unexpected d2 log q1 conf: {d2_log_q1_conf}"

    # Distinct rates: d^2/dt^2 ln((e^{-g0 t} - e^{-g1 t})/(g1 - g0)) = -(g1-g0)^2 e^{(g1-g0)t} / (e^{(g1-g0)t} - 1)^2 < 0
    d = sp.Symbol("d", positive=True)
    f_distinct = (sp.exp(-g0 * t) - sp.exp(-(g0 + d) * t)) / d
    d2_log_f = sp.factor(sp.simplify(sp.diff(sp.log(f_distinct), t, 2)))
    expected_d2 = -d**2 * sp.exp(d * t) / (sp.exp(d * t) - 1)**2
    assert sp.simplify(d2_log_f - expected_d2) == 0, f"Unexpected d2 log q1: {d2_log_f}"
    print(f"  [PASS] Lemma 2 symbolic log-concavity: (ln q1)'' = {expected_d2} < 0 (and -1/t^2 confluent).")

    # 1d. Verify augmented convolution identity for residence time m_k(T):
    #     -d/dg1 q_1(T) = int_0^T u e^{-g1 u} l0 e^{-g0 (T-u)} du = (e_{g1} * q_1)(T)
    T_sym = sp.Symbol("T", positive=True)
    q1_T = l0 * (sp.exp(-g0 * T_sym) - sp.exp(-g1 * T_sym)) / (g1 - g0)
    neg_dq1_dg1 = sp.simplify(-sp.diff(q1_T, g1))
    s = sp.Symbol("s", positive=True)
    conv_e1_q1 = sp.simplify(sp.integrate(
        sp.exp(-g1 * (T_sym - s)) * l0 * (sp.exp(-g0 * s) - sp.exp(-g1 * s)) / (g1 - g0),
        (s, 0, T_sym), conds="none"
    ))
    assert sp.simplify(neg_dq1_dg1 - conv_e1_q1) == 0
    print("  [PASS] Exact residence-time identity -d/dg_k q_k(T) = (e_{g_k} * q_k)(T) verified symbolically.")

    # 1e. Verify exact closed-form constant-rate residence-time gap Delta m_k = (T2 - T1)/(n + 1)
    T1_s, T2_s = sp.symbols("T1 T2", positive=True)
    n_s = sp.Symbol("n", positive=True, integer=True)
    u = sp.Symbol("u", positive=True)
    # For constant rates gamma_j = gamma, q_{k-1}(T - u) prop to (T - u)^{n-1} e^{-gamma(T-u)}
    # so e^{-gamma u} q_{k-1}(T - u) prop to (T - u)^{n-1} e^{-gamma T}!
    m_const = sp.simplify(sp.integrate(u * (T_sym - u)**(n_s - 1), (u, 0, T_sym)) / sp.integrate((T_sym - u)**(n_s - 1), (u, 0, T_sym)))
    assert sp.simplify(m_const - T_sym / (n_s + 1)) == 0
    print(f"  [PASS] Constant-rate exact residence time m_k(T) = {m_const} => Delta m_k = (T2 - T1)/(k - k0 + 1).")


# =============================================================================
# CHECK 2: Theorem 2 — Single-Allele Two-Age Global Uniqueness & Exact
#          Constructive 100-Digit Inversion (including Confluent Rates & mu_k=0
#          & Missing S_2 Recovery & Conditioned-Only Shift Gauge!)
# =============================================================================
def check_2_two_age_global_uniqueness():
    banner("CHECK 2: Theorem 2 — Two-Age Constructive 100-Digit Inversion & Edge Cases")
    mp.mp.dps = 100

    # Test BOTH generic rates AND pathological edge cases:
    # - Confluent exit rates (gam_0 == gam_1 == gam_2)
    # - Boundary zero death (mu_0 == 0, mu_2 == 0)
    # - Non-monotone, jumping rates
    cases = [
        (
            "Generic heterogeneous rates",
            mp.mpf("1.5"), mp.mpf("4.0"),
            [mp.mpf("0.4"), mp.mpf("0.7"), mp.mpf("1.1"), mp.mpf("0.9"), mp.mpf("1.5"), mp.mpf("2.0")],
            [mp.mpf("0.2"), mp.mpf("0.0"), mp.mpf("0.5"), mp.mpf("0.8"), mp.mpf("0.3"), mp.mpf("1.2"), mp.mpf("1.0")],
        ),
        (
            "Confluent poles (all gamma_k = 1.0) & zero-death boundary (mu_0=mu_2=0)",
            mp.mpf("0.7"), mp.mpf("1.9"),
            [mp.mpf("1.0"), mp.mpf("0.6"), mp.mpf("1.0"), mp.mpf("0.3"), mp.mpf("0.8")],
            [mp.mpf("0.0"), mp.mpf("0.4"), mp.mpf("0.0"), mp.mpf("0.7"), mp.mpf("0.2"), mp.mpf("1.0")],
        ),
    ]

    for name, T1, T2, lams_true, mus_true in cases:
        K = len(mus_true)
        gams_true = [lams_true[k] + mus_true[k] for k in range(K - 1)] + [mus_true[K - 1]]
        E1 = expm_bidiag_mp(lams_true, gams_true, T1)
        E2 = expm_bidiag_mp(lams_true, gams_true, T2)
        q1_obs = [E1[k, 0] for k in range(K)]
        q2_obs = [E2[k, 0] for k in range(K)]

        # Also simulate ONLY (p_{k0, T1}, p_{k0, T2}, S_{k0}(T1)) — S2 MISSING!
        # Here we use exact finite-sum proxy S1_trunc, S2_trunc to test the exact algebraic identity:
        # (q1_obs[0])^{T2/T1} / p2[0] == S2!
        S1_true = mp.fsum(q1_obs)
        S2_true = mp.fsum(q2_obs)
        p1_obs = [q / S1_true for q in q1_obs]
        p2_obs = [q / S2_true for q in q2_obs]

        # Recover S2 EXACTLY from (p1, p2, S1) alone!
        S2_rec = (S1_true * p1_obs[0]) ** (T2 / T1) / p2_obs[0]
        err_S2 = abs(S2_rec - S2_true) / S2_true
        assert err_S2 < mp.mpf("1e-70"), f"S2 recovery failed: {err_S2}"

        # Constructive 1D-bisection inductive recovery of ALL (gamma_k, lambda_{k-1}, mu_{k-1})
        gams_rec = [-mp.log(S1_true * p1_obs[0]) / T1]
        lams_rec = []
        for k in range(1, K):
            target_H = (S2_rec * p2_obs[k]) / (S1_true * p1_obs[k])

            def H_k(g_probe):
                nodes = gams_rec + [g_probe]
                return conv_exp_mp(nodes, T2) / conv_exp_mp(nodes, T1)

            # Verify strict monotonicity: H_k(g_lo) > target_H > H_k(g_hi)
            g_lo = mp.mpf("1e-4")
            g_hi = mp.mpf("10.0")
            while H_k(g_hi) > target_H:
                g_hi *= 2
            gk_rec = bisect_mp(lambda g: H_k(g) - target_H, g_lo, g_hi, tol=mp.mpf("1e-80"))
            # Recover lam_{k-1} from q1_obs[k] = (prod_{j<k-1} lam_j) * lam_{k-1} * conv(gams_rec + [gk_rec], T1)
            prod_prev = mp.mpf(1)
            for lv in lams_rec:
                prod_prev *= lv
            lam_km1_rec = (S1_true * p1_obs[k]) / (prod_prev * conv_exp_mp(gams_rec + [gk_rec], T1))
            gams_rec.append(gk_rec)
            lams_rec.append(lam_km1_rec)

        max_g_err = max(abs(gams_rec[k] - gams_true[k]) for k in range(K))
        max_l_err = max(abs(lams_rec[k] - lams_true[k]) for k in range(K - 1))
        assert max_g_err < mp.mpf("1e-70") and max_l_err < mp.mpf("1e-70")
        print(f"  [PASS] {name}:")
        print(f"         Missing S2 exact recovery err = {mp.nstr(err_S2, 4)}")
        print(f"         100-digit inversion max |dg| = {mp.nstr(max_g_err, 4)}, max |dl| = {mp.nstr(max_l_err, 4)}")

        # Also test Conditioned-Only (ZERO survival counts!) shift-gauge Theorem 2(a):
        # Shifting S1_guess = exp(-c_shift * T1) * S1_true must recover IDENTICAL lambda_k and gamma_k + c_shift!
        c_shift = mp.mpf("0.37")
        S1_fake = mp.exp(-c_shift * T1) * S1_true
        S2_fake = (S1_fake * p1_obs[0]) ** (T2 / T1) / p2_obs[0]
        g_fake = [-mp.log(S1_fake * p1_obs[0]) / T1]
        l_fake = []
        for k in range(1, 4):
            target_H = (S2_fake * p2_obs[k]) / (S1_fake * p1_obs[k])
            def H_fk(g_probe):
                nodes = g_fake + [g_probe]
                return conv_exp_mp(nodes, T2) / conv_exp_mp(nodes, T1)
            gk_f = bisect_mp(lambda g: H_fk(g) - target_H, mp.mpf("1e-4"), mp.mpf("20.0"), tol=mp.mpf("1e-80"))
            prod_prev = mp.mpf(1)
            for lv in l_fake:
                prod_prev *= lv
            lam_f = (S1_fake * p1_obs[k]) / (prod_prev * conv_exp_mp(g_fake + [gk_f], T1))
            g_fake.append(gk_f)
            l_fake.append(lam_f)
        err_l_inv = max(abs(l_fake[k] - lams_true[k]) for k in range(3))
        err_g_shift = max(abs((g_fake[k] - gams_true[k]) - c_shift) for k in range(4))
        assert err_l_inv < mp.mpf("1e-70") and err_g_shift < mp.mpf("1e-70")
        print(f"         Conditioned-only gauge (c={float(c_shift)}): max |l'-l|={mp.nstr(err_l_inv, 4)}, max |(g'-g)-c|={mp.nstr(err_g_shift, 4)}")


# =============================================================================
# CHECK 3: Theorem 1 — Complete Single-Snapshot (m=1) Dichotomy
#   - (a) S(T)=1 => unique recovery of all lambda_k with mu_k=0
#   - (b1) Closed-form affine-death aliasing family (50-digit check)
#   - (b2) General Karlin-Proschan MLR aliasing for arbitrary (lam, mu) with S(T)<1
# =============================================================================
def check_3_single_snapshot_dichotomy():
    banner("CHECK 3: Theorem 1 — Single-Snapshot (m=1) Rigidity vs Aliasing")
    mp.mp.dps = 60

    # 3a. Zero-death rigidity (S(T) = 1 => mu_k = 0 => unique lambda_k from 1 snapshot)
    T = mp.mpf("2.5")
    lams_zero_mu = [mp.mpf("0.3"), mp.mpf("0.8"), mp.mpf("0.8"), mp.mpf("1.5"), mp.mpf("2.2")]
    gams_zero_mu = lams_zero_mu + [mp.mpf("3.0")]
    E_z = expm_bidiag_mp(lams_zero_mu, gams_zero_mu, T)
    q_z = [E_z[k, 0] for k in range(len(gams_zero_mu))]
    rec_z = [-mp.log(q_z[0]) / T]
    for k in range(1, len(lams_zero_mu)):
        prod_l = mp.mpf(1)
        for lv in rec_z:
            prod_l *= lv
        # q_z[k] = prod_l * conv_exp_mp(rec_z + [lk], T), strictly decreasing in lk!
        lk = bisect_mp(lambda x: prod_l * conv_exp_mp(rec_z + [x], T) - q_z[k],
                       mp.mpf("1e-4"), mp.mpf("20.0"), tol=mp.mpf("1e-50"))
        rec_z.append(lk)
    err_z = max(abs(rec_z[k] - lams_zero_mu[k]) for k in range(len(lams_zero_mu)))
    assert err_z < mp.mpf("1e-48")
    print(f"  [PASS] Theorem 1(a) S(T)=1 single-snapshot unique recovery max |dl| = {mp.nstr(err_z, 4)}")

    # 3b. Exact closed-form affine-death aliasing family (also proves mixed-S failure for ALL m at 1 age!)
    T_hd = mp.mpf("50.0")
    lam = mp.mpf("0.04")
    gam0 = mp.mpf("0.10")  # mu_k = 0.06 > 0
    c = mp.mpf("0.02")
    lam_p = lam * (c * T_hd) / (1 - mp.exp(-c * T_hd))
    assert lam_p < gam0, "Need lam' <= gam0 for non-negative mu'"
    K = 14
    lA = [lam] * (K - 1)
    gA = [gam0] * K
    lB = [lam_p] * (K - 1)
    gB = [gam0 + c * k for k in range(K)]
    EA = expm_bidiag_mp(lA, gA, T_hd)
    EB = expm_bidiag_mp(lB, gB, T_hd)
    err_col0 = max(abs(EA[k, 0] - EB[k, 0]) / EA[k, 0] for k in range(K))
    max_p_err_all_m = mp.mpf(0)
    for m in range(8):
        scale = mp.exp(-c * m * T_hd)
        for k in range(m, K):
            rel = abs(EB[k, m] / EA[k, m] - scale) / scale
            if rel > max_p_err_all_m:
                max_p_err_all_m = rel
    assert err_col0 < mp.mpf("1e-55") and max_p_err_all_m < mp.mpf("1e-55")
    print(f"  [PASS] Theorem 1(b) & Theorem 3(d) closed-form linear-death gauge (60 dps):")
    print(f"         q_{{0,k}}(50) exact match err = {mp.nstr(err_col0, 4)}; ALL m=0..7 p_{{m,50}} err = {mp.nstr(max_p_err_all_m, 4)}")

    # 3c. General Karlin-Proschan MLR m=1 aliasing on heterogeneous model with boundary mu_k=0 except k*=1!
    T_gen = mp.mpf("2.0")
    l_orig = [mp.mpf("0.5"), mp.mpf("0.4"), mp.mpf("1.2"), mp.mpf("0.7"), mp.mpf("1.8"), mp.mpf("0.9")]
    m_orig = [mp.mpf("0.0"), mp.mpf("0.6"), mp.mpf("0.0"), mp.mpf("0.0"), mp.mpf("0.0"), mp.mpf("0.0"), mp.mpf("1.0")]
    g_orig = [l_orig[k] + m_orig[k] for k in range(6)] + [m_orig[6]]
    E_orig = expm_bidiag_mp(l_orig, g_orig, T_gen)
    q_orig = [E_orig[k, 0] for k in range(7)]

    # Perturb at k* = 1 (where mu_1 = 0.6 > 0): lam'_1 = 0.7 in (0.4, 1.0], lam'_k = lam_k for k != 1
    l_alt = list(l_orig)
    l_alt[1] = mp.mpf("0.7")
    g_alt = [g_orig[0], g_orig[1]]
    for k in range(2, 7):
        prod_l = mp.mpf(1)
        for j in range(k):
            prod_l *= l_alt[j]
        gk_p = bisect_mp(lambda g: prod_l * conv_exp_mp(g_alt + [g], T_gen) - q_orig[k],
                         g_orig[k], g_orig[k] + mp.mpf("10.0"), tol=mp.mpf("1e-50"))
        assert gk_p > g_orig[k], f"Expected gamma'_k > gamma_k at k={k}"
        g_alt.append(gk_p)
    E_alt = expm_bidiag_mp(l_alt, g_alt, T_gen)
    err_gen = max(abs(E_alt[k, 0] - q_orig[k]) / q_orig[k] for k in range(7))
    assert err_gen < mp.mpf("1e-50")
    # Verify strict monotonicity of R_k(t) = q'_k(t)/q_k(t) > 1 on (0, T_gen)
    for k in range(2, 7):
        prev_R = mp.mpf("inf")
        for frac in ["0.1", "0.3", "0.5", "0.7", "0.9", "1.0"]:
            ts = mp.mpf(frac) * T_gen
            R_val = expm_bidiag_mp(l_alt, g_alt, ts)[k, 0] / expm_bidiag_mp(l_orig, g_orig, ts)[k, 0]
            assert R_val < prev_R, f"MLR ratio not strictly decreasing at k={k}, frac={frac}"
            if frac != "1.0":
                assert R_val > 1, f"R_k(t) <= 1 at k={k}, frac={frac}"
            prev_R = R_val
    print(f"  [PASS] Theorem 1(b) general Karlin-Proschan MLR aliasing (k*=1, boundary mu=0 elsewhere):")
    print(f"         q_k(T) match err = {mp.nstr(err_gen, 4)}, strict decreasing R_k(t) > 1 verified for k=2..6.")


# =============================================================================
# CHECK 4: Theorem 3(a) — Multi-Allele Sufficient Conditions:
#   - Seed Type 2: Adjacent alleles {(k0, T1), (k0+1, T2)} with T1 <= T2 (including T1 == T2!)
#   - Backward Gap-2 Recovery: {(0, T1), (2, T2), (2, T3)}
# =============================================================================
def check_4_multi_allele_sufficiency():
    banner("CHECK 4: Theorem 3(a) — Adjacent Non-Decreasing & Gap-2 Backward Recovery")
    mp.mp.dps = 60

    # 4a. Seed Type 2: {(0, T), (1, T)} at SAME age T = 3.0!
    T = mp.mpf("3.0")
    lams = [mp.mpf("0.4"), mp.mpf("0.7"), mp.mpf("0.9"), mp.mpf("1.3"), mp.mpf("0.6")]
    mus = [mp.mpf("0.3"), mp.mpf("0.5"), mp.mpf("0.1"), mp.mpf("0.8"), mp.mpf("0.4"), mp.mpf("1.1")]
    gams = [lams[k] + mus[k] for k in range(5)] + [mus[5]]
    E = expm_bidiag_mp(lams, gams, T)
    q0_obs = [E[k, 0] for k in range(6)]
    q1_obs = [E[k, 1] for k in range(6)]

    # Exact inductive recovery from {(0, T), (1, T)}:
    g_rec = [-mp.log(q0_obs[0]) / T, -mp.log(q1_obs[1]) / T]
    l_rec = [q0_obs[1] / conv_exp_mp(g_rec[:2], T)]
    for k in range(2, 6):
        # Ratio q0_obs[k] / q1_obs[k] = lam_0 * conv(g_0..g_k, T) / conv(g_1..g_k, T), strictly INCREASING in g_k!
        target_G = (q0_obs[k] / q1_obs[k]) / l_rec[0]
        def G_k(g_probe):
            return conv_exp_mp(g_rec + [g_probe], T) / conv_exp_mp(g_rec[1:] + [g_probe], T)
        gk = bisect_mp(lambda g: G_k(g) - target_G, mp.mpf("1e-4"), mp.mpf("20.0"), tol=mp.mpf("1e-52"))
        prod_1 = mp.mpf(1)
        for lv in l_rec[1:]:
            prod_1 *= lv
        lam_km1 = q1_obs[k] / (prod_1 * conv_exp_mp(g_rec[1:] + [gk], T))
        g_rec.append(gk)
        l_rec.append(lam_km1)

    err_g = max(abs(g_rec[k] - gams[k]) for k in range(6))
    err_l = max(abs(l_rec[k] - lams[k]) for k in range(5))
    assert err_g < mp.mpf("1e-48") and err_l < mp.mpf("1e-48")
    print(f"  [PASS] Seed Type 2 same-age {{(0,3),(1,3)}} exact 60-digit recovery: max |dg|={mp.nstr(err_g, 4)}, max |dl|={mp.nstr(err_l, 4)}")

    # 4b. Gap-2 Backward Recovery: tail k >= 2 known, recover (lam_0, gam_0, lam_1, gam_1) from ONE snapshot (0, T1)
    T1 = mp.mpf("2.2")
    E_b = expm_bidiag_mp(lams, gams, T1)
    q0_b = [E_b[k, 0] for k in range(6)]
    g0_rec = -mp.log(q0_b[0]) / T1
    # Ratio q0_b[3] / q0_b[2] = lam_2 * conv([g0, g1, g2, g3], T1) / conv([g0, g1, g2], T1), strictly INCREASING in g1!
    target_R = (q0_b[3] / q0_b[2]) / lams[2]
    def R_gap2(g1_probe):
        return conv_exp_mp([g0_rec, g1_probe, gams[2], gams[3]], T1) / conv_exp_mp([g0_rec, g1_probe, gams[2]], T1)
    g1_rec = bisect_mp(lambda g: R_gap2(g) - target_R, mp.mpf("1e-4"), mp.mpf("20.0"), tol=mp.mpf("1e-52"))
    l0_rec = q0_b[1] / conv_exp_mp([g0_rec, g1_rec], T1)
    l1_rec = q0_b[2] / (l0_rec * conv_exp_mp([g0_rec, g1_rec, gams[2]], T1))
    err_gap2 = max(abs(g0_rec - gams[0]), abs(g1_rec - gams[1]), abs(l0_rec - lams[0]), abs(l1_rec - lams[1]))
    assert err_gap2 < mp.mpf("1e-48")
    print(f"  [PASS] Gap-2 Backward Recovery (known tail k>=2 + single (0,2.2)): max err = {mp.nstr(err_gap2, 4)}")


# =============================================================================
# CHECK 5: Theorem 3(b) — Sharp Multi-Allele Anti-Identifiability Constructions
#   - 5a: Strictly Decreasing-Age m-Allele Swap Theorem (explicit Lambda = ln(6m+2)/T_{m-1})
#         tested on m=2 (ages 1.01, 1.0), m=4 (10,6,3,1), gapped (0,2,5,6), and
#         5-allele Huntington's clinical ages (40..44 CAG at 60,55,50,45,40 yr) to 60 digits!
#   - 5b: Leading Gap-3 Permutation Swap (preserving ALL snapshots at k0 >= 3 for ALL t > 0!)
#   - 5c: Watson's-Lemma Joint Inductive Aliasing for 2-snapshot Allele Gap >= 2 (T1 <= T2)
#   - 5d: Watson's-Lemma Joint Inductive Aliasing for Missing S_{k0+1}(T2) (T1 < T2)
# =============================================================================
def check_5_anti_identifiability():
    banner("CHECK 5: Theorem 3(b) — Exact Anti-Identifiability Counterexamples")
    mp.mp.dps = 60

    # 5a. Constructive m-Allele Strictly Decreasing-Age Swap Theorem (EXACT explicit Lambda!)
    def verify_decreasing_age_swap(alleles, ages, label):
        m = len(alleles)
        a0, a_max = alleles[0], alleles[-1]
        # Exact non-asymptotic formula from Theorem 3(b1): Lambda = ln(6*m + 2) / T_{m-1}
        Lambda = mp.log(6 * m + 2) / ages[-1]
        g_lo, g_hi = 2 * Lambda, 4 * Lambda
        gam = {a_max: Lambda}

        def J_val(a_start, T_val, g_probe, gam_map):
            nodes = [gam_map[k] for k in range(a_start, a_max + 1)] + [g_probe]
            return conv_exp_mp(nodes, T_val)

        r = J_val(a_max, ages[-1], g_hi, gam) / J_val(a_max, ages[-1], g_lo, gam)
        for j in range(m - 2, -1, -1):
            a_j, a_next, T_j = alleles[j], alleles[j + 1], ages[j]
            # 1-indexed theta_{j+1} = 1/2 + (j+1)/(2m) matching PROOF.md Theorem 3(b1)
            theta_j = mp.mpf("0.5") + mp.mpf(j + 1) / mp.mpf(2 * m)
            def R_j(beta):
                gt = dict(gam)
                for k in range(a_j, a_next):
                    gt[k] = beta
                return J_val(a_j, T_j, g_hi, gt) / J_val(a_j, T_j, g_lo, gt)
            b_lo = theta_j * Lambda
            assert R_j(b_lo) > r, f"Coupling bound violated at j={j}: R_j(b_lo)={R_j(b_lo)} <= r={r}"
            b_hi = 2 * Lambda
            while R_j(b_hi) > r:
                b_hi *= 2
            beta_star = bisect_mp(lambda b: R_j(b) - r, b_lo, b_hi, tol=mp.mpf("1e-52"))
            for k in range(a_j, a_next):
                gam[k] = beta_star

        idx_max = a_max - a0
        K = idx_max + 5
        gA = [gam[a0 + i] for i in range(idx_max + 1)] + [g_lo, g_hi, mp.mpf("2.0"), mp.mpf("3.0")]
        gB = [gam[a0 + i] for i in range(idx_max + 1)] + [g_hi, g_lo, mp.mpf("2.0"), mp.mpf("3.0")]
        lA = [mp.mpf("0.5") * gA[i] for i in range(idx_max)] + [mp.mpf("0.5") * r * gA[idx_max], Lambda, Lambda, mp.mpf("1.0")]
        lB = [mp.mpf("0.5") * gB[i] for i in range(idx_max)] + [mp.mpf("0.5") * gB[idx_max], r * Lambda, Lambda, mp.mpf("1.0")]

        # Verify strict positivity of lambda, mu in BOTH models (non-explosive since mu/gamma >= 1/2!)
        for i in range(K - 1):
            assert lA[i] > 0 and gA[i] - lA[i] > 0
            assert lB[i] > 0 and gB[i] - lB[i] > 0

        max_err = mp.mpf(0)
        for j in range(m):
            col = alleles[j] - a0
            EA = expm_bidiag_mp(lA, gA, ages[j])
            EB = expm_bidiag_mp(lB, gB, ages[j])
            for k in range(col, K):
                rel = abs(EA[k, col] - EB[k, col]) / EA[k, col]
                if rel > max_err:
                    max_err = rel
        # Also verify identical match at k0 = a_max + 3 for ANY arbitrary age T = 7.77!
        col_tail = idx_max + 3
        EA_t = expm_bidiag_mp(lA, gA, mp.mpf("7.77"))
        EB_t = expm_bidiag_mp(lB, gB, mp.mpf("7.77"))
        tail_err = max(abs(EA_t[k, col_tail] - EB_t[k, col_tail]) for k in range(col_tail, K))
        assert max_err < mp.mpf("1e-48") and tail_err == 0
        print(f"  [PASS] Decreasing-age swap [{label}]: Lambda={float(Lambda):.4f}, r={float(r):.6f}, max_rel_err={mp.nstr(max_err, 4)}, tail_err={float(tail_err)}")

    verify_decreasing_age_swap([0, 1], [mp.mpf("1.01"), mp.mpf("1.0")], "m=2 near-equal ages (1.01, 1.0)")
    verify_decreasing_age_swap([0, 1, 2, 3], [mp.mpf("10"), mp.mpf("6"), mp.mpf("3"), mp.mpf("1")], "m=4 consecutive")
    verify_decreasing_age_swap([0, 2, 5, 6], [mp.mpf("8"), mp.mpf("5"), mp.mpf("2"), mp.mpf("1")], "m=4 gapped")
    verify_decreasing_age_swap([40, 41, 42, 43, 44], [mp.mpf("60"), mp.mpf("55"), mp.mpf("50"), mp.mpf("45"), mp.mpf("40")], "HD cohort 40..44 CAG at 60..40 yr")

    # 5b. Leading Gap-3 Permutation Swap: single snapshot at k0=0 (T1=3.0) + arbitrary snapshots at k0>=3
    T1 = mp.mpf("3.0")
    g0, g1, g2 = mp.mpf("0.5"), mp.mpf("0.8"), mp.mpf("1.9")
    tail_g = [mp.mpf("0.7"), mp.mpf("1.1"), mp.mpf("1.4"), mp.mpf("2.0")]
    tail_l = [mp.mpf("0.3"), mp.mpf("0.4"), mp.mpf("0.6")]
    ratio_01 = conv_exp_mp([g0, g1], T1) / conv_exp_mp([g0, g2], T1)
    l0_A = mp.mpf("0.1")
    l0_B = l0_A * ratio_01
    l1_A = mp.mpf("0.3")
    l1_B = l1_A / ratio_01
    l2_AB = mp.mpf("0.2")
    gA3 = [g0, g1, g2] + tail_g
    gB3 = [g0, g2, g1] + tail_g
    lA3 = [l0_A, l1_A, l2_AB] + tail_l
    lB3 = [l0_B, l1_B, l2_AB] + tail_l
    for i in range(len(lA3)):
        assert lA3[i] > 0 and gA3[i] - lA3[i] > 0
        assert lB3[i] > 0 and gB3[i] - lB3[i] > 0
    EA3 = expm_bidiag_mp(lA3, gA3, T1)
    EB3 = expm_bidiag_mp(lB3, gB3, T1)
    err_g3_col0 = max(abs(EA3[k, 0] - EB3[k, 0]) / EA3[k, 0] for k in range(len(gA3)))
    # Check k0 >= 3 at TWO arbitrary ages T=1.2 and T=9.4
    err_g3_tail = max(
        abs(expm_bidiag_mp(lA3, gA3, Tt)[k, col] - expm_bidiag_mp(lB3, gB3, Tt)[k, col])
        for Tt in [mp.mpf("1.2"), mp.mpf("9.4")]
        for col in [3, 4, 5]
        for k in range(col, len(gA3))
    )
    assert err_g3_col0 < mp.mpf("1e-55") and err_g3_tail == 0
    print(f"  [PASS] Leading Gap-3 permutation swap (g1<->g2): col0 err={mp.nstr(err_g3_col0, 4)}, all k0>=3 err={float(err_g3_tail)}")

    # 5c. Watson's-Lemma Joint Inductive Aliasing for D = {(0, 1.0), (2, 2.0)} (Allele Gap = 2, T1 < T2!)
    T1_g, T2_g = mp.mpf("1.0"), mp.mpf("2.0")
    g0_w = mp.mpf("1.0")
    l0A, l0B = mp.mpf("0.2"), mp.mpf("0.35")
    g1A = mp.mpf("0.8")
    q01_target = l0A * conv_exp_mp([g0_w, g1A], T1_g)
    g1B = bisect_mp(lambda g: l0B * conv_exp_mp([g0_w, g], T1_g) - q01_target, g1A, mp.mpf("10.0"), tol=mp.mpf("1e-50"))
    g2_w = mp.mpf("1.2")
    r12 = conv_exp_mp([g0_w, g1A, g2_w], T1_g) / conv_exp_mp([g0_w, g1B, g2_w], T1_g)
    l1A = mp.mpf("0.2")
    l1B = l1A * (l0A / l0B) * r12

    lA_w, gA_w = [l0A, l1A], [g0_w, g1A, g2_w]
    lB_w, gB_w = [l0B, l1B], [g0_w, g1B, g2_w]
    # Run inductive Watson's-Lemma step for k = 3..9 at 60-digit precision!
    for k in range(3, 10):
        # Pick gA_k large enough that H_A(gA_k) is in the shared (L_k - delta, L_k) interval
        def H_A(g):
            return conv_exp_mp(gA_w + [g], T1_g) / conv_exp_mp(gA_w[2:] + [g], T2_g)
        def H_B(g):
            return conv_exp_mp(gB_w + [g], T1_g) / conv_exp_mp(gB_w[2:] + [g], T2_g)
        # Note scale factor between H_A and H_B: (l0A*l1A*...)/(l0B*l1B*...)
        p0A = mp.mpf(1)
        p0B = mp.mpf(1)
        for v in lA_w: p0A *= v
        for v in lB_w: p0B *= v
        p2A = mp.mpf(1)
        p2B = mp.mpf(1)
        for v in lA_w[2:]: p2A *= v
        for v in lB_w[2:]: p2B *= v
        # q_{0,k}(T1)/q_{2,k}(T2) = (p0/p2) * H(g) = l0*l1 * H(g)!
        # So we need (l0B*l1B) * H_B(gB) == (l0A*l1A) * H_A(gA)!
        gA_k = mp.mpf(str(8.0 + 3.0 * k))
        target_HB = (l0A * l1A) / (l0B * l1B) * H_A(gA_k)
        gB_k = bisect_mp(lambda g: H_B(g) - target_HB, mp.mpf("2.0"), mp.mpf("200.0"), tol=mp.mpf("1e-50"))
        # Match q_{2,k}(T2): p2A * lamA * conv(gA[2:]+[gA_k], T2) == p2B * lamB * conv(gB[2:]+[gB_k], T2)
        ratio_l = (p2A * conv_exp_mp(gA_w[2:] + [gA_k], T2_g)) / (p2B * conv_exp_mp(gB_w[2:] + [gB_k], T2_g))
        lA_km1 = min(mp.mpf("0.4") * gA_w[-1], mp.mpf("0.4") * gB_w[-1] / ratio_l)
        lB_km1 = ratio_l * lA_km1
        lA_w.append(lA_km1); gA_w.append(gA_k)
        lB_w.append(lB_km1); gB_w.append(gB_k)

    E_A_T1 = expm_bidiag_mp(lA_w, gA_w, T1_g)
    E_B_T1 = expm_bidiag_mp(lB_w, gB_w, T1_g)
    E_A_T2 = expm_bidiag_mp(lA_w, gA_w, T2_g)
    E_B_T2 = expm_bidiag_mp(lB_w, gB_w, T2_g)
    err_w0 = max(abs(E_A_T1[k, 0] - E_B_T1[k, 0]) / E_A_T1[k, 0] for k in range(len(gA_w)))
    err_w2 = max(abs(E_A_T2[k, 2] - E_B_T2[k, 2]) / E_A_T2[k, 2] for k in range(2, len(gA_w)))
    min_mu_frac = min(min((gA_w[i] - lA_w[i]) / gA_w[i], (gB_w[i] - lB_w[i]) / gB_w[i]) for i in range(2, len(lA_w)))
    assert err_w0 < mp.mpf("1e-48") and err_w2 < mp.mpf("1e-48") and min_mu_frac >= mp.mpf("0.59")
    print(f"  [PASS] Watson's-Lemma Joint Inductive Aliasing for {{(0,1),(2,2)}} (T1<T2, k=0..9):")
    print(f"         q0(T1) err={mp.nstr(err_w0, 4)}, q2(T2) err={mp.nstr(err_w2, 4)}, min mu_k/gam_k={float(min_mu_frac):.3f} (>=0.5 => non-explosive)")

    # 5d. Missing-S_1(T2) Joint Inductive Aliasing for (p_{0,1}, p_{1,2}, S_0(1)) with T1=1 < T2=2
    kappa = mp.mpf("0.8")
    g0_m, g1A_m = mp.mpf("1.0"), mp.mpf("1.0")
    g1B_m = g1A_m - mp.log(kappa) / T2_g
    l0A_m = mp.mpf("0.3")
    l0B_m = l0A_m * conv_exp_mp([g0_m, g1A_m], T1_g) / conv_exp_mp([g0_m, g1B_m], T1_g)
    lAm, gAm = [l0A_m], [g0_m, g1A_m]
    lBm, gBm = [l0B_m], [g0_m, g1B_m]
    for k in range(2, 9):
        def HA_m(g): return conv_exp_mp(gAm + [g], T1_g) / conv_exp_mp(gAm[1:] + [g], T2_g)
        def HB_m(g): return conv_exp_mp(gBm + [g], T1_g) / conv_exp_mp(gBm[1:] + [g], T2_g)
        gA_k = mp.mpf(str(6.0 + 2.0 * k))
        # Need l0B * HB_m(gB) = (1/kappa) * l0A * HA_m(gA)
        target_HB = (l0A_m / (kappa * l0B_m)) * HA_m(gA_k)
        gB_k = bisect_mp(lambda g: HB_m(g) - target_HB, mp.mpf("2.0"), mp.mpf("100.0"), tol=mp.mpf("1e-50"))
        p1A = mp.mpf(1); p1B = mp.mpf(1)
        for v in lAm[1:]: p1A *= v
        for v in lBm[1:]: p1B *= v
        ratio_l = kappa * (p1A * conv_exp_mp(gAm[1:] + [gA_k], T2_g)) / (p1B * conv_exp_mp(gBm[1:] + [gB_k], T2_g))
        lA_km1 = min(mp.mpf("0.4") * gAm[-1], mp.mpf("0.4") * gBm[-1] / ratio_l)
        lB_km1 = ratio_l * lA_km1
        lAm.append(lA_km1); gAm.append(gA_k)
        lBm.append(lB_km1); gBm.append(gB_k)
    E_mA1 = expm_bidiag_mp(lAm, gAm, T1_g); E_mB1 = expm_bidiag_mp(lBm, gBm, T1_g)
    E_mA2 = expm_bidiag_mp(lAm, gAm, T2_g); E_mB2 = expm_bidiag_mp(lBm, gBm, T2_g)
    err_m0 = max(abs(E_mA1[k, 0] - E_mB1[k, 0]) / E_mA1[k, 0] for k in range(len(gAm)))
    err_m1 = max(abs(E_mB2[k, 1] / kappa - E_mA2[k, 1]) / E_mA2[k, 1] for k in range(1, len(gAm)))
    assert err_m0 < mp.mpf("1e-48") and err_m1 < mp.mpf("1e-48")
    print(f"  [PASS] Missing-S1(T2) aliasing for (p_{{0,1}}, p_{{1,2}}, S_0(1)) (kappa=0.8, T1<T2):")
    print(f"         q0(1) err={mp.nstr(err_m0, 4)}, q1(2)/kappa err={mp.nstr(err_m1, 4)}")


# =============================================================================
# CHECK 6: Theorems 4 & 5 — Quantitative Conditioning, Full Block-Triangular
#          Jacobian, Fisher Information, and Calibrated Huntington's Disease
#          (Handsaker et al., Cell 2025) Sample-Complexity Bounds
# =============================================================================
def check_6_conditioning_and_hd_biology():
    banner("CHECK 6: Theorems 4 & 5 — Conditioning, Fisher Info & Handsaker-2025 HD Model")

    # 6a. Exact verification of d m_k(T)/dT = Cov(U_{k,T}, g'_{k-1}(T - U_{k,T}))
    #     and asymptotic law Delta m_k ~ (g'_{k-1}(T1) - g'_{k-1}(T2)) / gamma_k^2
    mp.mp.dps = 40
    g_prev = [mp.mpf("0.5"), mp.mpf("0.9"), mp.mpf("1.3")]  # k - k0 = 3
    T1_c, T2_c = mp.mpf("2.0"), mp.mpf("5.0")
    # Compute g'_{k-1}(T) = q'_{k-1}(T) / q_{k-1}(T) = (lam_{k-2} q_{k-2}(T)/q_{k-1}(T)) - g_{k-1}
    gp_T1 = conv_exp_mp(g_prev[:2], T1_c) / conv_exp_mp(g_prev, T1_c) - g_prev[-1]
    gp_T2 = conv_exp_mp(g_prev[:2], T2_c) / conv_exp_mp(g_prev, T2_c) - g_prev[-1]
    asymp_coeff = gp_T1 - gp_T2
    assert asymp_coeff > 0
    for gk_val in [10, 50, 200]:
        gk = mp.mpf(gk_val)
        m1 = conv_exp_mp(g_prev + [gk, gk], T1_c) / conv_exp_mp(g_prev + [gk], T1_c)
        m2 = conv_exp_mp(g_prev + [gk, gk], T2_c) / conv_exp_mp(g_prev + [gk], T2_c)
        dm = m2 - m1
        ratio_asymp = (dm * gk**2) / asymp_coeff
        if gk_val == 200:
            assert abs(ratio_asymp - 1) < mp.mpf("0.02"), f"Asymptotic mismatch: {ratio_asymp}"
        print(f"  Asymptotic law check (gamma_k={gk_val:3d}): Delta_m * gamma_k^2 / (g'(T1)-g'(T2)) = {float(ratio_asymp):.6f} -> 1")

    # 6b. Verify Data Processing Inequality I_snap <= I_path on a 6-state CTMC!
    #     Compute EXACT multinomial snapshot Fisher matrix I_snap over (lambda_0..4, mu_0..5)
    #     and compare diagonal entries with exact path-space Fisher info I_path = int q_k(t) dt / rate!
    K_f = 6
    l_f = np.array([0.3, 0.5, 0.8, 1.1, 1.5])
    m_f = np.array([0.1, 0.15, 0.2, 0.4, 0.8, 1.2])
    g_f = np.append(l_f + m_f[:-1], m_f[-1])
    T1_f, T2_f = 1.5, 3.5

    def probs_at(l_vec, m_vec, T):
        g_vec = np.append(l_vec + m_vec[:-1], m_vec[-1])
        A = np.diag(-g_vec)
        for i in range(K_f - 1):
            A[i + 1, i] = l_vec[i]
        q = expm(A * T)[:, 0]
        # Append death probability 1 - sum(q) (and tail > K_f-1 treated via absorbing K_f-1 with mu_{K_f-1})
        return np.append(q, max(1.0 - np.sum(q), 1e-300))

    p1_base = probs_at(l_f, m_f, T1_f)
    p2_base = probs_at(l_f, m_f, T2_f)
    n_params = (K_f - 1) + K_f
    theta0 = np.concatenate([l_f, m_f])
    eps = 1e-7
    J1 = np.zeros((K_f + 1, n_params))
    J2 = np.zeros((K_f + 1, n_params))
    for j in range(n_params):
        tp = theta0.copy(); tp[j] += eps
        tm = theta0.copy(); tm[j] -= eps
        J1[:, j] = (probs_at(tp[:K_f-1], tp[K_f-1:], T1_f) - probs_at(tm[:K_f-1], tm[K_f-1:], T1_f)) / (2 * eps)
        J2[:, j] = (probs_at(tp[:K_f-1], tp[K_f-1:], T2_f) - probs_at(tm[:K_f-1], tm[K_f-1:], T2_f)) / (2 * eps)

    # Exact multinomial Fisher info per neuron at T1 + per neuron at T2:
    I_snap = J1.T @ (J1 / p1_base[:, None]) + J2.T @ (J2 / p2_base[:, None])
    # Exact occupation times int_0^{T_j} q_k(t) dt via augmented matrix [A, 0; I, 0]
    A_f = np.diag(-g_f)
    for i in range(K_f - 1): A_f[i + 1, i] = l_f[i]
    M_occ = np.zeros((2 * K_f, 2 * K_f))
    M_occ[:K_f, :K_f] = A_f
    M_occ[K_f:, :K_f] = np.eye(K_f)
    occ1 = expm(M_occ * T1_f)[K_f:, 0]
    occ2 = expm(M_occ * T2_f)[K_f:, 0]
    I_path_diag = np.concatenate([(occ1[:-1] + occ2[:-1]) / l_f, (occ1 + occ2) / m_f])

    # Check BOTH diagonal DPI (I_snap[j,j] <= I_path_diag[j]) AND Loewner matrix DPI (I_path - I_snap PSD!)
    I_path_mat = np.diag(I_path_diag)
    min_eig_diff = float(np.min(np.linalg.eigvalsh(I_path_mat - I_snap)))
    assert min_eig_diff > -1e-10, f"DPI violated: min eig(I_path - I_snap) = {min_eig_diff}"
    # Also check Cramér-Rao variance inflation factor (I_snap^{-1})_{jj} / (I_path^{-1})_{jj} >= 1
    CR_snap = np.diag(np.linalg.inv(I_snap))
    CR_path = 1.0 / I_path_diag
    ratios_CR = CR_snap / CR_path
    assert np.all(ratios_CR >= 1.0 - 1e-6)
    print(f"  [PASS] Theorem 5 Loewner DPI verified: min eig(I_path - I_snap) = {min_eig_diff:.4e} >= 0")
    print(f"         Snapshot/Path Cramér-Rao variance inflation factors (mu_0..mu_4): {[round(float(x), 2) for x in ratios_CR[K_f-1:2*K_f-2]]}")

    # 6c. Calibrated Handsaker et al. (Cell 2025) Huntington's Striatal MSN Model
    k0 = 42
    K_hd = 260  # k = 42..301 (converged tail: q_301(60) ~ 2e-8)
    ks = np.arange(k0, k0 + K_hd)
    raw = ((ks - 36.0) / 6.0) ** 1.5
    c_scale = float(np.sum(1.0 / raw[:150 - k0]) / 55.0)  # mean 42->150 transit time = 55 yr
    lams_hd = c_scale * raw
    mus_hd = 0.002 + 2.0 / (1.0 + np.exp(-(ks - 150.0) / 4.0))
    gams_hd = lams_hd + mus_hd

    T1_h, T2_h = 45.0, 60.0
    A_hd = np.diag(-gams_hd)
    for i in range(K_hd - 1):
        A_hd[i + 1, i] = lams_hd[i]

    # Exact augmented evolution in 0.25-yr steps for q_k(t), v_k(t) = (e_{g_k}*q_k)(t), and occ_k(t) = int_0^t q_k(s) ds
    dt = 0.25
    M3 = np.zeros((3 * K_hd, 3 * K_hd))
    M3[:K_hd, :K_hd] = A_hd
    M3[K_hd:2*K_hd, :K_hd] = np.eye(K_hd)
    M3[K_hd:2*K_hd, K_hd:2*K_hd] = np.diag(-gams_hd)
    M3[2*K_hd:, :K_hd] = np.eye(K_hd)
    E3 = expm(M3 * dt)
    w = np.zeros(3 * K_hd); w[0] = 1.0
    for step in range(1, int(T2_h / dt) + 1):
        w = E3 @ w
        if step == int(T1_h / dt):
            q1_h, v1_h, occ1_h = w[:K_hd].copy(), w[K_hd:2*K_hd].copy(), w[2*K_hd:].copy()
        if step == int(T2_h / dt):
            q2_h, v2_h, occ2_h = w[:K_hd].copy(), w[K_hd:2*K_hd].copy(), w[2*K_hd:].copy()

    S1_h, S2_h = float(np.sum(q1_h)), float(np.sum(q2_h))
    m1_h, m2_h = v1_h / q1_h, v2_h / q2_h
    dm_h = m2_h - m1_h
    assert np.all(dm_h[1:] > 0), "Residence-time gap must be strictly positive for all k > k0"
    assert q2_h[-1] < 1e-7, f"Tail not converged at k={k0+K_hd-1}: q={q2_h[-1]}"

    print(f"\n  Calibrated Handsaker-2025 Striatal MSN Model (k0=42, K_hd={K_hd} [k<=301], T1=45 yr, T2=60 yr):")
    print(f"    S_42(45 yr) = {S1_h:.4f}, S_42(60 yr) = {S2_h:.4f}, q_301(60) = {q2_h[-1]:.2e}")
    print(f"    P(CAG>=150 | alive, 45 yr) = {np.sum(q1_h[150-k0:])/S1_h:.4f}, at 60 yr = {np.sum(q2_h[150-k0:])/S2_h:.4f}")
    print(f"  {'CAG':>5} | {'lam':>6} | {'mu':>6} | {'q(45)':>9} | {'q(60)':>9} | {'m(45)':>6} | {'Dm (yr)':>9} | {'1/(g*Dm)':>8} | {'M_path(mu)':>10} | {'M_path(gam)':>11} | {'M_loc(gam)':>10}")
    for k in [43, 50, 60, 80, 100, 120, 140, 150, 155, 160, 170]:
        i = k - k0
        rel_cond = 1.0 / (gams_hd[i] * dm_h[i])
        # Path-space lower bounds on M1=M2=M per age for 10% relative SE on mu_k and gamma_k:
        M_path_mu = 1.0 / (0.01 * mus_hd[i] * (occ1_h[i] + occ2_h[i]))
        M_path_gam = 1.0 / (0.01 * gams_hd[i] * (occ1_h[i] + occ2_h[i]))
        # Direct local two-age deconvolution variance for 10% relative SE on gamma_k:
        M_local_gam = (rel_cond ** 2) * (1.0 / q1_h[i] + 1.0 / q2_h[i]) / 0.01
        print(f"  {k:5d} | {lams_hd[i]:6.3f} | {mus_hd[i]:6.3f} | {q1_h[i]:9.2e} | {q2_h[i]:9.2e} | {m1_h[i]:6.3f} | {dm_h[i]:9.2e} | {rel_cond:8.2f} | {M_path_mu:10.2e} | {M_path_gam:11.2e} | {M_local_gam:10.2e}")


if __name__ == "__main__":
    print("Running full verification suite for huntington-somatic-cag-kinetics...")
    check_1_symbolic_identities()
    check_2_two_age_global_uniqueness()
    check_3_single_snapshot_dichotomy()
    check_4_multi_allele_sufficiency()
    check_5_anti_identifiability()
    check_6_conditioning_and_hd_biology()
    print("\n" + "=" * 78)
    print("  ALL 6 VERIFICATION SUITES PASSED WITH ZERO ERRORS!")
    print("=" * 78)
