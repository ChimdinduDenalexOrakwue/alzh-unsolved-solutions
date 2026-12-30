"""Mechanistic 5-compartment LeiCNS-PK3.0 CNS pharmacokinetic ODE and steady-state solver.

Models unbound plasma, brain extracellular fluid (ECF/ISF), brain intracellular fluid (ICF)
with Friden/LeiCNS pH-trapping and brain tissue binding (f_u,brain), cerebrospinal fluid (CSF)
with blood-CSF barrier (BCSFB) efflux asymmetry, and Hill target receptor occupancy RO(t).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class LeiCNSParameters:
    """Physiological and compound parameters for LeiCNS-PK3.0 CNS PK simulation.

    Either specify `kpuu_brain` directly (which derives consistent active efflux or active
    uptake clearance given `ps_bbb_ml_h` and `q_ecf_ml_h`), OR set `kpuu_brain=None` and
    provide explicit `cl_efflux_ml_h` and `cl_uptake_ml_h`.
    """

    species: Literal["human", "rat"] = "human"
    # Compound BBB transport parameters
    kpuu_brain: float | None = 0.35
    ps_bbb_ml_h: float = 120.0
    cl_efflux_ml_h: float = 0.0
    cl_uptake_ml_h: float = 0.0
    bcsfb_efflux_ratio: float = 0.15  # Choroid plexus lacks luminal P-gp exclusion
    bcsfb_ps_ratio: float = 0.50
    # Unbound fractions & intracellular pH trapping
    fu_plasma: float = 0.10
    fu_brain: float = 0.05
    kpuu_cell_ph: float = 1.0  # Friden/LeiCNS ICF/ECF pH-partitioning ratio
    # Systemic plasma PK (1-compartment oral/extravascular or constant infusion)
    dosing_mode: Literal["oral", "infusion"] = "oral"
    cmax_total_plasma_nm: float = 500.0
    ka_per_h: float = 1.2
    kel_per_h: float = 0.12
    # CNS target engagement
    target_ki_nm: float = 10.0
    duration_h: float = 24.0
    n_points: int = 121


@dataclass(frozen=True)
class LeiCNSSimulationResult:
    """Time-course trajectories and analytical steady-state metrics from LeiCNS-PK3.0."""

    time_h: np.ndarray
    cu_plasma_nm: np.ndarray
    cu_ecf_nm: np.ndarray
    cu_icf_nm: np.ndarray
    cu_csf_nm: np.ndarray
    c_brain_total_nm: np.ndarray
    occupancy_ecf_pct: np.ndarray
    occupancy_csf_pct: np.ndarray
    # Resolved clearances & steady-state ratios
    ps_bbb_ml_h: float
    cl_efflux_ml_h: float
    cl_uptake_ml_h: float
    kpuu_ecf_ss: float
    kpuu_icf_ss: float
    kpuu_csf_ss: float
    kp_brain_total_ss: float
    csf_to_ecf_ratio_ss: float
    peak_cu_ecf_nm: float
    peak_occupancy_pct: float
    auc_ecf_over_plasma: float


def _physiology(species: Literal["human", "rat"]) -> dict[str, float]:
    """Human (Saleh et al. 2021) and Rat (Westerhout et al. 2012) CNS physiological constants."""
    if species == "rat":
        return {
            "v_ecf_ml": 0.29,
            "v_icf_ml": 1.44,
            "v_csf_ml": 0.25,
            "q_ecf_ml_h": 0.012,
            "q_csf_ml_h": 0.132,
            "bcm_ps_mult": 10.0,
        }
    return {
        "v_ecf_ml": 240.0,
        "v_icf_ml": 960.0,
        "v_csf_ml": 140.0,
        "q_ecf_ml_h": 10.5,
        "q_csf_ml_h": 21.0,
        "bcm_ps_mult": 10.0,
    }


def resolve_bbb_clearances(params: LeiCNSParameters) -> tuple[float, float, float]:
    """Resolve (PS_BBB, CL_efflux, CL_uptake) in mL/h consistent with params."""
    phys = _physiology(params.species)
    ps = max(1e-3, float(params.ps_bbb_ml_h))
    q_ecf = phys["q_ecf_ml_h"]

    if params.kpuu_brain is None:
        return ps, max(0.0, float(params.cl_efflux_ml_h)), max(0.0, float(params.cl_uptake_ml_h))

    kpuu = max(1e-4, float(params.kpuu_brain))
    # Passive baseline ratio with zero active transport: PS / (PS + Q_ECF)
    kpuu_passive = ps / (ps + q_ecf)
    if kpuu < kpuu_passive:
        cl_up = 0.0
        cl_eff = max(0.0, ps / kpuu - ps - q_ecf)
    else:
        cl_eff = 0.0
        cl_up = max(0.0, kpuu * (ps + q_ecf) - ps)
    return ps, cl_eff, cl_up


def compute_steady_state_ratios(params: LeiCNSParameters) -> dict[str, float]:
    """Compute exact analytical LeiCNS-PK3.0 steady-state partition ratios."""
    phys = _physiology(params.species)
    ps_bbb, cl_eff, cl_up = resolve_bbb_clearances(params)
    q_ecf = phys["q_ecf_ml_h"]
    q_csf = phys["q_csf_ml_h"]
    ps_bcsfb = max(1e-4, params.bcsfb_ps_ratio * ps_bbb)
    cl_eff_bcsfb = max(0.0, params.bcsfb_efflux_ratio * cl_eff)

    kpuu_ecf_ss = (ps_bbb + cl_up) / (ps_bbb + cl_eff + q_ecf)
    kpuu_icf_ss = kpuu_ecf_ss * max(0.05, params.kpuu_cell_ph)
    kpuu_csf_ss = (q_ecf * kpuu_ecf_ss + ps_bcsfb) / (ps_bcsfb + cl_eff_bcsfb + q_csf)
    fu_p = max(1e-5, min(1.0, params.fu_plasma))
    fu_b = max(1e-5, min(1.0, params.fu_brain))
    kp_brain_total_ss = kpuu_ecf_ss * (fu_p / fu_b)
    return {
        "ps_bbb_ml_h": ps_bbb,
        "cl_efflux_ml_h": cl_eff,
        "cl_uptake_ml_h": cl_up,
        "kpuu_ecf_ss": float(kpuu_ecf_ss),
        "kpuu_icf_ss": float(kpuu_icf_ss),
        "kpuu_csf_ss": float(kpuu_csf_ss),
        "kp_brain_total_ss": float(kp_brain_total_ss),
        "csf_to_ecf_ratio_ss": float(kpuu_csf_ss / max(kpuu_ecf_ss, 1e-9)),
    }


def _trapezoid(y: np.ndarray, x: np.ndarray) -> float:
    """NumPy 1.26.x (`np.trapz`) and NumPy 2.x (`np.trapezoid`) compatible trapezoidal integration."""
    fn = getattr(np, "trapezoid", None)
    if fn is None:
        fn = getattr(np, "trapz")
    return float(fn(y, x))


def _bateman_shape(t: float, ka: float, kel: float) -> float:
    """Strictly non-negative, smooth Bateman shape kernel (exp(-kel*t) - exp(-ka*t)) / (ka - kel).

    Handles all three physical oral absorption regimes seamlessly:
      - Standard kinetics (ka > kel)
      - Degenerate equal-rate limit (ka == kel: exact Erlang-2 limit t * exp(-k*t))
      - Flip-flop kinetics (ka < kel: slow absorption rate-limiting elimination)
    """
    if t <= 0.0:
        return 0.0
    k_min = min(ka, kel)
    diff = abs(ka - kel)
    x = diff * t
    if x < 1e-7:
        factor = 1.0 - 0.5 * x + (x * x) / 6.0 - (x * x * x) / 24.0
        return math.exp(-k_min * t) * t * factor
    return math.exp(-k_min * t) * (-math.expm1(-x)) / diff


def _bateman_tmax(ka: float, kel: float) -> float:
    """Exact oral peak time t_max = ln(ka / kel) / (ka - kel), smoothly approaching 1 / k as ka -> kel."""
    k_min = min(ka, kel)
    r = abs(ka - kel) / k_min
    if r < 1e-7:
        return (1.0 - 0.5 * r + (r * r) / 3.0 - (r * r * r) / 4.0) / k_min
    return math.log1p(r) / (k_min * r)


def _unbound_plasma_profile(t: float, params: LeiCNSParameters) -> float:
    """Unbound plasma concentration Cu,p(t) in nM across all oral (ka >, ==, < kel) and infusion regimes."""
    cu_scale = max(1e-6, params.cmax_total_plasma_nm * max(1e-5, min(1.0, params.fu_plasma)))
    if params.dosing_mode == "infusion":
        return cu_scale
    if t <= 0.0:
        return 0.0
    ka = max(1e-4, float(params.ka_per_h))
    kel = max(1e-4, float(params.kel_per_h))
    tmax = _bateman_tmax(ka, kel)
    peak_shape = _bateman_shape(tmax, ka, kel)
    val_shape = _bateman_shape(t, ka, kel)
    return max(0.0, cu_scale * (val_shape / max(peak_shape, 1e-300)))


def simulate_leicns_pk(params: LeiCNSParameters | None = None) -> LeiCNSSimulationResult:
    """Integrate the mass-conserving LeiCNS-PK3.0 CNS ODE system over [0, duration_h]."""
    p = params or LeiCNSParameters()
    phys = _physiology(p.species)
    ss = compute_steady_state_ratios(p)

    ps_bbb = ss["ps_bbb_ml_h"]
    cl_eff = ss["cl_efflux_ml_h"]
    cl_up = ss["cl_uptake_ml_h"]
    ps_bcm = phys["bcm_ps_mult"] * ps_bbb
    ps_bcsfb = max(1e-4, p.bcsfb_ps_ratio * ps_bbb)
    cl_eff_bcsfb = max(0.0, p.bcsfb_efflux_ratio * cl_eff)

    v_ecf = phys["v_ecf_ml"]
    # Brain tissue nonspecific binding buffers ICF dynamics via apparent volume V_ICF / fu_brain_eff
    fu_b = max(1e-4, min(1.0, p.fu_brain))
    k_cell = max(0.05, p.kpuu_cell_ph)
    v_icf_eff = phys["v_icf_ml"] / max(fu_b, 0.02)
    v_csf = phys["v_csf_ml"]
    q_ecf = phys["q_ecf_ml_h"]
    q_csf = phys["q_csf_ml_h"]

    def rhs(t: float, y: np.ndarray) -> list[float]:
        cu_ecf, cu_icf, cu_csf = y
        cu_p = _unbound_plasma_profile(t, p)
        flux_ecf_to_icf = ps_bcm * (cu_ecf - cu_icf / k_cell)
        d_ecf = (
            (ps_bbb + cl_up) * cu_p
            - (ps_bbb + cl_eff + q_ecf) * cu_ecf
            - flux_ecf_to_icf
        ) / v_ecf
        d_icf = flux_ecf_to_icf / v_icf_eff
        d_csf = (
            q_ecf * cu_ecf
            + ps_bcsfb * cu_p
            - (ps_bcsfb + cl_eff_bcsfb + q_csf) * cu_csf
        ) / v_csf
        return [d_ecf, d_icf, d_csf]

    t_eval = np.linspace(0.0, float(p.duration_h), int(max(25, p.n_points)))
    max_step = float(p.duration_h) / 20.0
    if p.dosing_mode == "oral":
        tmax_oral = _bateman_tmax(max(1e-4, float(p.ka_per_h)), max(1e-4, float(p.kel_per_h)))
        max_step = min(max_step, max(0.25, 0.25 * tmax_oral))
    sol = solve_ivp(
        rhs,
        (0.0, float(p.duration_h)),
        y0=[0.0, 0.0, 0.0],
        method="Radau",
        t_eval=t_eval,
        max_step=max_step,
        rtol=1e-6,
        atol=1e-8,
    )
    if not sol.success:
        raise RuntimeError(f"LeiCNS-PK3.0 ODE integration failed: {sol.message}")

    cu_p_arr = np.array([_unbound_plasma_profile(float(t), p) for t in sol.t], dtype=np.float64)
    cu_ecf_arr = np.maximum(0.0, sol.y[0])
    cu_icf_arr = np.maximum(0.0, sol.y[1])
    cu_csf_arr = np.maximum(0.0, sol.y[2])
    c_brain_tot = cu_ecf_arr / fu_b

    ki = max(1e-6, float(p.target_ki_nm))
    ro_ecf = 100.0 * cu_ecf_arr / (cu_ecf_arr + ki)
    ro_csf = 100.0 * cu_csf_arr / (cu_csf_arr + ki)

    auc_p = _trapezoid(cu_p_arr, sol.t)
    auc_ecf = _trapezoid(cu_ecf_arr, sol.t)

    return LeiCNSSimulationResult(
        time_h=sol.t,
        cu_plasma_nm=cu_p_arr,
        cu_ecf_nm=cu_ecf_arr,
        cu_icf_nm=cu_icf_arr,
        cu_csf_nm=cu_csf_arr,
        c_brain_total_nm=c_brain_tot,
        occupancy_ecf_pct=ro_ecf,
        occupancy_csf_pct=ro_csf,
        ps_bbb_ml_h=ss["ps_bbb_ml_h"],
        cl_efflux_ml_h=ss["cl_efflux_ml_h"],
        cl_uptake_ml_h=ss["cl_uptake_ml_h"],
        kpuu_ecf_ss=ss["kpuu_ecf_ss"],
        kpuu_icf_ss=ss["kpuu_icf_ss"],
        kpuu_csf_ss=ss["kpuu_csf_ss"],
        kp_brain_total_ss=ss["kp_brain_total_ss"],
        csf_to_ecf_ratio_ss=ss["csf_to_ecf_ratio_ss"],
        peak_cu_ecf_nm=float(np.max(cu_ecf_arr)),
        peak_occupancy_pct=float(np.max(ro_ecf)),
        auc_ecf_over_plasma=float(auc_ecf / max(auc_p, 1e-12)),
    )


class LeiCNSSteadyStateLaw:
    """Closed-form Hammarlund-Udenaes / LeiCNS-PK3.0 steady-state log10(Kp,uu) equation."""

    @staticmethod
    def evaluate(
        er_pgp: float = 1.0,
        er_bcrp: float = 1.0,
        er_oat3: float = 1.0,
        ps_passive_rel: float = 1.0,
        uptake_hoc_index: float = 0.0,
        c0: float = 0.0,
        a_pgp: float = 0.45,
        a_bcrp: float = 0.30,
        a_oat3: float = 0.25,
        a_bulk: float = 0.15,
        a_uptake: float = 1.50,
    ) -> float:
        """Compute steady-state log10(Kp,uu,brain) from active efflux, passive PS, and uptake."""
        ex_pgp = max(0.0, float(er_pgp) - 1.0)
        ex_bcrp = max(0.0, float(er_bcrp) - 1.0)
        ex_oat3 = max(0.0, float(er_oat3) - 1.0)
        ps = max(0.02, float(ps_passive_rel))
        numer = 1.0 + a_uptake * max(0.0, float(uptake_hoc_index))
        denom = 1.0 + (a_pgp * ex_pgp + a_bcrp * ex_bcrp + a_oat3 * ex_oat3) / (ps ** 0.5) + a_bulk / ps
        return float(c0 + math.log10(numer) - math.log10(denom))
