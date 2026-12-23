"""Coupled forward equilibrium simulator, inverse root-finding solver, and model comparator."""

from __future__ import annotations

from dataclasses import dataclass
from scipy.optimize import brentq

from data.salts_db import SaltSpec
from physics.electrolyte import (
    ThermalInertiaBreakdown,
    integrate_solution_heat_j,
    thermal_inertia_breakdown,
)

WATER_CP_AP_NAIVE_J_G_K: float = 4.184


@dataclass(frozen=True)
class ForwardResult:
    """Equilibrium outcome of dissolving m_added_g of salt in m_water_initial_g."""

    salt_key: str
    m_added_g: float
    m_water_initial_g: float
    m_dissolved_g: float
    m_excess_solid_g: float
    is_saturated: bool
    t_initial_c: float
    t_final_c: float
    delta_t_c: float
    q_dissolution_j: float
    avg_cp_soln_j_g_k: float
    breakdown: ThermalInertiaBreakdown
    c_cal_j_k: float
    c_container_j_k: float
    c_dead_solid_j_k: float


@dataclass(frozen=True)
class ModelComparison:
    """Side-by-side comparison of Laliberté electrolyte model vs. pure-water cp approximations."""

    physics_mass_g: float | None
    physics_c_soln_j_k: float
    naive_total_mass_g: float | None
    naive_total_c_soln_j_k: float | None
    naive_mass_pct_diff: float | None
    naive_inertia_pct_diff: float | None
    water_only_mass_g: float
    water_only_c_soln_j_k: float
    water_only_mass_pct_diff: float | None
    water_only_inertia_pct_diff: float | None


@dataclass(frozen=True)
class InverseDesignResult:
    """Result of solving for the required salt mass to hit target_delta_t_c."""

    salt_key: str
    water_volume_ml: float
    t_initial_c: float
    target_delta_t_c: float
    target_final_c: float
    solubility_limited: bool
    max_dissolvable_mass_g: float
    max_achievable_delta_t_c: float
    required_mass_g: float | None
    forward_at_solution: ForwardResult
    ap_comparison: ModelComparison
    used_effective_enthalpy: bool
    enthalpy_j_g_used: float


def _q_released_per_g(salt: SaltSpec, delta_h_eff_j_g: float | None) -> float:
    """Return heat released to system per gram of dissolved salt (J/g).

    Positive for exothermic dissolution, negative for endothermic dissolution.
    Note: delta_h_eff_j_g follows thermodynamic ΔH convention (negative = exothermic).
    """
    dh_j_g = salt.delta_h_soln_j_g if delta_h_eff_j_g is None else float(delta_h_eff_j_g)
    return -dh_j_g


def simulate_forward(
    salt: SaltSpec,
    m_added_g: float,
    m_water_initial_g: float,
    t_initial_c: float,
    c_cal_j_k: float = 0.0,
    m_container_g: float = 0.0,
    cp_container_j_g_k: float = 2.3,
    delta_h_eff_j_g: float | None = None,
) -> ForwardResult:
    """Solve self-consistently for (m_dissolved, T_f) given added salt mass.

    Accounts for temperature-dependent solubility S(T_f), undissolved solid dead
    thermal inertia, thermo Laliberté c_p(w, T) integrated via 5-pt Gauss-Legendre,
    optional container heat capacity, and optional calorimeter heat capacity C_cal.
    """
    m_add = max(0.0, float(m_added_g))
    m_w = float(m_water_initial_g)
    t_i = float(t_initial_c)
    q_per_g = _q_released_per_g(salt, delta_h_eff_j_g)

    if m_add <= 1e-12:
        bd = thermal_inertia_breakdown(salt, m_w, 0.0, t_i)
        return ForwardResult(
            salt_key=salt.key,
            m_added_g=0.0,
            m_water_initial_g=m_w,
            m_dissolved_g=0.0,
            m_excess_solid_g=0.0,
            is_saturated=False,
            t_initial_c=t_i,
            t_final_c=t_i,
            delta_t_c=0.0,
            q_dissolution_j=0.0,
            avg_cp_soln_j_g_k=bd.cp_soln_j_g_k,
            breakdown=bd,
            c_cal_j_k=float(c_cal_j_k),
            c_container_j_k=float(m_container_g) * float(cp_container_j_g_k),
            c_dead_solid_j_k=0.0,
        )

    def energy_residual(t_f: float) -> float:
        m_max = salt.max_dissolved_added_mass_g(m_w, t_f)
        m_diss = min(m_add, m_max)
        m_exc = max(0.0, m_add - m_diss)

        q_needed, _ = integrate_solution_heat_j(
            salt=salt,
            m_water_initial_g=m_w,
            m_salt_dissolved_g=m_diss,
            t_initial_c=t_i,
            t_final_c=t_f,
            m_excess_solid_g=m_exc,
            m_container_g=m_container_g,
            cp_container_j_g_k=cp_container_j_g_k,
        )
        q_cal = float(c_cal_j_k) * (t_f - t_i)
        q_released = m_diss * q_per_g
        return (q_needed + q_cal) - q_released

    # Dynamically bracket root around t_i
    t_low = t_i - 60.0
    t_high = t_i + 100.0
    while t_low > -250.0 and energy_residual(t_low) > 0.0:
        t_low -= 60.0
    while t_high < 500.0 and energy_residual(t_high) < 0.0:
        t_high += 80.0
    t_final_c = float(brentq(energy_residual, t_low, t_high, xtol=1e-6, rtol=1e-8))

    m_max_final = salt.max_dissolved_added_mass_g(m_w, t_final_c)
    is_sat = m_add > m_max_final + 1e-9
    m_diss_final = min(m_add, m_max_final)
    m_exc_final = max(0.0, m_add - m_diss_final)
    q_diss_j = m_diss_final * q_per_g

    _, avg_cp = integrate_solution_heat_j(
        salt=salt,
        m_water_initial_g=m_w,
        m_salt_dissolved_g=m_diss_final,
        t_initial_c=t_i,
        t_final_c=t_final_c,
        m_excess_solid_g=m_exc_final,
        m_container_g=m_container_g,
        cp_container_j_g_k=cp_container_j_g_k,
    )
    t_mid = 0.5 * (t_i + t_final_c)
    bd = thermal_inertia_breakdown(salt, m_w, m_diss_final, t_mid)

    return ForwardResult(
        salt_key=salt.key,
        m_added_g=m_add,
        m_water_initial_g=m_w,
        m_dissolved_g=m_diss_final,
        m_excess_solid_g=m_exc_final,
        is_saturated=is_sat,
        t_initial_c=t_i,
        t_final_c=t_final_c,
        delta_t_c=t_final_c - t_i,
        q_dissolution_j=q_diss_j,
        avg_cp_soln_j_g_k=avg_cp,
        breakdown=bd,
        c_cal_j_k=float(c_cal_j_k),
        c_container_j_k=float(m_container_g) * float(cp_container_j_g_k),
        c_dead_solid_j_k=m_exc_final * salt.solid_cp_j_g_k,
    )


def compare_ap_models(
    salt: SaltSpec,
    m_water_initial_g: float,
    target_delta_t_c: float,
    physics_mass_g: float | None,
    physics_c_soln_j_k: float,
    delta_h_eff_j_g: float | None = None,
) -> ModelComparison:
    """Compare Laliberté solution mass and thermal inertia against pure-water cp approximations."""
    q_per_g = _q_released_per_g(salt, delta_h_eff_j_g)
    dt = float(target_delta_t_c)
    m_w = float(m_water_initial_g)

    # Model 3: Water-only model: m_s * q_per_g = m_w * 4.184 * dT
    water_only_mass = (m_w * WATER_CP_AP_NAIVE_J_G_K * dt) / q_per_g
    water_only_c = m_w * WATER_CP_AP_NAIVE_J_G_K

    # Model 2: Water-and-mass model: m_s * q_per_g = (m_w + m_s) * 4.184 * dT
    denom = q_per_g - WATER_CP_AP_NAIVE_J_G_K * dt
    if (q_per_g > 0 and denom > 1e-9) or (q_per_g < 0 and denom < -1e-9):
        naive_mass: float | None = (m_w * WATER_CP_AP_NAIVE_J_G_K * dt) / denom
        naive_c: float | None = (m_w + naive_mass) * WATER_CP_AP_NAIVE_J_G_K
    else:
        naive_mass = None
        naive_c = None

    def pct_diff(model_val: float | None, ref_val: float | None) -> float | None:
        if model_val is None or ref_val is None or abs(ref_val) < 1e-12:
            return None
        return ((model_val - ref_val) / ref_val) * 100.0

    return ModelComparison(
        physics_mass_g=physics_mass_g,
        physics_c_soln_j_k=physics_c_soln_j_k,
        naive_total_mass_g=naive_mass,
        naive_total_c_soln_j_k=naive_c,
        naive_mass_pct_diff=pct_diff(naive_mass, physics_mass_g),
        naive_inertia_pct_diff=pct_diff(naive_c, physics_c_soln_j_k),
        water_only_mass_g=water_only_mass,
        water_only_c_soln_j_k=water_only_c,
        water_only_mass_pct_diff=pct_diff(water_only_mass, physics_mass_g),
        water_only_inertia_pct_diff=pct_diff(water_only_c, physics_c_soln_j_k),
    )


def solve_target_mass(
    salt: SaltSpec,
    water_volume_ml: float,
    t_initial_c: float,
    target_delta_t_c: float,
    m_container_g: float = 0.0,
    cp_container_j_g_k: float = 2.3,
    delta_h_eff_j_g: float | None = None,
) -> InverseDesignResult:
    """Inverse root-finding solver for required salt mass to achieve target_delta_t_c.

    Automatically detects if the salt hits its solubility ceiling at T_target.
    """
    m_w = float(water_volume_ml)  # 1.00 g/mL water density basis
    t_i = float(t_initial_c)
    dt_target = float(target_delta_t_c)
    t_target = t_i + dt_target

    dh_j_g = salt.delta_h_soln_j_g if delta_h_eff_j_g is None else float(delta_h_eff_j_g)
    q_per_g = -dh_j_g
    if dt_target * q_per_g <= 0.0:
        raise ValueError(
            f"Sign mismatch: {salt.formula} has ΔH_soln={dh_j_g:.1f} J/g, "
            f"which cannot produce ΔT={dt_target:+.1f} °C."
        )

    m_sat = salt.max_dissolved_added_mass_g(m_w, t_target)
    if not float("-inf") < m_sat < float("inf"):
        # Miscible hydrate fallback upper bound
        m_sat = 10.0 * m_w

    sat_forward = simulate_forward(
        salt=salt,
        m_added_g=m_sat,
        m_water_initial_g=m_w,
        t_initial_c=t_i,
        c_cal_j_k=0.0,
        m_container_g=m_container_g,
        cp_container_j_g_k=cp_container_j_g_k,
        delta_h_eff_j_g=delta_h_eff_j_g,
    )

    if abs(sat_forward.delta_t_c) + 1e-6 < abs(dt_target):
        ap_comp = compare_ap_models(
            salt=salt,
            m_water_initial_g=m_w,
            target_delta_t_c=dt_target,
            physics_mass_g=None,
            physics_c_soln_j_k=sat_forward.breakdown.c_total_j_k,
            delta_h_eff_j_g=delta_h_eff_j_g,
        )
        return InverseDesignResult(
            salt_key=salt.key,
            water_volume_ml=float(water_volume_ml),
            t_initial_c=t_i,
            target_delta_t_c=dt_target,
            target_final_c=t_target,
            solubility_limited=True,
            max_dissolvable_mass_g=m_sat,
            max_achievable_delta_t_c=sat_forward.delta_t_c,
            required_mass_g=None,
            forward_at_solution=sat_forward,
            ap_comparison=ap_comp,
            used_effective_enthalpy=(delta_h_eff_j_g is not None),
            enthalpy_j_g_used=dh_j_g,
        )

    def dt_residual(m_guess: float) -> float:
        res = simulate_forward(
            salt=salt,
            m_added_g=m_guess,
            m_water_initial_g=m_w,
            t_initial_c=t_i,
            c_cal_j_k=0.0,
            m_container_g=m_container_g,
            cp_container_j_g_k=cp_container_j_g_k,
            delta_h_eff_j_g=delta_h_eff_j_g,
        )
        return res.delta_t_c - dt_target

    m_req = float(brentq(dt_residual, 1e-6, m_sat, xtol=1e-6, rtol=1e-8))
    sol_forward = simulate_forward(
        salt=salt,
        m_added_g=m_req,
        m_water_initial_g=m_w,
        t_initial_c=t_i,
        c_cal_j_k=0.0,
        m_container_g=m_container_g,
        cp_container_j_g_k=cp_container_j_g_k,
        delta_h_eff_j_g=delta_h_eff_j_g,
    )
    ap_comp = compare_ap_models(
        salt=salt,
        m_water_initial_g=m_w,
        target_delta_t_c=dt_target,
        physics_mass_g=m_req,
        physics_c_soln_j_k=sol_forward.breakdown.c_total_j_k,
        delta_h_eff_j_g=delta_h_eff_j_g,
    )

    return InverseDesignResult(
        salt_key=salt.key,
        water_volume_ml=float(water_volume_ml),
        t_initial_c=t_i,
        target_delta_t_c=dt_target,
        target_final_c=t_target,
        solubility_limited=False,
        max_dissolvable_mass_g=m_sat,
        max_achievable_delta_t_c=sat_forward.delta_t_c,
        required_mass_g=m_req,
        forward_at_solution=sol_forward,
        ap_comparison=ap_comp,
        used_effective_enthalpy=(delta_h_eff_j_g is not None),
        enthalpy_j_g_used=dh_j_g,
    )


def sweep_water_volume(
    salt: SaltSpec,
    volumes_ml: list[float],
    t_initial_c: float,
    target_delta_t_c: float,
    m_container_g: float = 0.0,
    cp_container_j_g_k: float = 2.3,
    delta_h_eff_j_g: float | None = None,
) -> list[InverseDesignResult]:
    """Sweep water volumes and return InverseDesignResult for each volume."""
    return [
        solve_target_mass(
            salt=salt,
            water_volume_ml=vol,
            t_initial_c=t_initial_c,
            target_delta_t_c=target_delta_t_c,
            m_container_g=m_container_g,
            cp_container_j_g_k=cp_container_j_g_k,
            delta_h_eff_j_g=delta_h_eff_j_g,
        )
        for vol in volumes_ml
    ]
