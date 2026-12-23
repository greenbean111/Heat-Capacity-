"""Closed-loop empirical laboratory calibration and calorimeter pass-temperature predictor."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from data.salts_db import SaltSpec
from physics.electrolyte import (
    _GL5_NODES,
    _GL5_WEIGHTS,
    integrate_solution_heat_j,
    pure_water_cp_j_g_k,
)
from physics.solver import (
    ForwardResult,
    InverseDesignResult,
    simulate_forward,
    solve_target_mass,
)


@dataclass(frozen=True)
class MixingTrial:
    """Single hot/cold water mixing trial for determining calorimeter constant C_cal."""

    m_cold_g: float
    t_cold_c: float
    m_hot_g: float
    t_hot_c: float
    t_mix_c: float


@dataclass(frozen=True)
class CalorimeterCalibrationResult:
    """Result of calorimeter heat capacity calibration across one or more mixing trials."""

    trial_c_cal_j_k: tuple[float, ...]
    c_cal_mean_j_k: float
    c_cal_std_j_k: float


@dataclass(frozen=True)
class EffectiveEnthalpyResult:
    """Empirically extracted dissolution enthalpy from a real calorimeter trial."""

    salt_key: str
    m_test_g: float
    m_dissolved_g: float
    m_water_g: float
    t_initial_c: float
    t_peak_c: float
    c_cal_j_k: float
    q_total_j: float
    q_per_g_eff_j_g: float
    delta_h_eff_j_g: float
    delta_h_eff_kj_mol: float
    delta_h_nist_kj_mol: float
    deviation_from_nist_pct: float


@dataclass(frozen=True)
class CalibratedDesignResult:
    """Calibrated mass result using empirical ΔH_eff and calorimeter pass prediction."""

    design: InverseDesignResult
    calorimeter_verification: ForwardResult | None
    c_cal_j_k: float
    delta_t_cal_pass_c: float | None
    t_cal_pass_final_c: float | None


def _integrate_pure_water_heat_j(mass_g: float, t_start_c: float, t_end_c: float) -> float:
    """Integrate m * c_p,w(T) dT using 5-point Gauss-Legendre quadrature."""
    dt = float(t_end_c) - float(t_start_c)
    if abs(dt) < 1e-12:
        return 0.0
    mid = 0.5 * (float(t_start_c) + float(t_end_c))
    half = 0.5 * dt
    cp_avg = sum(
        0.5 * float(w) * pure_water_cp_j_g_k(mid + half * float(n))
        for n, w in zip(_GL5_NODES, _GL5_WEIGHTS)
    )
    return float(mass_g) * cp_avg * dt


def calibrate_calorimeter(trials: list[MixingTrial]) -> CalorimeterCalibrationResult:
    """Compute coffee-cup calorimeter constant C_cal (J/°C) from hot/cold water mixing."""
    if not trials:
        raise ValueError("At least one mixing trial is required to calibrate C_cal.")

    c_vals: list[float] = []
    for idx, tr in enumerate(trials):
        dt_cold = tr.t_mix_c - tr.t_cold_c
        if dt_cold <= 0.0:
            raise ValueError(
                f"Trial {idx + 1}: T_mix ({tr.t_mix_c} °C) must be > T_cold ({tr.t_cold_c} °C)."
            )
        if tr.t_hot_c <= tr.t_mix_c:
            raise ValueError(
                f"Trial {idx + 1}: T_hot ({tr.t_hot_c} °C) must be > T_mix ({tr.t_mix_c} °C)."
            )
        q_hot_released = -_integrate_pure_water_heat_j(tr.m_hot_g, tr.t_hot_c, tr.t_mix_c)
        q_cold_absorbed = _integrate_pure_water_heat_j(tr.m_cold_g, tr.t_cold_c, tr.t_mix_c)
        c_cal = (q_hot_released - q_cold_absorbed) / dt_cold
        c_vals.append(float(c_cal))

    arr = np.asarray(c_vals, dtype=float)
    std_val = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
    return CalorimeterCalibrationResult(
        trial_c_cal_j_k=tuple(c_vals),
        c_cal_mean_j_k=float(np.mean(arr)),
        c_cal_std_j_k=std_val,
    )


def extract_effective_enthalpy(
    salt: SaltSpec,
    m_test_g: float,
    m_water_g: float,
    t_initial_c: float,
    t_peak_c: float,
    c_cal_j_k: float,
) -> EffectiveEnthalpyResult:
    """Back-calculate stockroom effective enthalpy ΔH_eff from a real calorimeter trial."""
    if m_test_g <= 0.0:
        raise ValueError("Test salt mass m_test_g must be positive.")

    m_max = salt.max_dissolved_added_mass_g(m_water_g, t_peak_c)
    m_diss = min(float(m_test_g), m_max)
    m_exc = max(0.0, float(m_test_g) - m_diss)

    q_soln_j, _ = integrate_solution_heat_j(
        salt=salt,
        m_water_initial_g=m_water_g,
        m_salt_dissolved_g=m_diss,
        t_initial_c=t_initial_c,
        t_final_c=t_peak_c,
        m_excess_solid_g=m_exc,
    )
    q_cal_j = float(c_cal_j_k) * (float(t_peak_c) - float(t_initial_c))
    q_total_j = q_soln_j + q_cal_j

    q_per_g_eff = q_total_j / m_diss
    delta_h_eff_j_g = -q_per_g_eff
    delta_h_eff_kj_mol = (delta_h_eff_j_g * salt.molar_mass_g_mol) / 1000.0
    delta_h_nist = salt.delta_h_soln_nist_kj_mol
    dev_pct = ((delta_h_eff_kj_mol - delta_h_nist) / abs(delta_h_nist)) * 100.0

    return EffectiveEnthalpyResult(
        salt_key=salt.key,
        m_test_g=float(m_test_g),
        m_dissolved_g=m_diss,
        m_water_g=float(m_water_g),
        t_initial_c=float(t_initial_c),
        t_peak_c=float(t_peak_c),
        c_cal_j_k=float(c_cal_j_k),
        q_total_j=q_total_j,
        q_per_g_eff_j_g=q_per_g_eff,
        delta_h_eff_j_g=delta_h_eff_j_g,
        delta_h_eff_kj_mol=delta_h_eff_kj_mol,
        delta_h_nist_kj_mol=delta_h_nist,
        deviation_from_nist_pct=dev_pct,
    )


def predict_calorimeter_pass_temp(
    salt: SaltSpec,
    m_designed_g: float,
    water_volume_ml: float,
    t_initial_c: float,
    c_cal_j_k: float,
    m_container_g: float = 0.0,
    cp_container_j_g_k: float = 2.3,
    delta_h_eff_j_g: float | None = None,
) -> ForwardResult:
    """Predict exact ΔT_cal_pass when verifying mass inside a calorimeter of C_cal."""
    return simulate_forward(
        salt=salt,
        m_added_g=m_designed_g,
        m_water_initial_g=float(water_volume_ml),
        t_initial_c=t_initial_c,
        c_cal_j_k=c_cal_j_k,
        m_container_g=m_container_g,
        cp_container_j_g_k=cp_container_j_g_k,
        delta_h_eff_j_g=delta_h_eff_j_g,
    )


def solve_calibrated_mass(
    salt: SaltSpec,
    water_volume_ml: float,
    t_initial_c: float,
    target_delta_t_c: float,
    c_cal_j_k: float,
    eff_enthalpy: EffectiveEnthalpyResult | None = None,
    m_container_g: float = 0.0,
    cp_container_j_g_k: float = 2.3,
) -> CalibratedDesignResult:
    """Solve for target salt mass (using ΔH_eff if provided) and predict ΔT_cal_pass."""
    dh_eff_j_g = eff_enthalpy.delta_h_eff_j_g if eff_enthalpy is not None else None
    design = solve_target_mass(
        salt=salt,
        water_volume_ml=water_volume_ml,
        t_initial_c=t_initial_c,
        target_delta_t_c=target_delta_t_c,
        m_container_g=m_container_g,
        cp_container_j_g_k=cp_container_j_g_k,
        delta_h_eff_j_g=dh_eff_j_g,
    )

    if design.required_mass_g is None:
        return CalibratedDesignResult(
            design=design,
            calorimeter_verification=None,
            c_cal_j_k=float(c_cal_j_k),
            delta_t_cal_pass_c=None,
            t_cal_pass_final_c=None,
        )

    verif = predict_calorimeter_pass_temp(
        salt=salt,
        m_designed_g=design.required_mass_g,
        water_volume_ml=water_volume_ml,
        t_initial_c=t_initial_c,
        c_cal_j_k=c_cal_j_k,
        m_container_g=m_container_g,
        cp_container_j_g_k=cp_container_j_g_k,
        delta_h_eff_j_g=dh_eff_j_g,
    )
    return CalibratedDesignResult(
        design=design,
        calorimeter_verification=verif,
        c_cal_j_k=float(c_cal_j_k),
        delta_t_cal_pass_c=verif.delta_t_c,
        t_cal_pass_final_c=verif.t_final_c,
    )
