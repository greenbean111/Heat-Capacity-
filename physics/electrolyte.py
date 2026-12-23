"""Aqueous electrolyte heat capacity and thermal inertia model.

Uses the empirically fitted Laliberté (2009) correlation via `thermo.electrochem.Laliberte_heat_capacity`,
handles hydrate water release into bulk water, performs 5-point Gauss-Legendre temperature
quadrature, and computes the weighted thermal-inertia decomposition.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from thermo.electrochem import Laliberte_heat_capacity

from data.salts_db import SALTS_DB, SaltSpec

KELVIN_OFFSET: float = 273.15
# Precompute 5-point Gauss-Legendre nodes and weights on [-1, 1]
_GL5_NODES, _GL5_WEIGHTS = np.polynomial.legendre.leggauss(5)


@dataclass(frozen=True)
class SolutionComposition:
    """Resolved solution masses accounting for hydrate crystal water."""

    m_water_initial_g: float
    m_salt_dissolved_g: float
    m_anhydrous_g: float
    m_crystal_water_g: float
    m_total_water_g: float
    m_solution_g: float
    w_anhydrous: float


@dataclass(frozen=True)
class ThermalInertiaBreakdown:
    """Decomposition of solution heat capacity into bulk water and apparent ion terms."""

    temp_c: float
    w_anhydrous: float
    cp_water_j_g_k: float
    cp_soln_j_g_k: float
    c_total_j_k: float
    c_water_j_k: float
    c_salt_app_j_k: float
    cp_salt_app_j_g_k: float
    phi_cp_j_mol_k: float


def validate_thermo_database(salts: dict[str, SaltSpec] | None = None) -> dict[str, float]:
    """Verify at startup that pure water and every salt CASRN are supported by `thermo`.

    Returns a mapping of salt key -> test cp_soln at 25.0 °C and w=0.10 (J/(g·°C)).
    """
    t_test_k = 25.0 + KELVIN_OFFSET
    cp_water = Laliberte_heat_capacity(t_test_k, [], []) / 1000.0
    if not (4.10 <= cp_water <= 4.25):
        raise RuntimeError(
            f"Pure water baseline validation failed: got {cp_water:.4f} J/(g·°C) at 25 °C."
        )

    target_salts = salts if salts is not None else SALTS_DB
    results: dict[str, float] = {"H2O": cp_water}
    for key, spec in target_salts.items():
        try:
            cp_val = Laliberte_heat_capacity(t_test_k, [0.10], [spec.cas_anhydrous]) / 1000.0
        except Exception as exc:
            raise RuntimeError(
                f"Salt '{key}' (CAS {spec.cas_anhydrous}) is not supported by thermo Laliberte model."
            ) from exc
        if not np.isfinite(cp_val) or cp_val <= 0.0:
            raise RuntimeError(
                f"Salt '{key}' returned invalid heat capacity {cp_val} from thermo."
            )
        results[key] = float(cp_val)
    return results


def resolve_solution_composition(
    salt: SaltSpec,
    m_water_initial_g: float,
    m_salt_dissolved_g: float,
) -> SolutionComposition:
    """Convert weighed dissolved salt mass to anhydrous mass fraction and total water mass."""
    m_diss = max(0.0, float(m_salt_dissolved_g))
    m_anh = m_diss * salt.anhydrous_mass_fraction
    m_cryst_w = m_diss * salt.hydrate_water_mass_fraction
    m_total_w = float(m_water_initial_g) + m_cryst_w
    m_soln = m_total_w + m_anh
    w_anh = (m_anh / m_soln) if m_soln > 0.0 else 0.0
    return SolutionComposition(
        m_water_initial_g=float(m_water_initial_g),
        m_salt_dissolved_g=m_diss,
        m_anhydrous_g=m_anh,
        m_crystal_water_g=m_cryst_w,
        m_total_water_g=m_total_w,
        m_solution_g=m_soln,
        w_anhydrous=w_anh,
    )


def _clamp_t_kelvin(temp_c: float) -> float:
    """Clamp temperature in K to the valid Laliberté aqueous correlation domain [-20 °C, 140 °C]."""
    t_k = float(temp_c) + KELVIN_OFFSET
    return min(413.15, max(253.15, t_k))


def pure_water_cp_j_g_k(temp_c: float) -> float:
    """Specific heat capacity of pure liquid water in J/(g·°C) via Laliberte_heat_capacity."""
    t_k = _clamp_t_kelvin(temp_c)
    return float(Laliberte_heat_capacity(t_k, [], []) / 1000.0)


def solution_cp_j_g_k(salt: SaltSpec, w_anhydrous: float, temp_c: float) -> float:
    """Specific heat capacity of aqueous electrolyte solution in J/(g·°C).

    Uses thermo's Laliberté (2009) model with anhydrous mass fraction w_anhydrous.
    """
    if w_anhydrous <= 1e-12:
        return pure_water_cp_j_g_k(temp_c)
    t_k = _clamp_t_kelvin(temp_c)
    cp_j_kg_k = Laliberte_heat_capacity(t_k, [float(w_anhydrous)], [salt.cas_anhydrous])
    return float(cp_j_kg_k / 1000.0)


def thermal_inertia_breakdown(
    salt: SaltSpec,
    m_water_initial_g: float,
    m_salt_dissolved_g: float,
    temp_c: float,
) -> ThermalInertiaBreakdown:
    """Compute C_soln = C_water + C_salt_app and apparent molar heat capacity φ_Cp."""
    comp = resolve_solution_composition(salt, m_water_initial_g, m_salt_dissolved_g)
    cp_w = pure_water_cp_j_g_k(temp_c)
    cp_soln = solution_cp_j_g_k(salt, comp.w_anhydrous, temp_c)

    c_total = comp.m_solution_g * cp_soln
    c_water = comp.m_total_water_g * cp_w
    c_salt_app = c_total - c_water

    if comp.m_anhydrous_g > 1e-12:
        cp_salt_app = c_salt_app / comp.m_anhydrous_g
        phi_cp = cp_salt_app * salt.molar_mass_anhydrous_g_mol
    else:
        cp_salt_app = 0.0
        phi_cp = 0.0

    return ThermalInertiaBreakdown(
        temp_c=float(temp_c),
        w_anhydrous=comp.w_anhydrous,
        cp_water_j_g_k=cp_w,
        cp_soln_j_g_k=cp_soln,
        c_total_j_k=c_total,
        c_water_j_k=c_water,
        c_salt_app_j_k=c_salt_app,
        cp_salt_app_j_g_k=cp_salt_app,
        phi_cp_j_mol_k=phi_cp,
    )


def integrate_solution_heat_j(
    salt: SaltSpec,
    m_water_initial_g: float,
    m_salt_dissolved_g: float,
    t_initial_c: float,
    t_final_c: float,
    m_excess_solid_g: float = 0.0,
    m_container_g: float = 0.0,
    cp_container_j_g_k: float = 2.3,
) -> tuple[float, float]:
    """Integrate total thermal energy (J) required to shift system from t_initial_c to t_final_c.

    Uses 5-point Gauss-Legendre quadrature over [t_initial_c, t_final_c].
    Returns (q_system_j, avg_cp_soln_j_g_k) where q_system_j is signed:
    positive for heating (t_final_c > t_initial_c), negative for cooling.
    """
    comp = resolve_solution_composition(salt, m_water_initial_g, m_salt_dissolved_g)
    dt = float(t_final_c) - float(t_initial_c)
    if abs(dt) < 1e-12:
        cp_mid = solution_cp_j_g_k(salt, comp.w_anhydrous, float(t_initial_c))
        return 0.0, cp_mid

    half_dt = 0.5 * dt
    mid_t = 0.5 * (float(t_initial_c) + float(t_final_c))
    cp_soln_avg = 0.0
    for node, weight in zip(_GL5_NODES, _GL5_WEIGHTS):
        t_sample = mid_t + half_dt * float(node)
        cp_soln_avg += 0.5 * float(weight) * solution_cp_j_g_k(salt, comp.w_anhydrous, t_sample)

    c_soln_eff = comp.m_solution_g * cp_soln_avg
    c_dead_solid = max(0.0, float(m_excess_solid_g)) * salt.solid_cp_j_g_k
    c_cont = max(0.0, float(m_container_g)) * float(cp_container_j_g_k)

    q_total = (c_soln_eff + c_dead_solid + c_cont) * dt
    return q_total, cp_soln_avg
