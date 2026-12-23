"""Diagnostic plotting utilities for aqueous electrolyte calorimetry."""

from __future__ import annotations

from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from data.salts_db import SaltSpec
from physics.electrolyte import pure_water_cp_j_g_k, solution_cp_j_g_k
from physics.solver import (
    WATER_CP_AP_NAIVE_J_G_K,
    simulate_forward,
    sweep_water_volume,
)


def plot_cp_vs_wt_percent(
    salts: list[SaltSpec],
    output_path: Path,
    temp_c: float = 25.0,
    max_wt_pct: float = 40.0,
) -> Path:
    """Plot specific heat capacity c_p (J/(g·°C)) vs. anhydrous solute wt%."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    wt_pcts = np.linspace(0.0, max_wt_pct, 81)
    fig, ax = plt.subplots(figsize=(8.5, 5.2), dpi=150)

    seen_cas: set[str] = set()
    for salt in salts:
        if salt.cas_anhydrous in seen_cas:
            continue
        seen_cas.add(salt.cas_anhydrous)
        s_max_wt = (
            salt.solubility_anhydrous_g_per_100g(temp_c)
            / (100.0 + salt.solubility_anhydrous_g_per_100g(temp_c))
        ) * 100.0
        valid_wt = wt_pcts[wt_pcts <= min(max_wt_pct, s_max_wt)]
        cps = [solution_cp_j_g_k(salt, w / 100.0, temp_c) for w in valid_wt]
        ax.plot(valid_wt, cps, linewidth=2.0, label=f"{salt.formula} (anhydrous basis)")

    cp_w = pure_water_cp_j_g_k(temp_c)
    ax.axhline(
        cp_w,
        color="gray",
        linestyle="--",
        linewidth=1.2,
        label=f"Pure H2O ({cp_w:.4f} J/g·°C at {temp_c:.1f} °C)",
    )
    ax.set_title(f"Laliberté (2009) Aqueous Electrolyte Specific Heat at {temp_c:.1f} °C")
    ax.set_xlabel("Anhydrous Solute Mass Fraction (wt%)")
    ax.set_ylabel("Solution Specific Heat Capacity $c_p$ (J / (g·°C))")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=9)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)
    return output_path


def plot_delta_t_vs_mass(
    salt: SaltSpec,
    water_volume_ml: float,
    t_initial_c: float,
    target_delta_t_c: float,
    output_path: Path,
    delta_h_eff_j_g: float | None = None,
    x_lim: tuple[float, float] | None = None,
    y_lim: tuple[float, float] | None = None,
) -> Path:
    """Plot ΔT vs. added salt mass with solubility wall and Water-and-Mass / Water-Only overlays."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    m_w = float(water_volume_ml)
    t_target = t_initial_c + target_delta_t_c
    m_sat_target = salt.max_dissolved_added_mass_g(m_w, t_target)
    if x_lim is not None:
        m_min_plot, m_max_plot = float(x_lim[0]), float(x_lim[1])
    else:
        m_min_plot = 0.0
        if not np.isfinite(m_sat_target) or m_sat_target > 5.0 * m_w:
            m_max_plot = 1.5 * m_w
        else:
            m_max_plot = max(m_sat_target * 1.35, 0.5 * m_w)

    masses = np.linspace(m_min_plot, m_max_plot, 80)
    dt_physics = [
        simulate_forward(
            salt=salt,
            m_added_g=float(m),
            m_water_initial_g=m_w,
            t_initial_c=t_initial_c,
            delta_h_eff_j_g=delta_h_eff_j_g,
        ).delta_t_c
        for m in masses
    ]

    dh_j_g = salt.delta_h_soln_j_g if delta_h_eff_j_g is None else float(delta_h_eff_j_g)
    q_per_g = -dh_j_g
    dt_naive = [(m * q_per_g) / ((m_w + m) * WATER_CP_AP_NAIVE_J_G_K) for m in masses]
    dt_water_only = [(m * q_per_g) / (m_w * WATER_CP_AP_NAIVE_J_G_K) for m in masses]

    fig, ax = plt.subplots(figsize=(8.5, 5.2), dpi=150)
    ax.plot(masses, dt_physics, linewidth=2.3, color="#1f77b4", label="Physics Model (Laliberté + Solubility)")
    ax.plot(masses, dt_naive, linestyle="--", linewidth=1.6, color="#ff7f0e", label="Water and Mass (m_w+m_s, 4.184)")
    ax.plot(masses, dt_water_only, linestyle=":", linewidth=1.6, color="#2ca02c", label="Water Only (m_w, 4.184)")

    ax.axhline(target_delta_t_c, color="black", linestyle="-.", linewidth=1.2, label=f"Target ΔT = {target_delta_t_c:+.1f} °C")

    if np.isfinite(m_sat_target) and m_min_plot <= m_sat_target <= m_max_plot:
        ax.axvline(
            m_sat_target,
            color="#d62728",
            linestyle="--",
            linewidth=1.5,
            label=f"Solubility Limit at {t_target:.1f} °C ({m_sat_target:.2f} g)",
        )
        ax.axvspan(m_sat_target, m_max_plot, color="#d62728", alpha=0.08)

    if x_lim is not None:
        ax.set_xlim(x_lim)
    if y_lim is not None:
        ax.set_ylim(y_lim)

    ax.set_title(f"{salt.formula} in {water_volume_ml:.1f} mL H2O ($T_i = {t_initial_c:.1f}$ °C): ΔT vs. Added Mass")
    ax.set_xlabel(f"Added {salt.formula} Mass (g)")
    ax.set_ylabel("Equilibrium Temperature Change ΔT (°C)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)
    return output_path


def plot_volume_sweep(
    salt: SaltSpec,
    volumes_ml: list[float],
    t_initial_c: float,
    target_delta_t_c: float,
    output_path: Path,
    delta_h_eff_j_g: float | None = None,
) -> Path:
    """Plot water volume sweep showing solubility feasibility and required salt mass."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    results = sweep_water_volume(
        salt=salt,
        volumes_ml=volumes_ml,
        t_initial_c=t_initial_c,
        target_delta_t_c=target_delta_t_c,
        delta_h_eff_j_g=delta_h_eff_j_g,
    )

    vols = [r.water_volume_ml for r in results]
    max_dts = [r.max_achievable_delta_t_c for r in results]
    req_masses = [r.required_mass_g if r.required_mass_g is not None else np.nan for r in results]
    naive_masses = [
        r.ap_comparison.naive_total_mass_g if r.ap_comparison.naive_total_mass_g is not None else np.nan
        for r in results
    ]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.5, 7.2), dpi=150, sharex=True)

    ax1.plot(vols, max_dts, marker="o", linewidth=2.0, color="#1f77b4", label="Max Achievable ΔT (at Saturation)")
    ax1.axhline(target_delta_t_c, color="#d62728", linestyle="--", linewidth=1.3, label=f"Target ΔT = {target_delta_t_c:+.1f} °C")
    ax1.set_ylabel("Max Achievable ΔT (°C)")
    ax1.set_title(f"{salt.formula} Water Volume Sweep ($T_i = {t_initial_c:.1f}$ °C, Target ΔT = {target_delta_t_c:+.1f} °C)")
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="best", fontsize=8.5)

    ax2.plot(vols, req_masses, marker="o", linewidth=2.0, color="#1f77b4", label="Physics Required Mass (g)")
    ax2.plot(vols, naive_masses, marker="s", linestyle="--", linewidth=1.6, color="#ff7f0e", label="Water and Mass (g)")
    ax2.set_xlabel("Initial Water Volume (mL)")
    ax2.set_ylabel("Required Salt Mass (g)")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="best", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)
    return output_path
