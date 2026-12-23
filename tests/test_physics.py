"""Comprehensive pytest suite validating physical invariants of the calorimetry engine."""

from __future__ import annotations

import pytest

from data.salts_db import PRESETS, SALTS_DB, get_salt
from lab.calibration import (
    MixingTrial,
    calibrate_calorimeter,
    extract_effective_enthalpy,
    predict_calorimeter_pass_temp,
    solve_calibrated_mass,
)
from physics.electrolyte import (
    pure_water_cp_j_g_k,
    resolve_solution_composition,
    thermal_inertia_breakdown,
    validate_thermo_database,
)
from physics.solver import simulate_forward, solve_target_mass
from plotting.diagnostics import (
    plot_cp_vs_wt_percent,
    plot_delta_t_vs_mass,
    plot_volume_sweep,
)


def test_thermo_startup_validation_and_water_baseline() -> None:
    results = validate_thermo_database()
    assert "H2O" in results
    assert 4.17 <= pure_water_cp_j_g_k(25.0) <= 4.19
    for key in SALTS_DB:
        assert key in results


def test_hess_law_nist_enthalpies() -> None:
    cacl2 = get_salt("CaCl2")
    cacl2_2h2o = get_salt("CaCl2_2H2O")
    nh4cl = get_salt("NH4Cl")
    nh4no3 = get_salt("NH4NO3")
    mgso4 = get_salt("MgSO4")
    mgso4_7h2o = get_salt("MgSO4_7H2O")

    assert cacl2.delta_h_soln_nist_kj_mol == pytest.approx(-81.348, abs=0.1)
    assert cacl2_2h2o.delta_h_soln_nist_kj_mol == pytest.approx(-45.908, abs=0.1)
    assert nh4cl.delta_h_soln_nist_kj_mol == pytest.approx(14.761, abs=0.1)
    assert nh4no3.delta_h_soln_nist_kj_mol == pytest.approx(25.69, abs=0.1)
    assert mgso4.is_exothermic is True
    assert mgso4_7h2o.is_exothermic is False


def test_hydrate_crystal_water_release_and_composition() -> None:
    cacl2_hyd = get_salt("CaCl2_2H2O")
    comp = resolve_solution_composition(cacl2_hyd, m_water_initial_g=30.0, m_salt_dissolved_g=10.0)
    assert comp.m_crystal_water_g > 2.0
    assert comp.m_total_water_g == pytest.approx(30.0 + comp.m_crystal_water_g)
    assert comp.m_solution_g == pytest.approx(40.0)
    assert comp.w_anhydrous == pytest.approx(comp.m_anhydrous_g / 40.0)


def test_negative_apparent_molar_heat_capacity_cacl2() -> None:
    cacl2 = get_salt("CaCl2")
    bd = thermal_inertia_breakdown(cacl2, m_water_initial_g=90.0, m_salt_dissolved_g=10.0, temp_c=25.0)
    assert bd.c_total_j_k < bd.c_water_j_k
    assert bd.cp_salt_app_j_g_k < 0.0
    assert bd.phi_cp_j_mol_k < 0.0


def test_nh4cl_hits_solubility_ceiling() -> None:
    p = PRESETS["nh4cl_30ml"]
    nh4cl = get_salt(p.salt_key)
    res = solve_target_mass(nh4cl, p.water_volume_ml, p.initial_temp_c, p.target_delta_t_c)
    assert res.solubility_limited is True
    assert res.required_mass_g is None
    assert res.max_achievable_delta_t_c > p.target_delta_t_c  # less negative than -20 °C


def test_undissolved_solid_dead_mass_reduces_delta_t() -> None:
    nh4cl = get_salt("NH4Cl")
    m_sat = nh4cl.max_dissolved_added_mass_g(30.0, 5.0)
    res_sat = simulate_forward(nh4cl, m_sat, 30.0, 22.0)
    res_excess = simulate_forward(nh4cl, m_sat + 20.0, 30.0, 22.0)
    assert res_excess.is_saturated is True
    assert res_excess.m_excess_solid_g > 15.0
    assert abs(res_excess.delta_t_c) < abs(res_sat.delta_t_c)


def test_forward_inverse_round_trip_exothermic_and_endothermic() -> None:
    for preset_key in ("cacl2_30ml", "nh4no3_30ml"):
        p = PRESETS[preset_key]
        salt = get_salt(p.salt_key)
        res = solve_target_mass(salt, p.water_volume_ml, p.initial_temp_c, p.target_delta_t_c)
        assert res.solubility_limited is False
        assert res.required_mass_g is not None
        assert res.forward_at_solution.delta_t_c == pytest.approx(p.target_delta_t_c, abs=1e-4)


def test_closed_loop_calibration_and_pass_predictor() -> None:
    # Synthetic calorimeter with C_cal = 20.0 J/°C
    c_cal_true = 20.0
    # 50g cold at 20°C + 50g hot at 60°C -> T_mix ≈ (50*4.18*20 + 50*4.18*60 + 20*20)/(100*4.18+20) ≈ 39.087 °C
    # Let's test calibrate_calorimeter consistency with extract_effective_enthalpy
    trial = MixingTrial(m_cold_g=50.0, t_cold_c=20.0, m_hot_g=50.0, t_hot_c=60.0, t_mix_c=39.087)
    cal = calibrate_calorimeter([trial])
    assert 15.0 < cal.c_cal_mean_j_k < 25.0

    # Synthetic dissolution trial with C_cal = c_cal_true
    nh4no3 = get_salt("NH4NO3")
    fw = simulate_forward(nh4no3, m_added_g=5.0, m_water_initial_g=30.0, t_initial_c=22.0, c_cal_j_k=c_cal_true)
    eff = extract_effective_enthalpy(
        salt=nh4no3,
        m_test_g=5.0,
        m_water_g=30.0,
        t_initial_c=22.0,
        t_peak_c=fw.t_final_c,
        c_cal_j_k=c_cal_true,
    )
    assert eff.delta_h_eff_kj_mol == pytest.approx(nh4no3.delta_h_soln_nist_kj_mol, rel=1e-4)

    cal_design = solve_calibrated_mass(
        salt=nh4no3,
        water_volume_ml=30.0,
        t_initial_c=22.0,
        target_delta_t_c=-20.0,
        c_cal_j_k=c_cal_true,
        eff_enthalpy=eff,
    )
    assert cal_design.delta_t_cal_pass_c is not None
    assert abs(cal_design.delta_t_cal_pass_c) < 20.0

    pass_pred = predict_calorimeter_pass_temp(
        salt=nh4no3,
        m_designed_g=cal_design.design.required_mass_g,  # type: ignore[arg-type]
        water_volume_ml=30.0,
        t_initial_c=22.0,
        c_cal_j_k=c_cal_true,
    )
    assert pass_pred.delta_t_c == pytest.approx(cal_design.delta_t_cal_pass_c, abs=1e-5)


def test_diagnostic_plots_generation(tmp_path) -> None:
    p1 = plot_cp_vs_wt_percent(list(SALTS_DB.values()), tmp_path / "cp.png")
    p2 = plot_delta_t_vs_mass(get_salt("CaCl2"), 30.0, 22.0, 20.0, tmp_path / "dt.png")
    p3 = plot_volume_sweep(get_salt("NH4Cl"), [20.0, 30.0, 50.0, 80.0], 22.0, -20.0, tmp_path / "sweep.png")
    for p in (p1, p2, p3):
        assert p.exists() and p.stat().st_size > 1000
