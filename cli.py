"""Command-line and interactive interface for the Aqueous Electrolyte Calorimetry Engine."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from data.salts_db import PRESETS, SALTS_DB, SaltSpec, get_salt
from lab.calibration import (
    MixingTrial,
    calibrate_calorimeter,
    extract_effective_enthalpy,
    predict_calorimeter_pass_temp,
    solve_calibrated_mass,
)
from physics.electrolyte import validate_thermo_database
from physics.solver import InverseDesignResult, solve_target_mass, sweep_water_volume
from plotting.diagnostics import (
    plot_cp_vs_wt_percent,
    plot_delta_t_vs_mass,
    plot_volume_sweep,
)

console = Console()


def _fmt_opt(val: float | None, fmt: str = ".2f", suffix: str = "") -> str:
    if val is None:
        return "N/A"
    return f"{val:{fmt}}{suffix}"


def render_design_report(
    res: InverseDesignResult,
    c_cal_j_k: float | None = None,
    m_container_g: float = 0.0,
) -> None:
    """Print full thermodynamic decomposition, solubility check, and model comparison table."""
    salt = get_salt(res.salt_key)
    fw = res.forward_at_solution
    bd = fw.breakdown

    header = (
        f"[bold cyan]{salt.name} ({salt.formula})[/bold cyan]  |  CAS (anh): {salt.cas_anhydrous}\n"
        f"Water: {res.water_volume_ml:.1f} mL  |  T_i: {res.t_initial_c:.2f} °C  |  "
        f"Target ΔT: {res.target_delta_t_c:+.2f} °C (T_f = {res.target_final_c:.2f} °C)\n"
        f"NIST ΔH°_soln (Hess's Law): {salt.delta_h_soln_nist_kj_mol:+.3f} kJ/mol "
        f"({salt.delta_h_soln_j_g:+.2f} J/g)"
    )
    if res.used_effective_enthalpy:
        header += f"\n[yellow]Using Empirical ΔH_eff: {res.enthalpy_j_g_used:+.2f} J/g[/yellow]"
    if m_container_g > 0.0:
        header += f"\nMode: Solution + Container ({m_container_g:.2f} g, C_cont={fw.c_container_j_k:.2f} J/°C)"
    else:
        header += "\nMode: Solution-Only Target"

    console.print(Panel(header, title="Calorimetry Simulation Specification", expand=False))

    if res.solubility_limited:
        console.print(
            f"[bold red]SOLUBILITY CEILING DETECTED:[/bold red] At {res.target_final_c:.2f} °C, "
            f"only {res.max_dissolvable_mass_g:.2f} g of {salt.formula} can dissolve in "
            f"{res.water_volume_ml:.1f} mL H2O.\n"
            f"Maximum achievable ΔT = [bold]{res.max_achievable_delta_t_c:+.2f} °C[/bold] "
            f"(short of target {res.target_delta_t_c:+.2f} °C). "
            f"Try increasing water volume or T_i, or switching to NH4NO3."
        )
    else:
        console.print(
            f"[bold green]Required Salt Mass:[/bold green] {res.required_mass_g:.3f} g "
            f"(dissolves completely; saturation limit at T_f is {res.max_dissolvable_mass_g:.2f} g)"
        )

    # Thermal-Inertia Decomposition Table
    ti_table = Table(title="Weighted Thermal-Inertia Decomposition (at Solution Midpoint)")
    ti_table.add_column("Component", style="cyan")
    ti_table.add_column("Value", justify="right")
    ti_table.add_column("Notes", style="dim")

    ti_table.add_row("Anhydrous mass fraction w_anh", f"{bd.w_anhydrous * 100:.2f} wt%", f"M_anh = {salt.molar_mass_anhydrous_g_mol:.3f} g/mol")
    ti_table.add_row("Pure water c_p,w(T_mid)", f"{bd.cp_water_j_g_k:.4f} J/(g·°C)", f"Laliberté baseline at {bd.temp_c:.2f} °C")
    ti_table.add_row("Solution c_p,soln(w, T_mid)", f"{bd.cp_soln_j_g_k:.4f} J/(g·°C)", f"T-quadrature avg: {fw.avg_cp_soln_j_g_k:.4f} J/(g·°C)")
    ti_table.add_row("Bulk water baseline C_water", f"{bd.c_water_j_k:.2f} J/°C", "m_water_total × c_p,w")
    ti_table.add_row("Apparent ion+electrostriction C_salt,app", f"{bd.c_salt_app_j_k:+.2f} J/°C", f"c_p,salt^app = {bd.cp_salt_app_j_g_k:+.3f} J/(g·°C)")
    ti_table.add_row("Apparent molar heat capacity φ_Cp", f"{bd.phi_cp_j_mol_k:+.2f} J/(mol·°C)", "Can be negative for structure-making ions")
    ti_table.add_row("[bold]Total solution C_soln[/bold]", f"[bold]{bd.c_total_j_k:.2f} J/°C[/bold]", "C_water + C_salt,app")
    console.print(ti_table)

    # Model Comparison Table
    ap = res.ap_comparison
    ap_table = Table(title="Model Comparison")
    ap_table.add_column("Model", style="cyan")
    ap_table.add_column("Required Mass (g)", justify="right")
    ap_table.add_column("Mass Δ vs Physics", justify="right")
    ap_table.add_column("Thermal Inertia C_soln (J/°C)", justify="right")
    ap_table.add_column("Inertia Δ vs Physics", justify="right")

    ap_table.add_row(
        "1. Physics-Accurate (Laliberté + S(T))",
        _fmt_opt(ap.physics_mass_g, ".3f"),
        "0.00%",
        f"{ap.physics_c_soln_j_k:.2f}",
        "0.00%",
    )
    ap_table.add_row(
        "2. Water and Mass (m_w+m_s, 4.184)",
        _fmt_opt(ap.naive_total_mass_g, ".3f"),
        _fmt_opt(ap.naive_mass_pct_diff, "+.2f", "%"),
        _fmt_opt(ap.naive_total_c_soln_j_k, ".2f"),
        _fmt_opt(ap.naive_inertia_pct_diff, "+.2f", "%"),
    )
    ap_table.add_row(
        "3. Water Only (m_w, 4.184)",
        _fmt_opt(ap.water_only_mass_g, ".3f"),
        _fmt_opt(ap.water_only_mass_pct_diff, "+.2f", "%"),
        f"{ap.water_only_c_soln_j_k:.2f}",
        _fmt_opt(ap.water_only_inertia_pct_diff, "+.2f", "%"),
    )
    console.print(ap_table)

    # Calorimeter pass-temperature predictor
    if c_cal_j_k is not None and c_cal_j_k > 0.0 and res.required_mass_g is not None:
        pass_res = predict_calorimeter_pass_temp(
            salt=salt,
            m_designed_g=res.required_mass_g,
            water_volume_ml=res.water_volume_ml,
            t_initial_c=res.t_initial_c,
            c_cal_j_k=c_cal_j_k,
            m_container_g=m_container_g,
            delta_h_eff_j_g=res.enthalpy_j_g_used if res.used_effective_enthalpy else None,
        )
        console.print(
            Panel(
                f"Calorimeter Constant C_cal = {c_cal_j_k:.2f} J/°C\n"
                f"Expected Verification ΔT_cal,pass = [bold yellow]{pass_res.delta_t_c:+.2f} °C[/bold yellow] "
                f"(T_f,cal = {pass_res.t_final_c:.2f} °C)",
                title="Calorimeter Pass-Temperature Predictor",
                expand=False,
            )
        )


def _run_design_cmd(args: argparse.Namespace) -> int:
    if args.preset:
        if args.preset not in PRESETS:
            console.print(f"[red]Unknown preset '{args.preset}'. Available: {', '.join(PRESETS)}[/red]")
            return 1
        p = PRESETS[args.preset]
        salt = get_salt(p.salt_key)
        vol = args.volume if args.volume is not None else p.water_volume_ml
        t_i = args.ti if args.ti is not None else p.initial_temp_c
        dt = args.dt if args.dt is not None else p.target_delta_t_c
    else:
        salt = get_salt(args.salt)
        vol = args.volume if args.volume is not None else 30.0
        t_i = args.ti if args.ti is not None else 22.0
        dt = args.dt if args.dt is not None else (20.0 if salt.is_exothermic else -20.0)

    m_cont = args.container_mass if args.include_container else 0.0
    res = solve_target_mass(
        salt=salt,
        water_volume_ml=vol,
        t_initial_c=t_i,
        target_delta_t_c=dt,
        m_container_g=m_cont,
    )
    render_design_report(res, c_cal_j_k=args.c_cal, m_container_g=m_cont)

    if args.sweep_volumes:
        vols = [float(v.strip()) for v in args.sweep_volumes.split(",") if v.strip()]
        sweep_res = sweep_water_volume(salt, vols, t_i, dt, m_container_g=m_cont)
        sw_table = Table(title=f"Water Volume Sweep — {salt.formula} (T_i={t_i:.1f} °C, Target ΔT={dt:+.1f} °C)")
        sw_table.add_column("Volume (mL)", justify="right")
        sw_table.add_column("Max ΔT (°C)", justify="right")
        sw_table.add_column("Feasible?", justify="center")
        sw_table.add_column("Required Mass (g)", justify="right")
        for r in sweep_res:
            sw_table.add_row(
                f"{r.water_volume_ml:.1f}",
                f"{r.max_achievable_delta_t_c:+.2f}",
                "[green]YES[/green]" if not r.solubility_limited else "[red]NO (Sat)[/red]",
                _fmt_opt(r.required_mass_g, ".3f"),
            )
        console.print(sw_table)

    if args.plot_dir:
        out_dir = Path(args.plot_dir)
        p1 = plot_cp_vs_wt_percent(list(SALTS_DB.values()), out_dir / "cp_vs_wt_percent.png", temp_c=t_i)
        p2 = plot_delta_t_vs_mass(salt, vol, t_i, dt, out_dir / f"{salt.key}_dt_vs_mass.png")
        vols_plot = (
            [float(v.strip()) for v in args.sweep_volumes.split(",") if v.strip()]
            if args.sweep_volumes
            else [20.0, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0]
        )
        p3 = plot_volume_sweep(salt, vols_plot, t_i, dt, out_dir / f"{salt.key}_volume_sweep.png")
        console.print(f"[green]Saved diagnostic plots:[/green]\n  - {p1}\n  - {p2}\n  - {p3}")

    return 0


def _run_calibrate_cmd(args: argparse.Namespace) -> int:
    trial = MixingTrial(
        m_cold_g=args.cold_mass,
        t_cold_c=args.cold_temp,
        m_hot_g=args.hot_mass,
        t_hot_c=args.hot_temp,
        t_mix_c=args.mix_temp,
    )
    cal = calibrate_calorimeter([trial])
    console.print(
        Panel(
            f"Calorimeter Constant C_cal = [bold cyan]{cal.c_cal_mean_j_k:.2f} J/°C[/bold cyan]",
            title="Step 1: Calorimeter Calibration",
            expand=False,
        )
    )

    if args.test_salt and args.test_mass is not None and args.test_tpeak is not None:
        salt = get_salt(args.test_salt)
        eff = extract_effective_enthalpy(
            salt=salt,
            m_test_g=args.test_mass,
            m_water_g=args.test_water,
            t_initial_c=args.test_ti,
            t_peak_c=args.test_tpeak,
            c_cal_j_k=cal.c_cal_mean_j_k,
        )
        console.print(
            Panel(
                f"Salt: {salt.formula}  |  m_test = {eff.m_test_g:.3f} g (dissolved: {eff.m_dissolved_g:.3f} g)\n"
                f"Effective ΔH_eff = [bold]{eff.delta_h_eff_kj_mol:+.3f} kJ/mol[/bold] "
                f"({eff.delta_h_eff_j_g:+.2f} J/g)\n"
                f"NIST ΔH°_soln = {eff.delta_h_nist_kj_mol:+.3f} kJ/mol  |  "
                f"Deviation = {eff.deviation_from_nist_pct:+.2f}%",
                title="Step 2: Empirical Effective Enthalpy",
                expand=False,
            )
        )
        if args.target_dt is not None:
            m_cont = args.container_mass if args.include_container else 0.0
            cal_design = solve_calibrated_mass(
                salt=salt,
                water_volume_ml=args.target_volume,
                t_initial_c=args.test_ti,
                target_delta_t_c=args.target_dt,
                c_cal_j_k=cal.c_cal_mean_j_k,
                eff_enthalpy=eff,
                m_container_g=m_cont,
            )
            render_design_report(cal_design.design, c_cal_j_k=cal.c_cal_mean_j_k, m_container_g=m_cont)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="calorimetry_engine",
        description="Aqueous Electrolyte Heat Capacity Program",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_des = sub.add_parser("design", help="Run a calorimetry preset or custom salt target")
    p_des.add_argument("--preset", choices=list(PRESETS.keys()), help="Built-in simulation preset")
    p_des.add_argument("--salt", default="CaCl2", help="Salt key (e.g. CaCl2, CaCl2_2H2O, NH4Cl, NH4NO3, MgSO4, MgSO4_7H2O)")
    p_des.add_argument("--volume", type=float, default=None, help="Water volume in mL")
    p_des.add_argument("--ti", type=float, default=None, help="Initial temperature in °C")
    p_des.add_argument("--dt", type=float, default=None, help="Target ΔT in °C")
    p_des.add_argument("--include-container", action="store_true", help="Include container heat capacity")
    p_des.add_argument("--container-mass", type=float, default=2.0, help="Container mass in g (default 2.0)")
    p_des.add_argument("--c-cal", type=float, default=15.0, help="Calorimeter C_cal (J/°C) for pass-temp prediction")
    p_des.add_argument("--sweep-volumes", type=str, default=None, help="Comma-separated volumes in mL to sweep")
    p_des.add_argument("--plot-dir", type=str, default=None, help="Directory to save diagnostic PNG plots")

    p_cal = sub.add_parser("calibrate", help="Closed-loop calorimeter calibration & ΔH_eff extraction")
    p_cal.add_argument("--cold-mass", type=float, required=True, help="Cold water mass (g)")
    p_cal.add_argument("--cold-temp", type=float, required=True, help="Cold water T_i (°C)")
    p_cal.add_argument("--hot-mass", type=float, required=True, help="Hot water mass (g)")
    p_cal.add_argument("--hot-temp", type=float, required=True, help="Hot water T_i (°C)")
    p_cal.add_argument("--mix-temp", type=float, required=True, help="Equilibrium T_mix (°C)")
    p_cal.add_argument("--test-salt", type=str, default=None, help="Salt key for dissolution calibration trial")
    p_cal.add_argument("--test-mass", type=float, default=None, help="Test salt mass (g)")
    p_cal.add_argument("--test-water", type=float, default=30.0, help="Test water mass (g)")
    p_cal.add_argument("--test-ti", type=float, default=22.0, help="Test initial T (°C)")
    p_cal.add_argument("--test-tpeak", type=float, default=None, help="Test peak T (°C)")
    p_cal.add_argument("--target-volume", type=float, default=30.0, help="Target water volume (mL)")
    p_cal.add_argument("--target-dt", type=float, default=None, help="Target ΔT (°C) for calibrated salt mass")
    p_cal.add_argument("--include-container", action="store_true", help="Include container heat capacity")
    p_cal.add_argument("--container-mass", type=float, default=2.0, help="Container mass in g")

    return parser


def main(argv: list[str] | None = None) -> int:
    validate_thermo_database()
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "design":
        return _run_design_cmd(args)
    if args.command == "calibrate":
        return _run_calibrate_cmd(args)
    return 1


if __name__ == "__main__":
    sys.exit(main())
