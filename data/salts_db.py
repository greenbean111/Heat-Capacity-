"""NIST thermodynamic database, CASRNs, solid heat capacities, and solubility curves.

All standard enthalpies of formation (ΔH°f) are at 298.15 K (25.0 °C) in kJ/mol
from the NIST Chemistry WebBook / Wagman et al. (NBS Technical Note 270 / JPCRD 1982).
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

MOLAR_MASS_H2O_G_MOL: float = 18.01528
NIST_DELTA_HF_H2O_LIQUID_KJ_MOL: float = -285.830

# Standard enthalpies of formation of aqueous ions at infinite dilution (298.15 K, kJ/mol)
NIST_DELTA_HF_IONS_KJ_MOL: dict[str, float] = {
    "Ca2+": -542.83,
    "Cl-": -167.159,
    "NH4+": -132.51,
    "NO3-": -207.36,
    "Mg2+": -466.85,
    "SO4^2-": -909.27,
    "Na+": -240.12,
    "K+": -252.38,
    "Li+": -278.49,
    "OH-": -229.994,
    "CO3^2-": -677.14,
    "HCO3-": -691.99,
    "Br-": -121.55,
    "I-": -55.19,
    "Cu2+": 64.77,
}


@dataclass(frozen=True)
class SaltSpec:
    """Complete thermodynamic and physical specification for an aqueous salt."""

    key: str
    name: str
    formula: str
    cas_anhydrous: str
    molar_mass_anhydrous_g_mol: float
    n_hydrate: int
    ions: tuple[tuple[str, int], ...]  # ((ion_name, stoichiometric_coeff), ...)
    delta_hf_solid_kj_mol: float
    solid_cp_j_g_k: float
    solubility_curve_c_g_per_100g: tuple[tuple[float, float], ...]
    notes: str = ""

    @property
    def molar_mass_g_mol(self) -> float:
        """Molar mass of the solid as weighed (including hydration water if any)."""
        return self.molar_mass_anhydrous_g_mol + self.n_hydrate * MOLAR_MASS_H2O_G_MOL

    @property
    def anhydrous_mass_fraction(self) -> float:
        """Mass fraction of anhydrous salt per gram of weighed solid."""
        return self.molar_mass_anhydrous_g_mol / self.molar_mass_g_mol

    @property
    def hydrate_water_mass_fraction(self) -> float:
        """Mass fraction of crystal water per gram of weighed solid."""
        return (self.n_hydrate * MOLAR_MASS_H2O_G_MOL) / self.molar_mass_g_mol

    @property
    def delta_h_soln_nist_kj_mol(self) -> float:
        """Derive ΔH°_soln (kJ/mol of weighed salt) via Hess's Law from NIST ΔH°_f."""
        ion_sum = sum(
            coeff * NIST_DELTA_HF_IONS_KJ_MOL[ion] for ion, coeff in self.ions
        )
        hyd_sum = self.n_hydrate * NIST_DELTA_HF_H2O_LIQUID_KJ_MOL
        return ion_sum + hyd_sum - self.delta_hf_solid_kj_mol

    @property
    def delta_h_soln_j_g(self) -> float:
        """Standard enthalpy of solution in J per gram of weighed solid."""
        return (self.delta_h_soln_nist_kj_mol * 1000.0) / self.molar_mass_g_mol

    @property
    def is_exothermic(self) -> bool:
        """True if dissolution releases heat (ΔH_soln < 0)."""
        return self.delta_h_soln_nist_kj_mol < 0.0

    def solubility_anhydrous_g_per_100g(self, temp_c: float) -> float:
        """Interpolate literature solubility S(T) in g anhydrous salt per 100 g H2O."""
        temps = [pt[0] for pt in self.solubility_curve_c_g_per_100g]
        sols = [pt[1] for pt in self.solubility_curve_c_g_per_100g]
        return float(np.interp(temp_c, temps, sols))

    def max_dissolved_added_mass_g(self, m_water_initial_g: float, temp_c: float) -> float:
        """Maximum weighed solid mass (g) that can dissolve in m_water_initial_g at temp_c.

        For hydrates, accounts for crystal water released into the bulk water phase.
        """
        s_per_100g = self.solubility_anhydrous_g_per_100g(temp_c)
        s_ratio = s_per_100g / 100.0
        denom = self.anhydrous_mass_fraction - s_ratio * self.hydrate_water_mass_fraction
        if denom <= 1e-9:
            return float("inf")
        return (s_ratio * m_water_initial_g) / denom


@dataclass(frozen=True)
class SimulationPreset:
    """Built-in aqueous calorimetry simulation preset."""

    key: str
    title: str
    salt_key: str
    water_volume_ml: float
    initial_temp_c: float
    target_delta_t_c: float


SALTS_DB: dict[str, SaltSpec] = {
    "CaCl2": SaltSpec(
        key="CaCl2",
        name="Calcium Chloride (Anhydrous)",
        formula="CaCl2",
        cas_anhydrous="10043-52-4",
        molar_mass_anhydrous_g_mol=110.984,
        n_hydrate=0,
        ions=(("Ca2+", 1), ("Cl-", 2)),
        delta_hf_solid_kj_mol=-795.80,
        solid_cp_j_g_k=0.657,
        solubility_curve_c_g_per_100g=(
            (0.0, 59.5),
            (10.0, 65.0),
            (20.0, 74.5),
            (30.0, 102.0),
            (40.0, 128.0),
            (60.0, 137.0),
            (80.0, 147.0),
            (100.0, 159.0),
        ),
        notes="Strongly exothermic; strongly negative apparent molar heat capacity.",
    ),
    "CaCl2_2H2O": SaltSpec(
        key="CaCl2_2H2O",
        name="Calcium Chloride Dihydrate",
        formula="CaCl2·2H2O",
        cas_anhydrous="10043-52-4",
        molar_mass_anhydrous_g_mol=110.984,
        n_hydrate=2,
        ions=(("Ca2+", 1), ("Cl-", 2)),
        delta_hf_solid_kj_mol=-1402.90,
        solid_cp_j_g_k=1.180,
        solubility_curve_c_g_per_100g=(
            (0.0, 59.5),
            (10.0, 65.0),
            (20.0, 74.5),
            (30.0, 102.0),
            (40.0, 128.0),
            (60.0, 137.0),
            (80.0, 147.0),
            (100.0, 159.0),
        ),
        notes="Hydrate form; releases 2 mol crystal H2O per mol salt upon dissolution.",
    ),
    "NH4Cl": SaltSpec(
        key="NH4Cl",
        name="Ammonium Chloride",
        formula="NH4Cl",
        cas_anhydrous="12125-02-9",
        molar_mass_anhydrous_g_mol=53.491,
        n_hydrate=0,
        ions=(("NH4+", 1), ("Cl-", 1)),
        delta_hf_solid_kj_mol=-314.43,
        solid_cp_j_g_k=1.572,
        solubility_curve_c_g_per_100g=(
            (0.0, 29.4),
            (10.0, 33.3),
            (20.0, 37.2),
            (30.0, 41.4),
            (40.0, 45.8),
            (60.0, 55.3),
            (80.0, 65.6),
            (100.0, 77.3),
        ),
        notes="Endothermic; hits cold-temperature solubility ceiling near ~29.4 g/100g at 0 °C.",
    ),
    "NH4NO3": SaltSpec(
        key="NH4NO3",
        name="Ammonium Nitrate",
        formula="NH4NO3",
        cas_anhydrous="6484-52-2",
        molar_mass_anhydrous_g_mol=80.043,
        n_hydrate=0,
        ions=(("NH4+", 1), ("NO3-", 1)),
        delta_hf_solid_kj_mol=-365.56,
        solid_cp_j_g_k=1.740,
        solubility_curve_c_g_per_100g=(
            (0.0, 118.3),
            (10.0, 150.0),
            (20.0, 192.0),
            (30.0, 241.8),
            (40.0, 297.0),
            (60.0, 421.0),
            (80.0, 580.0),
            (100.0, 871.0),
        ),
        notes=(
            "Highly soluble endothermic salt; exhibits concentration-dependent "
            "heat of dilution."
        ),
    ),
    "MgSO4": SaltSpec(
        key="MgSO4",
        name="Magnesium Sulfate (Anhydrous)",
        formula="MgSO4",
        cas_anhydrous="7487-88-9",
        molar_mass_anhydrous_g_mol=120.366,
        n_hydrate=0,
        ions=(("Mg2+", 1), ("SO4^2-", 1)),
        delta_hf_solid_kj_mol=-1284.90,
        solid_cp_j_g_k=0.801,
        solubility_curve_c_g_per_100g=(
            (0.0, 22.0),
            (10.0, 28.2),
            (20.0, 33.7),
            (30.0, 39.7),
            (40.0, 44.5),
            (60.0, 54.6),
            (80.0, 55.8),
            (100.0, 50.4),
        ),
        notes="Strongly exothermic anhydrous salt.",
    ),
    "MgSO4_7H2O": SaltSpec(
        key="MgSO4_7H2O",
        name="Magnesium Sulfate Heptahydrate (Epsom Salt)",
        formula="MgSO4·7H2O",
        cas_anhydrous="7487-88-9",
        molar_mass_anhydrous_g_mol=120.366,
        n_hydrate=7,
        ions=(("Mg2+", 1), ("SO4^2-", 1)),
        delta_hf_solid_kj_mol=-3388.71,
        solid_cp_j_g_k=1.501,
        solubility_curve_c_g_per_100g=(
            (0.0, 22.0),
            (10.0, 28.2),
            (20.0, 33.7),
            (30.0, 39.7),
            (40.0, 44.5),
            (60.0, 54.6),
            (80.0, 55.8),
            (100.0, 50.4),
        ),
        notes="Endothermic heptahydrate (unlike exothermic anhydrous MgSO4).",
    ),
    "NaCl": SaltSpec(
        key="NaCl",
        name="Sodium Chloride",
        formula="NaCl",
        cas_anhydrous="7647-14-5",
        molar_mass_anhydrous_g_mol=58.443,
        n_hydrate=0,
        ions=(("Na+", 1), ("Cl-", 1)),
        delta_hf_solid_kj_mol=-411.153,
        solid_cp_j_g_k=0.864,
        solubility_curve_c_g_per_100g=(
            (0.0, 35.7), (10.0, 35.8), (20.0, 35.9), (30.0, 36.1),
            (40.0, 36.4), (60.0, 37.1), (80.0, 38.0), (100.0, 39.2),
        ),
        notes="Weakly endothermic; nearly flat solubility curve with temperature.",
    ),
    "KCl": SaltSpec(
        key="KCl",
        name="Potassium Chloride",
        formula="KCl",
        cas_anhydrous="7447-40-7",
        molar_mass_anhydrous_g_mol=74.551,
        n_hydrate=0,
        ions=(("K+", 1), ("Cl-", 1)),
        delta_hf_solid_kj_mol=-436.747,
        solid_cp_j_g_k=0.688,
        solubility_curve_c_g_per_100g=(
            (0.0, 28.0), (10.0, 31.2), (20.0, 34.2), (30.0, 37.2),
            (40.0, 40.1), (60.0, 45.8), (80.0, 51.3), (100.0, 56.3),
        ),
        notes="Endothermic; classic reference electrolyte.",
    ),
    "KNO3": SaltSpec(
        key="KNO3",
        name="Potassium Nitrate",
        formula="KNO3",
        cas_anhydrous="7757-79-1",
        molar_mass_anhydrous_g_mol=101.103,
        n_hydrate=0,
        ions=(("K+", 1), ("NO3-", 1)),
        delta_hf_solid_kj_mol=-494.63,
        solid_cp_j_g_k=0.953,
        solubility_curve_c_g_per_100g=(
            (0.0, 13.3), (10.0, 20.9), (20.0, 31.6), (30.0, 45.8),
            (40.0, 63.9), (60.0, 110.0), (80.0, 169.0), (100.0, 246.0),
        ),
        notes="Strongly endothermic per mole; steep cold-temperature solubility ceiling.",
    ),
    "NaNO3": SaltSpec(
        key="NaNO3",
        name="Sodium Nitrate",
        formula="NaNO3",
        cas_anhydrous="7631-99-4",
        molar_mass_anhydrous_g_mol=84.995,
        n_hydrate=0,
        ions=(("Na+", 1), ("NO3-", 1)),
        delta_hf_solid_kj_mol=-467.85,
        solid_cp_j_g_k=1.093,
        solubility_curve_c_g_per_100g=(
            (0.0, 73.0), (10.0, 80.8), (20.0, 87.6), (30.0, 94.9),
            (40.0, 102.0), (60.0, 122.0), (80.0, 148.0), (100.0, 180.0),
        ),
        notes="Highly soluble endothermic salt.",
    ),
    "NaOH": SaltSpec(
        key="NaOH",
        name="Sodium Hydroxide",
        formula="NaOH",
        cas_anhydrous="1310-73-2",
        molar_mass_anhydrous_g_mol=39.997,
        n_hydrate=0,
        ions=(("Na+", 1), ("OH-", 1)),
        delta_hf_solid_kj_mol=-425.609,
        solid_cp_j_g_k=1.488,
        solubility_curve_c_g_per_100g=(
            (0.0, 42.0), (10.0, 51.5), (20.0, 109.0), (30.0, 119.0),
            (40.0, 129.0), (60.0, 174.0), (80.0, 313.0), (100.0, 347.0),
        ),
        notes="Strongly exothermic strong base.",
    ),
    "KOH": SaltSpec(
        key="KOH",
        name="Potassium Hydroxide",
        formula="KOH",
        cas_anhydrous="1310-58-3",
        molar_mass_anhydrous_g_mol=56.106,
        n_hydrate=0,
        ions=(("K+", 1), ("OH-", 1)),
        delta_hf_solid_kj_mol=-424.764,
        solid_cp_j_g_k=1.157,
        solubility_curve_c_g_per_100g=(
            (0.0, 97.0), (10.0, 103.0), (20.0, 112.0), (30.0, 126.0),
            (40.0, 134.0), (60.0, 146.0), (80.0, 159.0), (100.0, 178.0),
        ),
        notes="Strongly exothermic strong base.",
    ),
    "LiCl": SaltSpec(
        key="LiCl",
        name="Lithium Chloride",
        formula="LiCl",
        cas_anhydrous="7447-41-8",
        molar_mass_anhydrous_g_mol=42.394,
        n_hydrate=0,
        ions=(("Li+", 1), ("Cl-", 1)),
        delta_hf_solid_kj_mol=-408.61,
        solid_cp_j_g_k=1.132,
        solubility_curve_c_g_per_100g=(
            (0.0, 68.3), (10.0, 74.5), (20.0, 83.5), (30.0, 86.2),
            (40.0, 89.8), (60.0, 98.4), (80.0, 111.9), (100.0, 128.3),
        ),
        notes="Exothermic; very high enthalpy per gram due to small Li+ molar mass.",
    ),
    "Na2CO3": SaltSpec(
        key="Na2CO3",
        name="Sodium Carbonate (Anhydrous)",
        formula="Na2CO3",
        cas_anhydrous="497-19-8",
        molar_mass_anhydrous_g_mol=105.988,
        n_hydrate=0,
        ions=(("Na+", 2), ("CO3^2-", 1)),
        delta_hf_solid_kj_mol=-1130.68,
        solid_cp_j_g_k=1.060,
        solubility_curve_c_g_per_100g=(
            (0.0, 7.0), (10.0, 12.2), (20.0, 21.5), (30.0, 39.7),
            (40.0, 49.0), (60.0, 46.4), (80.0, 45.8), (100.0, 45.5),
        ),
        notes="Exothermic anhydrous carbonate.",
    ),
    "NaHCO3": SaltSpec(
        key="NaHCO3",
        name="Sodium Bicarbonate",
        formula="NaHCO3",
        cas_anhydrous="144-55-8",
        molar_mass_anhydrous_g_mol=84.007,
        n_hydrate=0,
        ions=(("Na+", 1), ("HCO3-", 1)),
        delta_hf_solid_kj_mol=-950.81,
        solid_cp_j_g_k=1.043,
        solubility_curve_c_g_per_100g=(
            (0.0, 6.9), (10.0, 8.2), (20.0, 9.6), (30.0, 11.1),
            (40.0, 12.7), (60.0, 16.4), (80.0, 19.7), (100.0, 23.6),
        ),
        notes="Endothermic; low solubility.",
    ),
    "KI": SaltSpec(
        key="KI",
        name="Potassium Iodide",
        formula="KI",
        cas_anhydrous="7681-11-0",
        molar_mass_anhydrous_g_mol=166.003,
        n_hydrate=0,
        ions=(("K+", 1), ("I-", 1)),
        delta_hf_solid_kj_mol=-327.90,
        solid_cp_j_g_k=0.319,
        solubility_curve_c_g_per_100g=(
            (0.0, 128.0), (10.0, 136.0), (20.0, 144.0), (30.0, 152.0),
            (40.0, 160.0), (60.0, 176.0), (80.0, 192.0), (100.0, 208.0),
        ),
        notes="Highly soluble endothermic salt.",
    ),
    "KBr": SaltSpec(
        key="KBr",
        name="Potassium Bromide",
        formula="KBr",
        cas_anhydrous="7758-02-3",
        molar_mass_anhydrous_g_mol=119.002,
        n_hydrate=0,
        ions=(("K+", 1), ("Br-", 1)),
        delta_hf_solid_kj_mol=-393.798,
        solid_cp_j_g_k=0.439,
        solubility_curve_c_g_per_100g=(
            (0.0, 53.6), (10.0, 59.5), (20.0, 65.3), (30.0, 70.7),
            (40.0, 75.4), (60.0, 85.5), (80.0, 94.9), (100.0, 104.0),
        ),
        notes="Endothermic halide salt.",
    ),
    "CuSO4": SaltSpec(
        key="CuSO4",
        name="Copper(II) Sulfate (Anhydrous)",
        formula="CuSO4",
        cas_anhydrous="7758-98-7",
        molar_mass_anhydrous_g_mol=159.609,
        n_hydrate=0,
        ions=(("Cu2+", 1), ("SO4^2-", 1)),
        delta_hf_solid_kj_mol=-771.36,
        solid_cp_j_g_k=0.627,
        solubility_curve_c_g_per_100g=(
            (0.0, 14.3), (10.0, 17.4), (20.0, 20.7), (30.0, 25.0),
            (40.0, 28.5), (60.0, 40.0), (80.0, 55.0), (100.0, 75.4),
        ),
        notes="Exothermic anhydrous transition-metal sulfate.",
    ),
}


PRESETS: dict[str, SimulationPreset] = {
    "cacl2_30ml": SimulationPreset(
        key="cacl2_30ml",
        title="Anhydrous CaCl2 (30.0 mL, ΔT = +20.0 °C)",
        salt_key="CaCl2",
        water_volume_ml=30.0,
        initial_temp_c=22.0,
        target_delta_t_c=20.0,
    ),
    "nh4cl_30ml": SimulationPreset(
        key="nh4cl_30ml",
        title="NH4Cl (30.0 mL, ΔT = -20.0 °C)",
        salt_key="NH4Cl",
        water_volume_ml=30.0,
        initial_temp_c=22.0,
        target_delta_t_c=-20.0,
    ),
    "nh4no3_30ml": SimulationPreset(
        key="nh4no3_30ml",
        title="NH4NO3 (30.0 mL, ΔT = -20.0 °C)",
        salt_key="NH4NO3",
        water_volume_ml=30.0,
        initial_temp_c=22.0,
        target_delta_t_c=-20.0,
    ),
}


def get_salt(salt_key: str) -> SaltSpec:
    """Case-insensitive lookup of a salt in SALTS_DB."""
    for k, spec in SALTS_DB.items():
        if k.lower() == salt_key.strip().lower():
            return spec
    available = ", ".join(SALTS_DB.keys())
    raise KeyError(f"Unknown salt '{salt_key}'. Available salts: {available}")
