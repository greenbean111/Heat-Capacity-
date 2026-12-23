"""Export verified thermo Laliberté (2009) parameters, IAPWS-95 water Cp, and NIST/CRC data to docs/data.js."""

from __future__ import annotations

import json
from pathlib import Path
from thermo import electrochem

from data.salts_db import SALTS_DB


def build_web_data() -> Path:
    # Ensure Laliberte_data is loaded
    electrochem.Laliberte_heat_capacity(298.15, [0.1], ["10043-52-4"])
    df = electrochem.Laliberte_data.dropna(subset=["a1", "a2", "a3", "a4", "a5", "a6"])

    # Pure water cp_w(T) table from -20 °C to 140 °C in 1 °C steps (J/(g·°C))
    water_cp_table: list[float] = []
    for t_c in range(-20, 141):
        cp_w = float(electrochem.Laliberte_heat_capacity_w(t_c + 273.15) / 1000.0)
        water_cp_table.append(round(cp_w, 6))

    solutes: list[dict] = []
    curated_cas_seen: set[str] = set()

    # 1. All curated salts with verified NIST ΔH°_soln & CRC solubility curves
    for key, spec in SALTS_DB.items():
        cas = spec.cas_anhydrous
        row = df.loc[cas]
        curated_cas_seen.add(cas)
        solutes.append(
            {
                "key": key,
                "name": spec.name,
                "formula": spec.formula,
                "cas": cas,
                "hasNist": True,
                "molarMass": round(spec.molar_mass_g_mol, 4),
                "molarMassAnh": round(spec.molar_mass_anhydrous_g_mol, 4),
                "nHydrate": spec.n_hydrate,
                "anhFrac": round(spec.anhydrous_mass_fraction, 6),
                "hydFrac": round(spec.hydrate_water_mass_fraction, 6),
                "deltaHSolnKjMol": round(spec.delta_h_soln_nist_kj_mol, 4),
                "deltaHSolnJG": round(spec.delta_h_soln_j_g, 4),
                "solidCp": round(spec.solid_cp_j_g_k, 4),
                "solubility": [[float(t), float(s)] for t, s in spec.solubility_curve_c_g_per_100g],
                "notes": spec.notes,
                "laliberte": {
                    "a1": float(row["a1"]),
                    "a2": float(row["a2"]),
                    "a3": float(row["a3"]),
                    "a4": float(row["a4"]),
                    "a5": float(row["a5"]),
                    "a6": float(row["a6"]),
                    "minT": float(row["Min T.2"]) if row["Min T.2"] == row["Min T.2"] else None,
                    "maxT": float(row["Max T.2"]) if row["Max T.2"] == row["Max T.2"] else None,
                    "maxW": float(row["Max w.2"]) if row["Max w.2"] == row["Max w.2"] else None,
                    "nPoints": int(row["No of points in corr.2"]) if row["No of points in corr.2"] == row["No of points in corr.2"] else None,
                },
            }
        )

    # 2. All remaining Laliberté (2009) solutes (Cp parameters only; use Experimental Data / custom ΔH)
    for cas_raw, row in df.iterrows():
        cas = str(cas_raw).strip()
        if cas in curated_cas_seen:
            continue
        formula = str(row["Formula"]).strip()
        name = str(row["Name"]).strip()
        mw = float(row["MW"]) if row["MW"] == row["MW"] else 100.0
        solutes.append(
            {
                "key": f"LAL_{formula}",
                "name": name,
                "formula": formula,
                "cas": cas,
                "hasNist": False,
                "molarMass": round(mw, 4),
                "molarMassAnh": round(mw, 4),
                "nHydrate": 0,
                "anhFrac": 1.0,
                "hydFrac": 0.0,
                "deltaHSolnKjMol": None,
                "deltaHSolnJG": None,
                "solidCp": 1.0,
                "solubility": None,
                "notes": "Laliberté (2009) Cp model supported; supply Experimental Data or custom ΔH to solve.",
                "laliberte": {
                    "a1": float(row["a1"]),
                    "a2": float(row["a2"]),
                    "a3": float(row["a3"]),
                    "a4": float(row["a4"]),
                    "a5": float(row["a5"]),
                    "a6": float(row["a6"]),
                    "minT": float(row["Min T.2"]) if row["Min T.2"] == row["Min T.2"] else None,
                    "maxT": float(row["Max T.2"]) if row["Max T.2"] == row["Max T.2"] else None,
                    "maxW": float(row["Max w.2"]) if row["Max w.2"] == row["Max w.2"] else None,
                    "nPoints": int(row["No of points in corr.2"]) if row["No of points in corr.2"] == row["No of points in corr.2"] else None,
                },
            }
        )

    payload = {
        "waterCpMinC": -20,
        "waterCpMaxC": 140,
        "waterCpTable": water_cp_table,
        "solutes": solutes,
    }

    out_path = Path(__file__).resolve().parent.parent / "docs" / "data.js"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(
        "// Auto-generated from thermo (Laliberté 2009) + NIST/CRC salts_db.py\n"
        f"window.CALORIMETRY_DATA = {json.dumps(payload, separators=(',', ':'))};\n",
        encoding="utf-8",
    )
    return out_path


if __name__ == "__main__":
    p = build_web_data()
    print(f"Wrote {p} ({p.stat().st_size} bytes)")
