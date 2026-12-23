# Aqueous Electrolyte Heat Capacity Program

Designed and developed by Manvik Nelacanti ([https://github.com/greenbean111/Heat-Capacity-](https://github.com/greenbean111/Heat-Capacity-)).

A program designed to provide a more realistic solution-specific heat capacity for aqueous solutions. In experimental trials, it is inaccurate to assume a pure water solution when tracking calorimetry after a salt is dissolved, so recalculating the specific heat of solution provides a more accurate basepoint. The tool is built on **Laliberté (2009)** (`thermo`), **NIST** standard enthalpies of formation (Hess's Law), **IAPWS-95** pure-water heat capacity, and literature temperature-dependent solubility curves $S(T)$.

## Process

1. **Dissolution Energy:** When an ionic salt dissolves in water, energy is taken in to break the ionic Coulombic bond ($H_{\text{broken}} > 0$) and energy is released during hydration-shell formation ($H_{\text{formed}} < 0$). Net enthalpy of solution is $\Delta H_{\text{soln}} = H_{\text{broken}} + H_{\text{formed}}$ (net energy released $= |H_{\text{formed}}| - |H_{\text{broken}}|$).
2. **Where the Energy Goes:** The total energy released or absorbed flows into the surroundings. The specific heat capacity of the entire solution depends on:
   - specific heat of bulk water (water–water hydrogen bonding)
   - hydration shells (water–ion electrostriction)
   - ions themselves (mass and internal modes)
   - ion–ion interactions (Debye–Hückel)
3. **Why Empirical Modeling (Laliberté 2009):** It is not feasible to run a quantum simulation of every single molecule in a large beaker, so empirical laboratory data is used instead, inherently accounting for all of the factors above (as they are what shape the measured outcomes). Laliberté (2009) cataloged and streamlined a large body of empirical data for the solution-specific heat capacity of common ionic salts in water. From this data, a curve was fitted—essentially drawing a smooth curve through experimental measurements rather than deriving the physics from scratch—allowing predictions for different salts while varying concentration ($w_s$) and temperature ($T$). Different fitted parameters (constants) govern different salts: $[a_1, a_2, \dots, a_6]$.
4. **Coupled System of Equations:** In an aqueous calorimetry problem, the target temperature change ($\Delta T$) is known, leaving two coupled unknowns: the mass of solute ($x$) and the resulting solution-specific heat capacity ($c_p$). Plotting the solution's $c_p$ as a function of $x$ against the $c_p$ needed for $x$ grams to shift $(x + m_{\text{water}})$ grams by $\Delta T$ yields a unique intersection point.

### Limitations
- When cooling to freezing, close to freezing, or lower, the dataset will likely be inaccurate, as the 2009 model was trained on standard temperatures, and lowering to that extent introduces added intermolecular forces not accounted for. Any extreme change outside a standard range will likely have errors compared to experimental data.
- Experimental error itself can introduce errors (such as a hygroscopic salt being left exposed to the air).

## Citations
- **Laliberté, M. (2009).** *A Model for Calculating the Heat Capacity of Aqueous Solutions, with Updated Density and Viscosity Data.* J. Chem. Eng. Data, 54(6), 1725–1760. `doi:10.1021/je8008123`
- **NIST Chemistry WebBook** & Wagman et al. (1982), *NBS Tables of Chemical Thermodynamic Properties*.
- **CRC Handbook of Chemistry and Physics** / Perry's *Chemical Engineers' Handbook* ($S(T)$ solubility curves).
- **`thermo`** (Caleb Bell & contributors): https://github.com/CalebBell/thermo
