/**
 * UI controller for the Aqueous Electrolyte Calorimetry Simulator.
 */
(function () {
  "use strict";

  const DATA = window.CALORIMETRY_DATA;
  const ENGINE = window.CalorimetryEngine;
  const PLOTS = window.CalorimetryPlots;

  const menuBtn = document.getElementById("menu-btn");
  const navDropdown = document.getElementById("nav-dropdown");
  const navButtons = navDropdown.querySelectorAll("button[data-page]");
  const simControls = document.getElementById("sim-controls");

  const soluteSearch = document.getElementById("solute-search");
  const soluteList = document.getElementById("solute-list");
  const inputWater = document.getElementById("input-water");
  const inputDt = document.getElementById("input-dt");
  const inputTi = document.getElementById("input-ti");
  const runBtn = document.getElementById("run-btn");

  const expEnable = document.getElementById("exp-enable");
  const expSalt = document.getElementById("exp-salt");
  const expCcal = document.getElementById("exp-ccal");
  const expGrams = document.getElementById("exp-grams");
  const expDt = document.getElementById("exp-dt");
  const expTi = document.getElementById("exp-ti");
  const expWater = document.getElementById("exp-water");
  const expReadout = document.getElementById("exp-readout");

  const resultsTbody = document.getElementById("results-tbody");
  const statusBox = document.getElementById("status-box");
  const plotFull = document.getElementById("plot-full");
  const plotZoomed = document.getElementById("plot-zoomed");
  const plotIntersection = document.getElementById("plot-intersection");
  const exportPdfBtn = document.getElementById("export-pdf-btn");
  const printSummary = document.getElementById("print-summary");

  let activeSolute = DATA.solutes.find((s) => s.key === "CaCl2") || DATA.solutes[0];

  function formatFormulaHtml(formula) {
    return formula
      .split("·")
      .map((part, idx) => {
        if (idx > 0) {
          return part.replace(/^(\d+)?(.*)$/, (_, lead, rest) => {
            return (lead || "") + rest.replace(/([A-Za-z\)])(\d+)/g, "__CH__$1<sub>$2</sub>").replace(/__CH__/g, "");
          });
        }
        return part.replace(/([A-Za-z\)])(\d+)/g, "$1<sub>$2</sub>");
      })
      .join("&middot;");
  }

  // --- Navigation ---
  menuBtn.addEventListener("click", (e) => {
    e.stopPropagation();
    navDropdown.classList.toggle("open");
  });

  document.addEventListener("click", (e) => {
    if (!navDropdown.contains(e.target) && e.target !== menuBtn) {
      navDropdown.classList.remove("open");
    }
    if (!soluteList.contains(e.target) && e.target !== soluteSearch) {
      soluteList.classList.remove("open");
    }
  });

  navButtons.forEach((btn) => {
    btn.addEventListener("click", () => {
      const target = btn.getAttribute("data-page");
      navButtons.forEach((b) => b.classList.toggle("active", b === btn));
      document.querySelectorAll(".page").forEach((pg) => {
        pg.classList.toggle("active", pg.id === `page-${target}`);
      });
      simControls.style.visibility = target === "simulation" ? "visible" : "hidden";
      navDropdown.classList.remove("open");
    });
  });

  // --- Searchable Solute Dropdown ---
  function renderSoluteDropdown(filterText) {
    const q = (filterText || "").trim().toLowerCase();
    const matches = DATA.solutes.filter(
      (s) =>
        s.formula.toLowerCase().includes(q) ||
        s.name.toLowerCase().includes(q) ||
        s.cas.toLowerCase().includes(q)
    );
    soluteList.innerHTML = "";
    if (matches.length === 0) {
      const empty = document.createElement("div");
      empty.className = "solute-item";
      empty.textContent = "No matching Laliberté solutes";
      soluteList.appendChild(empty);
      return;
    }
    matches.forEach((s) => {
      const item = document.createElement("div");
      item.className = "solute-item";
      const left = document.createElement("span");
      left.innerHTML = `${formatFormulaHtml(s.formula)} &mdash; ${s.name}`;
      const right = document.createElement("span");
      right.className = "solute-tag";
      right.textContent = s.hasNist ? "NIST + S(T)" : "Exp. data req.";
      item.appendChild(left);
      item.appendChild(right);
      item.addEventListener("click", () => {
        selectSolute(s, true);
        soluteList.classList.remove("open");
      });
      soluteList.appendChild(item);
    });
  }

  function selectSolute(solute, autoAdjustSign) {
    activeSolute = solute;
    const fUni = PLOTS.formatFormulaUnicode(solute.formula);
    soluteSearch.value = `${fUni} (${solute.name})`;
    expSalt.value = fUni;
    if (autoAdjustSign && solute.hasNist) {
      const curDt = parseFloat(inputDt.value) || 20.0;
      const absDt = Math.abs(curDt);
      inputDt.value = solute.deltaHSolnJG < 0 ? absDt.toFixed(1) : (-absDt).toFixed(1);
    }
    if (!solute.hasNist) {
      expEnable.checked = true;
    }
    runSimulation();
  }

  soluteSearch.addEventListener("focus", () => {
    soluteSearch.select();
    renderSoluteDropdown("");
    soluteList.classList.add("open");
  });

  soluteSearch.addEventListener("input", () => {
    renderSoluteDropdown(soluteSearch.value);
    soluteList.classList.add("open");
  });

  // --- Experimental Calibration ---
  function computeExperimentalOverride() {
    const fHtml = formatFormulaHtml(activeSolute.formula);
    if (!expEnable.checked) {
      expReadout.innerHTML = activeSolute.hasNist
        ? `Using NIST &Delta;H&deg;<sub>soln</sub> = ${(activeSolute.deltaHSolnJG / 1000).toFixed(4)} kJ/g (${activeSolute.deltaHSolnKjMol.toFixed(2)} kJ/mol). Check &ldquo;Use experimental data&rdquo; to calibrate from a lab trial.`
        : `No built-in NIST &Delta;H&deg;<sub>soln</sub> for ${fHtml}. Check &ldquo;Use experimental data&rdquo; and enter your lab trial above.`;
      return null;
    }

    const cCal = parseFloat(expCcal.value);
    const mTest = parseFloat(expGrams.value);
    const dtMeas = parseFloat(expDt.value);
    const tInit = parseFloat(expTi.value);
    const mWater = parseFloat(expWater.value);

    if (
      !Number.isFinite(cCal) ||
      !Number.isFinite(mTest) ||
      mTest <= 0 ||
      !Number.isFinite(dtMeas) ||
      Math.abs(dtMeas) < 1e-6 ||
      !Number.isFinite(tInit) ||
      !Number.isFinite(mWater) ||
      mWater <= 0
    ) {
      expReadout.innerHTML = "Enter C<sub>cal</sub>, Grams (&gt;0), Temp Change (&ne;0), Start T, and mL H<sub>2</sub>O to calibrate &Delta;H<sub>eff</sub>.";
      return { invalid: true };
    }

    const eff = ENGINE.extractEffectiveEnthalpy(activeSolute, mTest, mWater, tInit, dtMeas, cCal);
    const signQ = eff.qTotalJ >= 0 ? "+" : "";
    const signNoCal = eff.noCalDeltaT >= 0 ? "+" : "";
    expReadout.innerHTML =
      `q<sub>total</sub> = ${signQ}${eff.qTotalJ.toFixed(2)} J &middot; ` +
      `&Delta;H<sub>eff</sub> = ${(eff.deltaHEffJG / 1000).toFixed(4)} kJ/g (${eff.deltaHEffKjMol.toFixed(2)} kJ/mol) &middot; ` +
      `No-calorimeter &Delta;T = ${signNoCal}${eff.noCalDeltaT.toFixed(2)} &deg;C`;
    return eff;
  }

  // --- Basic Summary Table for Page 2 of PDF ---
  function buildPrintSummary(res, expEff) {
    const fmt = (v, d = 3) => (v === null || v === undefined || !Number.isFinite(v) ? "N/A" : v.toFixed(d));
    const signDt = res.targetDeltaT > 0 ? "+" : "";
    const fHtml = formatFormulaHtml(res.solute.formula);

    const expRow = expEff && !expEff.invalid
      ? `<tr><td>Experimental Calibration</td><td>${expEff.mTest.toFixed(3)} g, C<sub>cal</sub> = ${expEff.cCal.toFixed(2)} J/&deg;C, &Delta;T = ${expEff.deltaTMeasured > 0 ? "+" : ""}${expEff.deltaTMeasured.toFixed(2)} &deg;C (&Delta;H<sub>eff</sub> = ${(expEff.deltaHEffJG / 1000).toFixed(4)} kJ/g)</td></tr>`
      : "";

    printSummary.innerHTML = `
      <h2>Simulation Summary</h2>
      <table>
        <thead>
          <tr><th>Parameter</th><th>Value</th></tr>
        </thead>
        <tbody>
          <tr><td>Solution</td><td>${fHtml} (${res.solute.name})</td></tr>
          <tr><td>Water Volume</td><td>${res.waterMl.toFixed(1)} mL H<sub>2</sub>O</td></tr>
          <tr><td>Temperature</td><td>${res.tInitial.toFixed(1)} &deg;C &rarr; ${res.tTarget.toFixed(1)} &deg;C (${signDt}${res.targetDeltaT.toFixed(1)} &deg;C)</td></tr>
          <tr><td>&Delta;H Used</td><td>${(res.deltaHJGUsed / 1000).toFixed(4)} kJ/g (${res.usedExperimental ? "Experimental" : "NIST"})</td></tr>
          ${expRow}
        </tbody>
      </table>

      <h2>Model Results</h2>
      <table>
        <thead>
          <tr>
            <th>Model</th>
            <th class="num">Grams Needed</th>
            <th class="num">c<sub>p</sub> Solution (J/g&middot;&deg;C)</th>
          </tr>
        </thead>
        <tbody>
          <tr>
            <td><strong>Physics (Laliberté)</strong></td>
            <td class="num"><strong>${res.ap.physicsMass === null ? "N/A (Sat.)" : fmt(res.ap.physicsMass, 3) + " g"}</strong></td>
            <td class="num"><strong>${fmt(res.ap.physicsCp, 4)}</strong></td>
          </tr>
          <tr>
            <td>Water and Mass</td>
            <td class="num">${res.ap.naiveMass === null ? "N/A" : fmt(res.ap.naiveMass, 3) + " g"}</td>
            <td class="num">4.1840</td>
          </tr>
          <tr>
            <td>Water Only</td>
            <td class="num">${fmt(res.ap.waterOnlyMass, 3)} g</td>
            <td class="num">4.1840</td>
          </tr>
        </tbody>
      </table>
    `;
  }

  // --- Main Run ---
  function runSimulation() {
    const waterMl = parseFloat(inputWater.value);
    const targetDt = parseFloat(inputDt.value);
    const tInit = parseFloat(inputTi.value);

    if (!Number.isFinite(waterMl) || waterMl <= 0 || !Number.isFinite(targetDt) || Math.abs(targetDt) < 1e-6 || !Number.isFinite(tInit)) {
      statusBox.className = "status-notes warn";
      statusBox.innerHTML = "Please enter valid mL H<sub>2</sub>O (&gt; 0), &deg;C Change (&ne; 0), and Start T.";
      return;
    }

    const expEff = computeExperimentalOverride();
    if (expEff && expEff.invalid) {
      resultsTbody.innerHTML = `<tr><td colspan="3">Enter complete experimental trial data on the right.</td></tr>`;
      statusBox.className = "status-notes warn";
      statusBox.innerHTML = "&ldquo;Use experimental data&rdquo; is checked: enter C<sub>cal</sub>, Grams, Temp Change, Start T, and mL H<sub>2</sub>O.";
      plotFull.innerHTML = "";
      plotZoomed.innerHTML = "";
      plotIntersection.innerHTML = "";
      return;
    }

    const dhOverride = expEff ? expEff.deltaHEffJG : null;
    const cCalVerify = expEff ? expEff.cCal : null;

    const res = ENGINE.solveTargetMass(activeSolute, waterMl, tInit, targetDt, dhOverride, cCalVerify);
    const fHtml = formatFormulaHtml(activeSolute.formula);

    if (res.error) {
      resultsTbody.innerHTML = `<tr><td colspan="3">&mdash;</td></tr>`;
      statusBox.className = "status-notes warn";
      statusBox.innerHTML = res.error.replace(activeSolute.formula, fHtml);
      plotFull.innerHTML = "";
      plotZoomed.innerHTML = "";
      plotIntersection.innerHTML = "";
      return;
    }

    const fmtMass = (v) => (v === null || v === undefined ? "N/A (Sat.)" : `${v.toFixed(3)} g`);
    const fmtPct = (v, ref) => {
      if (v === null || ref === null || Math.abs(ref) < 1e-12) return "";
      const p = ((v - ref) / ref) * 100;
      return ` (${p >= 0 ? "+" : ""}${p.toFixed(1)}%)`;
    };

    resultsTbody.innerHTML = `
      <tr>
        <td><strong>Physics (Laliberté)</strong></td>
        <td class="num"><strong>${fmtMass(res.ap.physicsMass)}</strong></td>
        <td class="num"><strong>${res.ap.physicsCp.toFixed(4)}</strong></td>
      </tr>
      <tr>
        <td>Water and Mass</td>
        <td class="num">${fmtMass(res.ap.naiveMass)}${fmtPct(res.ap.naiveMass, res.ap.physicsMass)}</td>
        <td class="num">4.1840</td>
      </tr>
      <tr>
        <td>Water Only</td>
        <td class="num">${fmtMass(res.ap.waterOnlyMass)}${fmtPct(res.ap.waterOnlyMass, res.ap.physicsMass)}</td>
        <td class="num">4.1840</td>
      </tr>
    `;

    const bd = res.solForward.breakdown;
    const lines = [];
    if (res.solubilityLimited) {
      statusBox.className = "status-notes warn";
      lines.push(
        `<div class="line"><strong>Solubility ceiling reached:</strong> Max dissolvable at T<sub>f</sub> = ${res.tTarget.toFixed(1)} &deg;C is ${res.mSatAtTarget.toFixed(2)} g &rarr; max &Delta;T = ${res.maxAchievableDeltaT > 0 ? "+" : ""}${res.maxAchievableDeltaT.toFixed(2)} &deg;C.</div>`
      );
    } else {
      statusBox.className = "status-notes";
      const satNote = res.hasSolubilityLimit ? ` &nbsp;|&nbsp; Saturation limit at T<sub>f</sub>: ${res.mSatAtTarget.toFixed(2)} g` : "";
      lines.push(
        `<div class="line">Solution: <strong>${res.requiredMass.toFixed(3)} g ${fHtml}</strong> (${(bd.wAnh * 100).toFixed(2)} wt%)${satNote}</div>`
      );
    }
    const dhBasis = res.usedExperimental ? "Experimental &Delta;H<sub>eff</sub>" : "NIST Hess's Law";
    lines.push(
      `<div class="line">&Delta;H used: ${(res.deltaHJGUsed / 1000).toFixed(4)} kJ/g (${dhBasis}) &nbsp;|&nbsp; C<sub>soln</sub> = ${bd.cTotal.toFixed(2)} J/&deg;C (&phi;<sub>Cp</sub> = ${bd.phiCp >= 0 ? "+" : ""}${bd.phiCp.toFixed(1)} J/(mol&middot;&deg;C))</div>`
    );
    if (res.calPassDeltaT !== null) {
      lines.push(
        `<div class="line">Expected calorimeter pass (C<sub>cal</sub> = ${cCalVerify.toFixed(2)} J/&deg;C): &Delta;T<sub>cal,pass</sub> = <strong>${res.calPassDeltaT > 0 ? "+" : ""}${res.calPassDeltaT.toFixed(2)} &deg;C</strong></div>`
      );
    }
    statusBox.innerHTML = lines.join("");

    PLOTS.renderDeltaTPlot(plotFull, res, false);
    PLOTS.renderDeltaTPlot(plotZoomed, res, true);
    PLOTS.renderIntersectionPlot(plotIntersection, res);
    buildPrintSummary(res, expEff);
  }

  // Wire events
  runBtn.addEventListener("click", runSimulation);
  [inputWater, inputDt, inputTi, expEnable, expCcal, expGrams, expDt, expTi, expWater].forEach((el) => {
    el.addEventListener("change", runSimulation);
  });
  exportPdfBtn.addEventListener("click", () => {
    window.print();
  });

  // Initial load: CaCl2 default
  selectSolute(activeSolute, false);
})();
