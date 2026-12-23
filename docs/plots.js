/**
 * Zero-dependency publication-style SVG graph renderer for the calorimetry simulator.
 */
(function (global) {
  "use strict";

  const NS = "http://www.w3.org/2000/svg";
  const SUB_MAP = {
    "0": "₀", "1": "₁", "2": "₂", "3": "₃", "4": "₄",
    "5": "₅", "6": "₆", "7": "₇", "8": "₈", "9": "₉",
  };

  function formatFormulaUnicode(formula) {
    // Convert chemical formula digits (not hydrate coefficients after middot) to Unicode subscripts
    return formula
      .split("·")
      .map((part, idx) => {
        if (idx > 0) {
          // Keep leading hydrate stoichiometric number normal (e.g. 2H₂O)
          return part.replace(/^(\d+)?(.*)$/, (_, lead, rest) => {
            return (lead || "") + rest.replace(/([A-Za-z\)])(\d+)/g, (__, ch, d) => ch + [...d].map((c) => SUB_MAP[c] || c).join(""));
          });
        }
        return part.replace(/([A-Za-z\)])(\d+)/g, (_, ch, d) => ch + [...d].map((c) => SUB_MAP[c] || c).join(""));
      })
      .join("·");
  }

  function el(tag, attrs, text) {
    const node = document.createElementNS(NS, tag);
    if (attrs) {
      for (const [k, v] of Object.entries(attrs)) {
        node.setAttribute(k, String(v));
      }
    }
    if (text !== undefined) node.textContent = text;
    return node;
  }

  function niceTicks(min, max, count = 5) {
    if (!Number.isFinite(min) || !Number.isFinite(max) || max <= min) {
      return [min || 0, (min || 0) + 1];
    }
    const span = max - min;
    const rawStep = span / count;
    const mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
    const norm = rawStep / mag;
    let step;
    if (norm <= 1.5) step = 1 * mag;
    else if (norm <= 3) step = 2 * mag;
    else if (norm <= 7) step = 5 * mag;
    else step = 10 * mag;
    const start = Math.ceil(min / step) * step;
    const ticks = [];
    for (let v = start; v <= max + step * 1e-6; v += step) {
      ticks.push(Math.abs(v) < 1e-10 ? 0 : v);
    }
    return ticks;
  }

  function pathFromPoints(pts, sx, sy) {
    let d = "";
    let penDown = false;
    for (const [x, y] of pts) {
      if (!Number.isFinite(x) || !Number.isFinite(y)) {
        penDown = false;
        continue;
      }
      const px = sx(x);
      const py = sy(y);
      if (!penDown) {
        d += `M ${px.toFixed(2)} ${py.toFixed(2)} `;
        penDown = true;
      } else {
        d += `L ${px.toFixed(2)} ${py.toFixed(2)} `;
      }
    }
    return d.trim();
  }

  function createBaseSvg(container, width, height, title, xLabel, yLabel, xMin, xMax, yMin, yMax) {
    container.innerHTML = "";
    const m = { top: 28, right: 16, bottom: 44, left: 56 };
    const pw = width - m.left - m.right;
    const ph = height - m.top - m.bottom;

    const svg = el("svg", {
      viewBox: `0 0 ${width} ${height}`,
      width: "100%",
      height: "auto",
      class: "plot-svg",
    });

    const clipId = "clip_" + Math.random().toString(36).slice(2, 9);
    const defs = el("defs");
    const clip = el("clipPath", { id: clipId });
    clip.appendChild(el("rect", { x: m.left, y: m.top, width: pw, height: ph }));
    defs.appendChild(clip);
    svg.appendChild(defs);

    const sx = (x) => m.left + ((x - xMin) / (xMax - xMin)) * pw;
    const sy = (y) => m.top + ph - ((y - yMin) / (yMax - yMin)) * ph;

    // Clean L-shaped axes matching sketch + light subtle grid
    for (const xt of niceTicks(xMin, xMax, 5)) {
      const px = sx(xt);
      svg.appendChild(el("line", { x1: px, y1: m.top, x2: px, y2: m.top + ph, stroke: "#eeeeee", "stroke-width": 1 }));
      svg.appendChild(el("line", { x1: px, y1: m.top + ph, x2: px, y2: m.top + ph + 4, stroke: "#444", "stroke-width": 1 }));
      svg.appendChild(
        el("text", { x: px, y: m.top + ph + 16, "text-anchor": "middle", class: "svg-tick" }, Number(xt.toPrecision(3)).toString())
      );
    }
    for (const yt of niceTicks(yMin, yMax, 5)) {
      const py = sy(yt);
      svg.appendChild(el("line", { x1: m.left, y1: py, x2: m.left + pw, y2: py, stroke: "#eeeeee", "stroke-width": 1 }));
      svg.appendChild(el("line", { x1: m.left - 4, y1: py, x2: m.left, y2: py, stroke: "#444", "stroke-width": 1 }));
      svg.appendChild(
        el("text", { x: m.left - 8, y: py + 3.5, "text-anchor": "end", class: "svg-tick" }, Number(yt.toPrecision(3)).toString())
      );
    }

    // Left & Bottom axis lines
    svg.appendChild(el("line", { x1: m.left, y1: m.top, x2: m.left, y2: m.top + ph, stroke: "#222222", "stroke-width": 1.2 }));
    svg.appendChild(el("line", { x1: m.left, y1: m.top + ph, x2: m.left + pw, y2: m.top + ph, stroke: "#222222", "stroke-width": 1.2 }));

    // Title & Labels
    svg.appendChild(el("text", { x: m.left + pw / 2, y: 17, "text-anchor": "middle", class: "svg-title" }, title));
    svg.appendChild(el("text", { x: m.left + pw / 2, y: height - 6, "text-anchor": "middle", class: "svg-label" }, xLabel));
    svg.appendChild(
      el(
        "text",
        {
          x: 15,
          y: m.top + ph / 2,
          "text-anchor": "middle",
          transform: `rotate(-90 15 ${m.top + ph / 2})`,
          class: "svg-label",
        },
        yLabel
      )
    );

    const gPlot = el("g", { "clip-path": `url(#${clipId})` });
    svg.appendChild(gPlot);
    container.appendChild(svg);
    return { svg, gPlot, sx, sy, m, pw, ph };
  }

  function renderDeltaTPlot(container, result, zoomed) {
    const E = global.CalorimetryEngine;
    const { solute, waterMl, tInitial, targetDeltaT, deltaHJGUsed, hasSolubilityLimit, mSatAtTarget } = result;
    const qPerG = -deltaHJGUsed;
    const fUni = formatFormulaUnicode(solute.formula);

    let xMin, xMax, yMin, yMax;
    const refMass = result.requiredMass !== null ? result.requiredMass : (hasSolubilityLimit ? mSatAtTarget : waterMl * 0.3);

    if (zoomed) {
      const spanX = Math.max(refMass * 0.6, 1.5);
      xMin = Math.max(0, refMass - spanX);
      xMax = refMass + spanX;
      const padY = Math.max(Math.abs(targetDeltaT) * 0.35, 4.0);
      yMin = targetDeltaT - padY;
      yMax = targetDeltaT + padY;
    } else {
      xMin = 0;
      if (hasSolubilityLimit && mSatAtTarget < 5 * waterMl) {
        xMax = Math.max(mSatAtTarget * 1.3, refMass * 1.4, waterMl * 0.35);
      } else {
        xMax = Math.max(refMass * 1.8, waterMl * 0.5);
      }
    }

    const nPts = 70;
    const physPts = [];
    const naivePts = [];
    const waterPts = [];
    for (let i = 0; i <= nPts; i++) {
      const m = xMin + (i / nPts) * (xMax - xMin);
      const fw = E.simulateForward(solute, m, waterMl, tInitial, 0.0, deltaHJGUsed);
      const dtNaive = (m * qPerG) / ((waterMl + m) * E.WATER_CP_NAIVE);
      const dtWater = (m * qPerG) / (waterMl * E.WATER_CP_NAIVE);
      physPts.push([m, fw.deltaT]);
      naivePts.push([m, dtNaive]);
      waterPts.push([m, dtWater]);
    }

    if (!zoomed) {
      const allY = physPts.map((p) => p[1]).concat([0, targetDeltaT]);
      const rawMin = Math.min(...allY);
      const rawMax = Math.max(...allY);
      const pad = Math.max((rawMax - rawMin) * 0.12, 2.0);
      yMin = rawMin - pad;
      yMax = rawMax + pad;
    }

    const title = zoomed
      ? `${fUni} — ΔT vs. Added Mass (Zoomed)`
      : `${fUni} — ΔT vs. Added Mass (${waterMl.toFixed(1)} mL H₂O)`;

    const { svg, gPlot, sx, sy, m, pw, ph } = createBaseSvg(
      container,
      460,
      300,
      title,
      `Added ${fUni} Mass (g)`,
      "Temperature Change ΔT (°C)",
      xMin,
      xMax,
      yMin,
      yMax
    );

    // Solubility cutoff shading & vertical dashed line
    if (hasSolubilityLimit && mSatAtTarget >= xMin && mSatAtTarget <= xMax) {
      const xSat = sx(mSatAtTarget);
      gPlot.appendChild(
        el("rect", {
          x: xSat,
          y: m.top,
          width: m.left + pw - xSat,
          height: ph,
          fill: "#c00",
          opacity: "0.06",
        })
      );
      gPlot.appendChild(
        el("line", {
          x1: xSat,
          y1: m.top,
          x2: xSat,
          y2: m.top + ph,
          stroke: "#b00000",
          "stroke-width": 1.3,
          "stroke-dasharray": "5,4",
        })
      );
    }

    // Target ΔT horizontal bold line
    const yTgt = sy(targetDeltaT);
    gPlot.appendChild(
      el("line", {
        x1: m.left,
        y1: yTgt,
        x2: m.left + pw,
        y2: yTgt,
        stroke: "#111111",
        "stroke-width": 1.5,
      })
    );

    // Curves: Water Only (dotted), Water and Mass (dashed), Physics (bold solid)
    gPlot.appendChild(
      el("path", {
        d: pathFromPoints(waterPts, sx, sy),
        fill: "none",
        stroke: "#777777",
        "stroke-width": 1.3,
        "stroke-dasharray": "2,3",
      })
    );
    gPlot.appendChild(
      el("path", {
        d: pathFromPoints(naivePts, sx, sy),
        fill: "none",
        stroke: "#444444",
        "stroke-width": 1.4,
        "stroke-dasharray": "6,4",
      })
    );
    gPlot.appendChild(
      el("path", {
        d: pathFromPoints(physPts, sx, sy),
        fill: "none",
        stroke: "#000000",
        "stroke-width": 2.3,
      })
    );

    // Operating dot
    const dotX = result.requiredMass !== null ? result.requiredMass : mSatAtTarget;
    const dotY = result.requiredMass !== null ? targetDeltaT : result.maxAchievableDeltaT;
    if (Number.isFinite(dotX) && dotX >= xMin && dotX <= xMax) {
      gPlot.appendChild(
        el("circle", {
          cx: sx(dotX),
          cy: sy(dotY),
          r: 4,
          fill: "#000000",
          stroke: "#ffffff",
          "stroke-width": 1.2,
        })
      );
    }

    // Compact legend box
    const legY = m.top + 8;
    const legX = m.left + 8;
    const leg = el("g");
    const items = [
      { label: "Laliberté Physics", stroke: "#000", w: 2.3, dash: "" },
      { label: "Water and Mass", stroke: "#444", w: 1.4, dash: "6,4" },
      { label: "Water Only", stroke: "#777", w: 1.3, dash: "2,3" },
    ];
    if (hasSolubilityLimit) {
      items.push({ label: `Solubility cutoff (${mSatAtTarget.toFixed(2)} g)`, stroke: "#b00000", w: 1.3, dash: "5,4" });
    }
    leg.appendChild(
      el("rect", {
        x: legX,
        y: legY,
        width: 162,
        height: 12 + items.length * 14,
        fill: "#ffffff",
        opacity: "0.92",
        stroke: "#cccccc",
        "stroke-width": 0.8,
      })
    );
    items.forEach((it, idx) => {
      const y = legY + 13 + idx * 14;
      const lineAttrs = { x1: legX + 6, y1: y - 3, x2: legX + 24, y2: y - 3, stroke: it.stroke, "stroke-width": it.w };
      if (it.dash) lineAttrs["stroke-dasharray"] = it.dash;
      leg.appendChild(el("line", lineAttrs));
      leg.appendChild(el("text", { x: legX + 30, y: y, class: "svg-legend" }, it.label));
    });
    svg.appendChild(leg);
  }

  function renderIntersectionPlot(container, result) {
    const E = global.CalorimetryEngine;
    const { solute, waterMl, tInitial, targetDeltaT, tTarget, deltaHJGUsed } = result;
    const absDH = Math.abs(deltaHJGUsed);
    const absDT = Math.abs(targetDeltaT);
    const fUni = formatFormulaUnicode(solute.formula);

    const xStar = result.requiredMass !== null ? result.requiredMass : (Number.isFinite(result.mSatAtTarget) ? result.mSatAtTarget : waterMl * 0.25);
    const xMin = Math.max(0.05, xStar * 0.2);
    const xMax = xStar * 1.85;

    const eq1Pts = [];
    const eq2Pts = [];
    const nPts = 80;
    for (let i = 0; i <= nPts; i++) {
      const x = xMin + (i / nPts) * (xMax - xMin);
      const cp1 = E.integrateSolutionHeat(solute, waterMl, x, tInitial, tTarget, 0.0).avgCp;
      const cp2 = (x * absDH) / ((waterMl + x) * absDT);
      eq1Pts.push([x, cp1]);
      eq2Pts.push([x, cp2]);
    }

    const cpRef = result.solForward.avgCp;
    const yMin = Math.max(0.5, cpRef - 1.5);
    const yMax = cpRef + 1.5;

    const { svg, gPlot, sx, sy, m, pw } = createBaseSvg(
      container,
      640,
      280,
      "System of Equations Intersection for cₚ",
      `Salt Mass x (g ${fUni})`,
      "Specific Heat cₚ (J / (g·°C))",
      xMin,
      xMax,
      yMin,
      yMax
    );

    gPlot.appendChild(
      el("path", {
        d: pathFromPoints(eq1Pts, sx, sy),
        fill: "none",
        stroke: "#000000",
        "stroke-width": 2.2,
      })
    );
    gPlot.appendChild(
      el("path", {
        d: pathFromPoints(eq2Pts, sx, sy),
        fill: "none",
        stroke: "#555555",
        "stroke-width": 1.8,
        "stroke-dasharray": "6,4",
      })
    );

    if (result.requiredMass !== null) {
      const ix = sx(result.requiredMass);
      const iy = sy(result.solForward.avgCp);
      gPlot.appendChild(el("circle", { cx: ix, cy: iy, r: 4.5, fill: "#000000", stroke: "#ffffff", "stroke-width": 1.2 }));
      gPlot.appendChild(
        el(
          "text",
          { x: ix + 8, y: iy - 8, class: "svg-annot" },
          `(${result.requiredMass.toFixed(3)} g, ${result.solForward.avgCp.toFixed(4)} J/g·°C)`
        )
      );
    }

    // Legend
    const legX = m.left + pw - 236;
    const legY = m.top + 8;
    const leg = el("g");
    leg.appendChild(
      el("rect", {
        x: legX,
        y: legY,
        width: 228,
        height: 40,
        fill: "#ffffff",
        opacity: "0.92",
        stroke: "#cccccc",
        "stroke-width": 0.8,
      })
    );
    leg.appendChild(el("line", { x1: legX + 6, y1: legY + 12, x2: legX + 24, y2: legY + 12, stroke: "#000", "stroke-width": 2.2 }));
    leg.appendChild(el("text", { x: legX + 30, y: legY + 15, class: "svg-legend" }, "Eq. 1: Laliberté cₚ(x)"));
    leg.appendChild(
      el("line", { x1: legX + 6, y1: legY + 28, x2: legX + 24, y2: legY + 28, stroke: "#555", "stroke-width": 1.8, "stroke-dasharray": "6,4" })
    );
    leg.appendChild(
      el("text", { x: legX + 30, y: legY + 31, class: "svg-legend" }, `Eq. 2: Energy Balance x|ΔH| / ((${waterMl.toFixed(0)}+x)|ΔT|)`)
    );
    svg.appendChild(leg);
  }

  global.CalorimetryPlots = {
    formatFormulaUnicode,
    renderDeltaTPlot,
    renderIntersectionPlot,
  };
})(window);
