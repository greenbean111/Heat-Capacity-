/**
 * Aqueous Electrolyte Heat Capacity Program (JS Engine)
 * Exact numerical port of calorimetry_engine/physics/{electrolyte.py, solver.py}
 * and calorimetry_engine/lab/calibration.py.
 */
(function (global) {
  "use strict";

  const WATER_CP_NAIVE = 4.184;
  // 5-point Gauss-Legendre nodes and weights on [-1, 1]
  const GL5_NODES = [
    -0.906179845938664,
    -0.5384693101056831,
    0.0,
    0.5384693101056831,
    0.906179845938664,
  ];
  const GL5_WEIGHTS = [
    0.23692688505618908,
    0.47862867049936647,
    0.5688888888888889,
    0.47862867049936647,
    0.23692688505618908,
  ];

  function clampTempC(t) {
    return Math.min(140.0, Math.max(-20.0, t));
  }

  function pureWaterCp(tempC) {
    const data = global.CALORIMETRY_DATA;
    const t = clampTempC(tempC);
    const idxFloat = t - data.waterCpMinC;
    const i0 = Math.floor(idxFloat);
    const i1 = Math.min(data.waterCpTable.length - 1, i0 + 1);
    const frac = idxFloat - i0;
    return data.waterCpTable[i0] * (1 - frac) + data.waterCpTable[i1] * frac;
  }

  function solutionCp(solute, wAnh, tempC) {
    if (wAnh <= 1e-12) return pureWaterCp(tempC);
    const t = clampTempC(tempC);
    const tEff = t < -15.0 ? -15.0 : t;
    const wW = 1.0 - wAnh;
    const cpW = pureWaterCp(t);
    const L = solute.laliberte;
    const alpha = L.a2 * tEff + L.a3 * Math.exp(0.01 * tEff) + L.a4 * wAnh;
    const cpI = L.a1 * Math.exp(alpha) + L.a5 * Math.pow(wAnh, L.a6);
    return wW * cpW + wAnh * cpI;
  }

  function resolveComposition(solute, mWaterInit, mDissolved) {
    const mDiss = Math.max(0.0, mDissolved);
    const mAnh = mDiss * solute.anhFrac;
    const mCrystW = mDiss * solute.hydFrac;
    const mTotalW = mWaterInit + mCrystW;
    const mSoln = mTotalW + mAnh;
    const wAnh = mSoln > 0 ? mAnh / mSoln : 0.0;
    return { mWaterInit, mDiss, mAnh, mCrystW, mTotalW, mSoln, wAnh };
  }

  function thermalInertiaBreakdown(solute, mWaterInit, mDissolved, tempC) {
    const comp = resolveComposition(solute, mWaterInit, mDissolved);
    const cpW = pureWaterCp(tempC);
    const cpSoln = solutionCp(solute, comp.wAnh, tempC);
    const cTotal = comp.mSoln * cpSoln;
    const cWater = comp.mTotalW * cpW;
    const cSaltApp = cTotal - cWater;
    const cpSaltApp = comp.mAnh > 1e-12 ? cSaltApp / comp.mAnh : 0.0;
    const phiCp = cpSaltApp * solute.molarMassAnh;
    return {
      tempC,
      wAnh: comp.wAnh,
      cpW,
      cpSoln,
      cTotal,
      cWater,
      cSaltApp,
      cpSaltApp,
      phiCp,
    };
  }

  function integrateSolutionHeat(
    solute,
    mWaterInit,
    mDissolved,
    tInitial,
    tFinal,
    mExcessSolid = 0.0
  ) {
    const comp = resolveComposition(solute, mWaterInit, mDissolved);
    const dt = tFinal - tInitial;
    if (Math.abs(dt) < 1e-12) {
      return { qJ: 0.0, avgCp: solutionCp(solute, comp.wAnh, tInitial) };
    }
    const mid = 0.5 * (tInitial + tFinal);
    const half = 0.5 * dt;
    let avgCp = 0.0;
    for (let k = 0; k < 5; k++) {
      avgCp += 0.5 * GL5_WEIGHTS[k] * solutionCp(solute, comp.wAnh, mid + half * GL5_NODES[k]);
    }
    const cSoln = comp.mSoln * avgCp;
    const cDead = Math.max(0.0, mExcessSolid) * (solute.solidCp || 1.0);
    return { qJ: (cSoln + cDead) * dt, avgCp };
  }

  function solubilityPer100g(solute, tempC) {
    const pts = solute.solubility;
    if (!pts || pts.length === 0) return Infinity;
    if (tempC <= pts[0][0]) return pts[0][1];
    if (tempC >= pts[pts.length - 1][0]) return pts[pts.length - 1][1];
    for (let i = 0; i < pts.length - 1; i++) {
      const [t0, s0] = pts[i];
      const [t1, s1] = pts[i + 1];
      if (tempC >= t0 && tempC <= t1) {
        return s0 + ((tempC - t0) / (t1 - t0)) * (s1 - s0);
      }
    }
    return pts[pts.length - 1][1];
  }

  function maxDissolvedMass(solute, mWaterInit, tempC) {
    const s100 = solubilityPer100g(solute, tempC);
    if (!Number.isFinite(s100)) return Infinity;
    const sRatio = s100 / 100.0;
    const denom = solute.anhFrac - sRatio * solute.hydFrac;
    if (denom <= 1e-9) return Infinity;
    return (sRatio * mWaterInit) / denom;
  }

  function brentq(fn, a, b, tol = 1e-6, maxIter = 100) {
    let fa = fn(a);
    let fb = fn(b);
    if (Math.abs(fa) < tol) return a;
    if (Math.abs(fb) < tol) return b;
    if (fa * fb > 0) {
      throw new Error("Root not bracketed");
    }
    let c = a;
    let fc = fa;
    let d = b - a;
    let e = d;
    for (let iter = 0; iter < maxIter; iter++) {
      if (fb * fc > 0) {
        c = a;
        fc = fa;
        d = b - a;
        e = d;
      }
      if (Math.abs(fc) < Math.abs(fb)) {
        a = b;
        b = c;
        c = a;
        fa = fb;
        fb = fc;
        fc = fa;
      }
      const tol1 = 2 * 2.220446049250313e-16 * Math.abs(b) + 0.5 * tol;
      const xm = 0.5 * (c - b);
      if (Math.abs(xm) <= tol1 || fb === 0) return b;
      if (Math.abs(e) >= tol1 && Math.abs(fa) > Math.abs(fb)) {
        let s = fb / fa;
        let p, q;
        if (a === c) {
          p = 2 * xm * s;
          q = 1 - s;
        } else {
          q = fa / fc;
          const r = fb / fc;
          p = s * (2 * xm * q * (q - r) - (b - a) * (r - 1));
          q = (q - 1) * (r - 1) * (s - 1);
        }
        if (p > 0) q = -q;
        p = Math.abs(p);
        const min1 = 3 * xm * q - Math.abs(tol1 * q);
        const min2 = Math.abs(e * q);
        if (2 * p < Math.min(min1, min2)) {
          e = d;
          d = p / q;
        } else {
          d = xm;
          e = d;
        }
      } else {
        d = xm;
        e = d;
      }
      a = b;
      fa = fb;
      b += Math.abs(d) > tol1 ? d : xm > 0 ? tol1 : -tol1;
      fb = fn(b);
    }
    return b;
  }

  function simulateForward(solute, mAdded, mWaterInit, tInitial, cCal = 0.0, deltaHJG = null) {
    const mAdd = Math.max(0.0, mAdded);
    const dh = deltaHJG !== null ? deltaHJG : solute.deltaHSolnJG;
    const qPerG = -dh;

    if (mAdd <= 1e-12) {
      const bd = thermalInertiaBreakdown(solute, mWaterInit, 0, tInitial);
      return {
        mAdded: 0,
        mDissolved: 0,
        mExcess: 0,
        isSaturated: false,
        tInitial,
        tFinal: tInitial,
        deltaT: 0,
        qDissJ: 0,
        avgCp: bd.cpSoln,
        breakdown: bd,
      };
    }

    function residual(tF) {
      const mMax = maxDissolvedMass(solute, mWaterInit, tF);
      const mDiss = Math.min(mAdd, mMax);
      const mExc = Math.max(0.0, mAdd - mDiss);
      const { qJ } = integrateSolutionHeat(solute, mWaterInit, mDiss, tInitial, tF, mExc);
      return qJ + cCal * (tF - tInitial) - mDiss * qPerG;
    }

    let tLow = tInitial - 60.0;
    let tHigh = tInitial + 100.0;
    while (tLow > -250.0 && residual(tLow) > 0) tLow -= 60.0;
    while (tHigh < 500.0 && residual(tHigh) < 0) tHigh += 80.0;

    const tFinal = brentq(residual, tLow, tHigh, 1e-6);
    const mMaxF = maxDissolvedMass(solute, mWaterInit, tFinal);
    const isSaturated = mAdd > mMaxF + 1e-9;
    const mDissF = Math.min(mAdd, mMaxF);
    const mExcF = Math.max(0.0, mAdd - mDissF);
    const { avgCp } = integrateSolutionHeat(solute, mWaterInit, mDissF, tInitial, tFinal, mExcF);
    const bd = thermalInertiaBreakdown(solute, mWaterInit, mDissF, 0.5 * (tInitial + tFinal));

    return {
      mAdded: mAdd,
      mDissolved: mDissF,
      mExcess: mExcF,
      isSaturated,
      tInitial,
      tFinal,
      deltaT: tFinal - tInitial,
      qDissJ: mDissF * qPerG,
      avgCp,
      breakdown: bd,
    };
  }

  function extractEffectiveEnthalpy(solute, mTest, mWater, tInitial, deltaTMeasured, cCal) {
    const tPeak = tInitial + deltaTMeasured;
    const mMax = maxDissolvedMass(solute, mWater, tPeak);
    const mDiss = Math.min(mTest, mMax);
    const mExc = Math.max(0.0, mTest - mDiss);
    const { qJ, avgCp } = integrateSolutionHeat(solute, mWater, mDiss, tInitial, tPeak, mExc);
    const qCal = cCal * deltaTMeasured;
    const qTotalJ = qJ + qCal;
    const qPerGEff = qTotalJ / mDiss;
    const deltaHEffJG = -qPerGEff;
    const deltaHEffKjMol = (deltaHEffJG * solute.molarMass) / 1000.0;
    const noCal = simulateForward(solute, mTest, mWater, tInitial, 0.0, deltaHEffJG);
    return {
      mTest,
      mDissolved: mDiss,
      mWater,
      tInitial,
      tPeak,
      deltaTMeasured,
      cCal,
      qSolnJ: qJ,
      qCalJ: qCal,
      qTotalJ,
      avgCpTrial: avgCp,
      qPerGEff,
      deltaHEffJG,
      deltaHEffKjMol,
      noCalDeltaT: noCal.deltaT,
    };
  }

  function solveTargetMass(solute, waterMl, tInitial, targetDeltaT, deltaHEffJG = null, cCalVerify = null) {
    const mW = waterMl;
    const dh = deltaHEffJG !== null ? deltaHEffJG : solute.deltaHSolnJG;
    if (dh === null || dh === undefined || !Number.isFinite(dh)) {
      return { error: "No NIST ΔH_soln available for this solute. Enter Experimental Data on the right to calibrate ΔH_eff." };
    }
    const qPerG = -dh;
    if (targetDeltaT * qPerG <= 0) {
      const nature = dh < 0 ? "exothermic (heats up, ΔT > 0)" : "endothermic (cools down, ΔT < 0)";
      return {
        error: `Sign mismatch: ${solute.formula} is ${nature} (ΔH = ${(dh / 1000).toFixed(4)} kJ/g), so it cannot achieve ΔT = ${targetDeltaT > 0 ? "+" : ""}${targetDeltaT.toFixed(1)} °C.`,
      };
    }

    const tTarget = tInitial + targetDeltaT;
    let mSat = maxDissolvedMass(solute, mW, tTarget);
    const hasSolubilityLimit = Number.isFinite(mSat);
    const mUpper = hasSolubilityLimit ? mSat : 10.0 * mW;

    const satForward = simulateForward(solute, mUpper, mW, tInitial, 0.0, dh);

    // AP models
    const waterOnlyMass = (mW * WATER_CP_NAIVE * targetDeltaT) / qPerG;
    const denomNaive = qPerG - WATER_CP_NAIVE * targetDeltaT;
    const naiveValid = (qPerG > 0 && denomNaive > 1e-9) || (qPerG < 0 && denomNaive < -1e-9);
    const naiveMass = naiveValid ? (mW * WATER_CP_NAIVE * targetDeltaT) / denomNaive : null;

    let solubilityLimited = false;
    let requiredMass = null;
    let solForward = satForward;

    if (Math.abs(satForward.deltaT) + 1e-6 < Math.abs(targetDeltaT)) {
      solubilityLimited = true;
    } else {
      requiredMass = brentq(
        (mGuess) => simulateForward(solute, mGuess, mW, tInitial, 0.0, dh).deltaT - targetDeltaT,
        1e-6,
        mUpper,
        1e-6
      );
      solForward = simulateForward(solute, requiredMass, mW, tInitial, 0.0, dh);
    }

    let calPassDeltaT = null;
    if (cCalVerify !== null && cCalVerify > 0 && requiredMass !== null) {
      calPassDeltaT = simulateForward(solute, requiredMass, mW, tInitial, cCalVerify, dh).deltaT;
    }

    return {
      error: null,
      solute,
      waterMl: mW,
      tInitial,
      targetDeltaT,
      tTarget,
      deltaHJGUsed: dh,
      usedExperimental: deltaHEffJG !== null,
      hasSolubilityLimit,
      mSatAtTarget: mSat,
      solubilityLimited,
      maxAchievableDeltaT: satForward.deltaT,
      requiredMass,
      solForward,
      calPassDeltaT,
      ap: {
        physicsMass: requiredMass,
        physicsCp: solForward.avgCp,
        physicsC: solForward.breakdown.cTotal,
        naiveMass,
        naiveCp: WATER_CP_NAIVE,
        naiveC: naiveMass !== null ? (mW + naiveMass) * WATER_CP_NAIVE : null,
        waterOnlyMass,
        waterOnlyCp: WATER_CP_NAIVE,
        waterOnlyC: mW * WATER_CP_NAIVE,
      },
    };
  }

  global.CalorimetryEngine = {
    WATER_CP_NAIVE,
    pureWaterCp,
    solutionCp,
    integrateSolutionHeat,
    maxDissolvedMass,
    simulateForward,
    extractEffectiveEnthalpy,
    solveTargetMass,
  };
})(window);
