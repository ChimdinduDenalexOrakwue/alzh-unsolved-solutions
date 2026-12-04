/**
 * Exact mechanistic models matching verify_proof.py and HuntingtonCAG.lean:
 *   1. Theorem 1 — Single-Snapshot Aliasing ("The Autopsy Illusion")
 *      - Baseline Model: Theorem 1(c) exact closed-form affine-death family
 *      - Steep Threshold Model: Theorem 1(b) universal Karlin-Proschan MLR family
 *   2. Theorem 3(b1) & Theorem 2 — 5-Allele Huntington's Cohort Paradox & Two-Age Shatter
 *   3. Theorems 4–5 — Calibrated Handsaker-2025 Striatal MSN Conditioning & Information Collapse
 */

import {
  bisect,
  convExp,
  expmBidiagCol,
  invertTwoAge,
  solveAugmentedCTMC,
} from './ctmc.ts';

export type Theorem1Preset = 'baseline' | 'threshold';

export interface Theorem1Point {
  cag: number;
  lamBase: number;
  muBase: number;
  lamShift: number;
  muShift: number;
  pBase: number;
  pShift: number;
  qBase: number;
  qShift: number;
}

export interface Theorem1Result {
  preset: Theorem1Preset;
  k0: number;
  T: number;
  c: number;
  cMax: number;
  points: Theorem1Point[];
  SBase: number;
  SShift: number;
  maxHistDiff: number;
  survDiff: number;
  maxLamDelta: number;
  maxMuDelta: number;
  lamRatioAtPeak: number;
  muRatioAtTail: number;
}

export const THEOREM1_C_MAX = 0.042;

/**
 * Computes exact Theorem 1 baseline vs aliased models via live CTMC forward propagation.
 * Preset 'baseline' implements Theorem 1(c) (exact affine-death family, verify_proof.py Check 3b).
 * Preset 'threshold' implements Theorem 1(b) (universal Karlin-Proschan MLR construction).
 */
export function computeTheorem1(preset: Theorem1Preset, cRaw: number): Theorem1Result {
  const c = Math.max(0, Math.min(THEOREM1_C_MAX, cRaw));
  const k0 = 42;
  const displayBins = 13; // CAG 42..54

  if (preset === 'baseline') {
    const T = 50;
    const K = 28; // CAG 42..69 (tail < 1e-20)
    const lam0 = 0.04;
    const gam0 = 0.10; // mu0 = 0.06
    const x = c * T;
    const lamShiftScalar = x < 1e-9 ? lam0 : (lam0 * x) / (1 - Math.exp(-x));

    const lBase = new Float64Array(K - 1);
    const gBase = new Float64Array(K);
    const lShift = new Float64Array(K - 1);
    const gShift = new Float64Array(K);

    for (let i = 0; i < K; i++) {
      gBase[i] = gam0;
      gShift[i] = gam0 + c * i;
      if (i < K - 1) {
        lBase[i] = lam0;
        lShift[i] = lamShiftScalar;
      }
    }

    const qBase = expmBidiagCol(lBase, gBase, T, 0);
    const qShift = expmBidiagCol(lShift, gShift, T, 0);

    let SBase = 0;
    let SShift = 0;
    for (let i = 0; i < K; i++) {
      SBase += qBase[i];
      SShift += qShift[i];
    }

    const points: Theorem1Point[] = [];
    let maxHistDiff = 0;
    let maxLamDelta = 0;
    let maxMuDelta = 0;
    for (let i = 0; i < displayBins; i++) {
      const pB = qBase[i] / SBase;
      const pS = qShift[i] / SShift;
      const muB = gBase[i] - lBase[i];
      const muS = gShift[i] - lShift[i];
      maxHistDiff = Math.max(maxHistDiff, Math.abs(pS - pB));
      maxLamDelta = Math.max(maxLamDelta, Math.abs(lShift[i] - lBase[i]));
      maxMuDelta = Math.max(maxMuDelta, Math.abs(muS - muB));
      points.push({
        cag: k0 + i,
        lamBase: lBase[i],
        muBase: muB,
        lamShift: lShift[i],
        muShift: muS,
        pBase: pB,
        pShift: pS,
        qBase: qBase[i],
        qShift: qShift[i],
      });
    }

    return {
      preset,
      k0,
      T,
      c,
      cMax: THEOREM1_C_MAX,
      points,
      SBase,
      SShift,
      maxHistDiff,
      survDiff: Math.abs(SShift - SBase),
      maxLamDelta,
      maxMuDelta,
      lamRatioAtPeak: lamShiftScalar / lam0,
      muRatioAtTail: points[displayBins - 1].muShift / points[displayBins - 1].muBase,
    };
  }

  // Preset 'threshold': Theorem 1(b) universal Karlin-Proschan MLR aliasing
  // on an accelerating expansion + steep logistic threshold death curve.
  const T = 14;
  const K = 24; // CAG 42..65 (tail < 1e-14)
  const lBase = new Float64Array(K - 1);
  const mBase = new Float64Array(K);
  const gBase = new Float64Array(K);

  for (let i = 0; i < K; i++) {
    const cag = k0 + i;
    const lam = 0.085 + 0.016 * i + 0.0008 * i * i;
    const mu = 0.095 + 0.32 / (1 + Math.exp(-(cag - 48) / 1.3));
    if (i < K - 1) {
      lBase[i] = lam;
      gBase[i] = lam + mu;
    } else {
      gBase[i] = mu + lam;
    }
    mBase[i] = mu;
  }

  const qBase = expmBidiagCol(lBase, gBase, T, 0);
  const s = (c / THEOREM1_C_MAX) * 0.92; // s in [0, 0.92]

  const lShift = lBase.slice();
  const gShift = new Float64Array(K);
  gShift[0] = gBase[0];

  if (s <= 1e-12) {
    for (let i = 0; i < K; i++) gShift[i] = gBase[i];
  } else {
    // Theorem 1(b) perturbation at k* = k0 (i = 0) where mu_0 > 0:
    // keep gamma'_0 = gamma_0, boost lam'_0 = lam_0 + s * mu_0, then solve
    // gamma'_k > gamma_k inductively for all k > k0 via exact 1D bisection!
    lShift[0] = lBase[0] + s * mBase[0];
    let prodL = lShift[0];
    const gSolved: number[] = [gShift[0]];

    for (let i = 1; i < K; i++) {
      const targetQ = qBase[i];
      const f = (gProbe: number) => prodL * convExp([...gSolved, gProbe], T) - targetQ;
      const gLo = gBase[i];
      let gHi = gBase[i] + 0.5;
      while (f(gHi) > 0 && gHi < 200) {
        gHi = gBase[i] + (gHi - gBase[i]) * 2;
      }
      const gi = bisect(f, gLo, gHi, 1e-13, 110);
      gSolved.push(gi);
      gShift[i] = gi;
      if (i < K - 1) {
        prodL *= lShift[i];
      }
    }
  }

  const qShift = expmBidiagCol(lShift, gShift, T, 0);
  let SBase = 0;
  let SShift = 0;
  for (let i = 0; i < K; i++) {
    SBase += qBase[i];
    SShift += qShift[i];
  }

  const points: Theorem1Point[] = [];
  let maxHistDiff = 0;
  let maxLamDelta = 0;
  let maxMuDelta = 0;
  for (let i = 0; i < displayBins; i++) {
    const pB = qBase[i] / SBase;
    const pS = qShift[i] / SShift;
    const muB = gBase[i] - lBase[i];
    const muS = gShift[i] - lShift[i];
    maxHistDiff = Math.max(maxHistDiff, Math.abs(pS - pB));
    maxLamDelta = Math.max(maxLamDelta, Math.abs(lShift[i] - lBase[i]));
    maxMuDelta = Math.max(maxMuDelta, Math.abs(muS - muB));
    points.push({
      cag: k0 + i,
      lamBase: lBase[i],
      muBase: muB,
      lamShift: lShift[i],
      muShift: muS,
      pBase: pB,
      pShift: pS,
      qBase: qBase[i],
      qShift: qShift[i],
    });
  }

  return {
    preset,
    k0,
    T,
    c,
    cMax: THEOREM1_C_MAX,
    points,
    SBase,
    SShift,
    maxHistDiff,
    survDiff: Math.abs(SShift - SBase),
    maxLamDelta,
    maxMuDelta,
    lamRatioAtPeak: lShift[0] / lBase[0],
    muRatioAtTail: points[4].muShift / points[4].muBase,
  };
}

// =============================================================================
// Module 2: Theorem 3(b1) 5-Allele HD Cohort Paradox & Theorem 2 Two-Age Shatter
// =============================================================================

export const HD_COHORT_ALLELES = [40, 41, 42, 43, 44] as const;
export const HD_COHORT_AGES = [60, 55, 50, 45, 40] as const;

export interface CohortRateRow {
  cag: number;
  lamA: number;
  muA: number;
  gamA: number;
  lamB: number;
  muB: number;
  gamB: number;
  inSwapWindow: boolean;
}

export interface CohortSliceResult {
  allele: number;
  age: number;
  cags: number[];
  pA: number[];
  pB: number[];
  SA: number;
  SB: number;
  maxHistDiff: number;
  survDiff: number;
}

export interface CohortParadoxResult {
  swapStrength: number;
  lambdaScale: number;
  rho: number;
  rates: CohortRateRow[];
  slices: CohortSliceResult[];
  overallMaxHistDiff: number;
  overallMaxSurvDiff: number;
  // Raw full arrays starting at k0 = 40 for downstream Theorem 2 evaluation
  lA: Float64Array;
  gA: Float64Array;
  lB: Float64Array;
  gB: Float64Array;
}

export interface TwoAgeShatterResult {
  allele: number;
  T1: number;
  T2: number;
  cags: number[];
  pA_T1: number[];
  pB_T1: number[];
  pA_T2: number[];
  pB_T2: number[];
  SA_T1: number;
  SB_T1: number;
  SA_T2: number;
  SB_T2: number;
  maxDiffT1: number;
  maxDiffT2: number;
  survDiffT2: number;
  peakSplitCag: number;
  peakSplitRatio: number;
  // Live Algorithm 1 (Theorem 2) recovery verification from Model A (T1, T2)
  recoveredS2Err: number;
  recoveredMaxRateErr: number;
}

/**
 * Exact Theorem 3(b1) non-asymptotic coupling construction for the illustrative
 * simulated 5-allele HD cohort (40..44 CAG at 60..40 yr; verify_proof.py Check 5a).
 * swapStrength = 1.0 reproduces the exact Figure 2 / Theorem 3(b1) parameters.
 */
export function computeCohortParadox(swapStrengthRaw: number): CohortParadoxResult {
  const swapStrength = Math.max(0, Math.min(1, swapStrengthRaw));
  const alleles = HD_COHORT_ALLELES;
  const ages = HD_COHORT_AGES;
  const m = alleles.length;
  const a0 = alleles[0];
  const aMax = alleles[m - 1];
  const idxMax = aMax - a0; // 4

  const lambdaScale = Math.log(6 * m + 2) / ages[m - 1]; // ln(32) / 40 = 0.0866434
  const gLo = 2 * lambdaScale;
  const gHi = (2 + 2 * swapStrength) * lambdaScale;

  const gamMap = new Map<number, number>();
  gamMap.set(aMax, lambdaScale);

  const JVal = (aStart: number, TVal: number, gProbe: number, gm: Map<number, number>) => {
    const nodes: number[] = [];
    for (let k = aStart; k <= aMax; k++) {
      nodes.push(gm.get(k)!);
    }
    nodes.push(gProbe);
    return convExp(nodes, TVal);
  };

  let rho = 1;
  if (swapStrength > 1e-9) {
    rho = JVal(aMax, ages[m - 1], gHi, gamMap) / JVal(aMax, ages[m - 1], gLo, gamMap);
    for (let j = m - 2; j >= 0; j--) {
      const aJ = alleles[j];
      const aNext = alleles[j + 1];
      const TJ = ages[j];
      const Rj = (beta: number) => {
        const gt = new Map(gamMap);
        for (let k = aJ; k < aNext; k++) gt.set(k, beta);
        return JVal(aJ, TJ, gHi, gt) / JVal(aJ, TJ, gLo, gt);
      };
      // Lower bracket strictly above rho; guaranteed as beta -> 0+
      const thetaJ = 0.5 + (j + 1) / (2 * m);
      let bLo = thetaJ * lambdaScale;
      while (Rj(bLo) <= rho && bLo > 1e-4 * lambdaScale) {
        bLo *= 0.5;
      }
      let bHi = 2 * lambdaScale;
      while (Rj(bHi) >= rho && bHi < 100 * lambdaScale) {
        bHi *= 2;
      }
      const betaStar = bisect((b) => Rj(b) - rho, bLo, bHi, 1e-13, 120);
      for (let k = aJ; k < aNext; k++) {
        gamMap.set(k, betaStar);
      }
    }
  } else {
    // At swapStrength = 0, use the smooth limit rates so curves stay well-behaved
    for (let j = 0; j < m - 1; j++) {
      gamMap.set(alleles[j], lambdaScale * (1.25 - 0.05 * j));
    }
  }

  // Shared non-explosive tail (lambda_k = 1.0, gamma_k = 2.0 => mu_k = 1.0)
  // Extended to K = 60 (CAG 40..99) so tail mass < 1e-15!
  const K = 60;
  const gA = new Float64Array(K);
  const gB = new Float64Array(K);
  const lA = new Float64Array(K - 1);
  const lB = new Float64Array(K - 1);

  for (let i = 0; i <= idxMax; i++) {
    const g = gamMap.get(a0 + i)!;
    gA[i] = g;
    gB[i] = g;
  }
  gA[idxMax + 1] = gLo;
  gA[idxMax + 2] = gHi;
  gB[idxMax + 1] = gHi;
  gB[idxMax + 2] = gLo;

  for (let i = idxMax + 3; i < K; i++) {
    gA[i] = 2.0;
    gB[i] = 2.0;
  }

  for (let i = 0; i < idxMax; i++) {
    lA[i] = 0.5 * gA[i];
    lB[i] = 0.5 * gB[i];
  }
  lA[idxMax] = 0.5 * rho * gA[idxMax];
  lB[idxMax] = 0.5 * gB[idxMax];
  lA[idxMax + 1] = lambdaScale;
  lB[idxMax + 1] = rho * lambdaScale;
  lA[idxMax + 2] = lambdaScale;
  lB[idxMax + 2] = lambdaScale;
  for (let i = idxMax + 3; i < K - 1; i++) {
    lA[i] = 1.0;
    lB[i] = 1.0;
  }

  const rates: CohortRateRow[] = [];
  for (let i = 0; i < 9; i++) {
    // Display CAG 40..48
    rates.push({
      cag: a0 + i,
      lamA: lA[i],
      muA: gA[i] - lA[i],
      gamA: gA[i],
      lamB: lB[i],
      muB: gB[i] - lB[i],
      gamB: gB[i],
      inSwapWindow: a0 + i >= aMax && a0 + i <= aMax + 2,
    });
  }

  const slices: CohortSliceResult[] = [];
  let overallMaxHistDiff = 0;
  let overallMaxSurvDiff = 0;

  for (let j = 0; j < m; j++) {
    const col = alleles[j] - a0;
    const T = ages[j];
    const qA = expmBidiagCol(lA, gA, T, col);
    const qB = expmBidiagCol(lB, gB, T, col);

    let SA = 0;
    let SB = 0;
    for (let i = col; i < K; i++) {
      SA += qA[i];
      SB += qB[i];
    }

    const displayLen = 9;
    const cags: number[] = [];
    const pA: number[] = [];
    const pB: number[] = [];
    let maxHistDiff = 0;
    for (let d = 0; d < displayLen; d++) {
      const idx = col + d;
      const pa = qA[idx] / SA;
      const pb = qB[idx] / SB;
      cags.push(a0 + idx);
      pA.push(pa);
      pB.push(pb);
      maxHistDiff = Math.max(maxHistDiff, Math.abs(pb - pa));
    }
    const survDiff = Math.abs(SB - SA);
    overallMaxHistDiff = Math.max(overallMaxHistDiff, maxHistDiff);
    overallMaxSurvDiff = Math.max(overallMaxSurvDiff, survDiff);

    slices.push({
      allele: alleles[j],
      age: T,
      cags,
      pA,
      pB,
      SA,
      SB,
      maxHistDiff,
      survDiff,
    });
  }

  return {
    swapStrength,
    lambdaScale,
    rho,
    rates,
    slices,
    overallMaxHistDiff,
    overallMaxSurvDiff,
    lA,
    gA,
    lB,
    gB,
  };
}

/**
 * Evaluates Mode B (Theorem 2): adding ONE second donor age T2 at k0 = 44 CAG
 * immediately separates Model A and Model B and allows exact 1D-bisection recovery!
 */
export function computeTwoAgeShatter(
  paradox: CohortParadoxResult,
  T2Raw: number
): TwoAgeShatterResult {
  const allele = 44;
  const col = allele - HD_COHORT_ALLELES[0]; // 4
  const T1 = 40;
  const T2 = Math.max(5, Math.min(75, T2Raw));
  const K = paradox.gA.length;

  const qA1 = expmBidiagCol(paradox.lA, paradox.gA, T1, col);
  const qB1 = expmBidiagCol(paradox.lB, paradox.gB, T1, col);
  const qA2 = expmBidiagCol(paradox.lA, paradox.gA, T2, col);
  const qB2 = expmBidiagCol(paradox.lB, paradox.gB, T2, col);

  let SA1 = 0;
  let SB1 = 0;
  let SA2 = 0;
  let SB2 = 0;
  for (let i = col; i < K; i++) {
    SA1 += qA1[i];
    SB1 += qB1[i];
    SA2 += qA2[i];
    SB2 += qB2[i];
  }

  const displayLen = 7; // CAG 44..50
  const cags: number[] = [];
  const pA_T1: number[] = [];
  const pB_T1: number[] = [];
  const pA_T2: number[] = [];
  const pB_T2: number[] = [];
  let maxDiffT1 = 0;
  let maxDiffT2 = 0;
  let peakSplitCag = allele + 1;
  let peakSplitRatio = 1;

  for (let d = 0; d < displayLen; d++) {
    const idx = col + d;
    const pa1 = qA1[idx] / SA1;
    const pb1 = qB1[idx] / SB1;
    const pa2 = qA2[idx] / SA2;
    const pb2 = qB2[idx] / SB2;
    cags.push(allele + d);
    pA_T1.push(pa1);
    pB_T1.push(pb1);
    pA_T2.push(pa2);
    pB_T2.push(pb2);
    maxDiffT1 = Math.max(maxDiffT1, Math.abs(pb1 - pa1));
    const diff2 = Math.abs(pb2 - pa2);
    if (diff2 > maxDiffT2) {
      maxDiffT2 = diff2;
      peakSplitCag = allele + d;
      peakSplitRatio = pa2 > 0 ? pb2 / pa2 : 1;
    }
  }

  // Live Algorithm 1 recovery on Model A when T2 != T1 (for k = 44..47)
  let recoveredS2Err = 0;
  let recoveredMaxRateErr = 0;
  if (Math.abs(T2 - T1) >= 0.5) {
    const tLow = Math.min(T1, T2);
    const tHigh = Math.max(T1, T2);
    const pLow = T1 < T2 ? pA_T1 : pA_T2;
    const pHigh = T1 < T2 ? pA_T2 : pA_T1;
    const sLow = T1 < T2 ? SA1 : SA2;
    const sHighTrue = T1 < T2 ? SA2 : SA1;
    const rec = invertTwoAge(pLow, pHigh, sLow, tLow, tHigh, 4);
    recoveredS2Err = Math.abs(rec.S2Recovered - sHighTrue) / sHighTrue;
    for (let d = 0; d < 4; d++) {
      recoveredMaxRateErr = Math.max(
        recoveredMaxRateErr,
        Math.abs(rec.gams[d] - paradox.gA[col + d])
      );
      if (d < 3) {
        recoveredMaxRateErr = Math.max(
          recoveredMaxRateErr,
          Math.abs(rec.lams[d] - paradox.lA[col + d])
        );
      }
    }
  }

  return {
    allele,
    T1,
    T2,
    cags,
    pA_T1,
    pB_T1,
    pA_T2,
    pB_T2,
    SA_T1: SA1,
    SB_T1: SB1,
    SA_T2: SA2,
    SB_T2: SB2,
    maxDiffT1,
    maxDiffT2,
    survDiffT2: Math.abs(SB2 - SA2),
    peakSplitCag,
    peakSplitRatio,
    recoveredS2Err,
    recoveredMaxRateErr,
  };
}

// =============================================================================
// Module 3: Calibrated Handsaker-2025 Striatal MSN Model (Theorems 4 & 5)
// =============================================================================

export interface HandsakerPoint {
  cag: number;
  lam: number;
  mu: number;
  gam: number;
  tauYr: number;
  tauDays: number;
  q45: number;
  q60: number;
  m45Yr: number;
  m60Yr: number;
  dmYr: number;
  dmHours: number;
  dmConstYr: number;
  relCond: number;
  mPathMu: number;
  mPathGam: number;
  mLocalGam: number;
  inflationRatio: number;
}

export interface HandsakerModelResult {
  k0: number;
  T1: number;
  T2: number;
  S45: number;
  S60: number;
  fracGe150At45: number;
  fracGe150At60: number;
  tailQ301At60: number;
  points: HandsakerPoint[]; // indexed by cag - 42 (k = 42..301)
}

let cachedHandsaker: HandsakerModelResult | null = null;

/**
 * Computes the exact calibrated Handsaker et al. (Cell 2025) striatal MSN model
 * matching verify_proof.py Check 6c (k0 = 42, K_hd = 260, T1 = 45 yr, T2 = 60 yr).
 */
export function getHandsakerModel(): HandsakerModelResult {
  if (cachedHandsaker) return cachedHandsaker;

  const k0 = 42;
  const KHd = 260; // k = 42..301
  const T1 = 45;
  const T2 = 60;

  const raw = new Float64Array(KHd);
  let sumInvRaw = 0;
  for (let i = 0; i < KHd; i++) {
    const k = k0 + i;
    const r = Math.pow((k - 36) / 6, 1.5);
    raw[i] = r;
    if (k < 150) {
      sumInvRaw += 1 / r;
    }
  }
  const cScale = sumInvRaw / 55.0; // mean 42 -> 150 transit time = 55 yr

  const lams = new Float64Array(KHd);
  const mus = new Float64Array(KHd);
  const gams = new Float64Array(KHd);
  for (let i = 0; i < KHd; i++) {
    const k = k0 + i;
    lams[i] = cScale * raw[i];
    mus[i] = 0.002 + 2.0 / (1 + Math.exp(-(k - 150) / 4));
    gams[i] = lams[i] + mus[i];
  }

  const aug = solveAugmentedCTMC(lams, gams, T1, T2);
  const points: HandsakerPoint[] = [];

  let sumGe150At45 = 0;
  let sumGe150At60 = 0;

  for (let i = 0; i < KHd; i++) {
    const cag = k0 + i;
    const q45 = aug.q1[i];
    const q60 = aug.q2[i];
    if (cag >= 150) {
      sumGe150At45 += q45;
      sumGe150At60 += q60;
    }
    const m45Yr = q45 > 0 ? aug.v1[i] / q45 : 0;
    const m60Yr = q60 > 0 ? aug.v2[i] / q60 : 0;
    const dmYr = m60Yr - m45Yr;
    const dmHours = dmYr * 365.25 * 24;
    const dmConstYr = (T2 - T1) / (cag - k0 + 1);
    const tauYr = 1 / gams[i];
    const tauDays = tauYr * 365.25;
    const relCond = dmYr > 0 ? 1 / (gams[i] * dmYr) : Infinity;
    const occSum = aug.occ1[i] + aug.occ2[i];
    const mPathMu = occSum > 0 ? 1 / (0.01 * mus[i] * occSum) : Infinity;
    const mPathGam = occSum > 0 ? 1 / (0.01 * gams[i] * occSum) : Infinity;
    const mLocalGam =
      Number.isFinite(relCond) && q45 > 0 && q60 > 0
        ? (relCond * relCond * (1 / q45 + 1 / q60)) / 0.01
        : Infinity;

    points.push({
      cag,
      lam: lams[i],
      mu: mus[i],
      gam: gams[i],
      tauYr,
      tauDays,
      q45,
      q60,
      m45Yr,
      m60Yr,
      dmYr,
      dmHours,
      dmConstYr,
      relCond,
      mPathMu,
      mPathGam,
      mLocalGam,
      inflationRatio: mLocalGam / mPathGam,
    });
  }

  cachedHandsaker = {
    k0,
    T1,
    T2,
    S45: aug.S1,
    S60: aug.S2,
    fracGe150At45: sumGe150At45 / aug.S1,
    fracGe150At60: sumGe150At60 / aug.S2,
    tailQ301At60: aug.q2[KHd - 1],
    points,
  };
  return cachedHandsaker;
}
