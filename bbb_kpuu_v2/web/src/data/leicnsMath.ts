/**
 * Pure TypeScript 5-compartment LeiCNS-PK3.0 CNS ODE integrator & Henderson-Hasselbalch speciation.
 * Matches bbb_kpuu/leicns_pk.py and bbb_kpuu/ionization.py equations verbatim.
 */

export interface LeiCnsInput {
  species: 'human' | 'rat';
  kpuuBrain: number;
  psBbbMlH: number;
  fuPlasma: number;
  fuBrain: number;
  kpuuCellPh: number;
  bcsfbEffluxRatio: number;
  dosingMode: 'oral' | 'infusion';
  cmaxTotalPlasmaNm: number;
  targetKiNm: number;
  durationH: number;
}

export interface LeiCnsOutput {
  times: number[];
  cuPlasma: number[];
  cuEcf: number[];
  cuIcf: number[];
  cuCsf: number[];
  roEcfPct: number[];
  roCsfPct: number[];
  psBbbMlH: number;
  clEffluxMlH: number;
  clUptakeMlH: number;
  kpuuEcfSs: number;
  kpuuIcfSs: number;
  kpuuCsfSs: number;
  kpBrainTotalSs: number;
  csfToEcfRatioSs: number;
  peakCuEcfNm: number;
  peakRoEcfPct: number;
  peakRoCsfPct: number;
}

export function clamp(val: number, lo: number, hi: number): number {
  return Math.max(lo, Math.min(hi, val));
}

function physiology(species: 'human' | 'rat') {
  if (species === 'rat') {
    return {
      vEcf: 0.29,
      vIcf: 1.44,
      vCsf: 0.25,
      qEcf: 0.012,
      qCsf: 0.132,
      bcmMult: 10.0,
    };
  }
  return {
    vEcf: 240.0,
    vIcf: 960.0,
    vCsf: 140.0,
    qEcf: 10.5,
    qCsf: 21.0,
    bcmMult: 10.0,
  };
}

function batemanShape(t: number, ka: number, kel: number): number {
  if (t <= 0) return 0;
  const kMin = Math.min(ka, kel);
  const diff = Math.abs(ka - kel);
  const x = diff * t;
  if (x < 1e-7) {
    const factor = 1 - 0.5 * x + (x * x) / 6 - (x * x * x) / 24;
    return Math.exp(-kMin * t) * t * factor;
  }
  return (Math.exp(-kMin * t) * -Math.expm1(-x)) / diff;
}

function batemanTmax(ka: number, kel: number): number {
  const kMin = Math.min(ka, kel);
  const r = Math.abs(ka - kel) / kMin;
  if (r < 1e-7) {
    return (1 - 0.5 * r + (r * r) / 3 - (r * r * r) / 4) / kMin;
  }
  return Math.log1p(r) / (kMin * r);
}

function unboundPlasma(t: number, inp: LeiCnsInput): number {
  const cuScale = Math.max(1e-6, inp.cmaxTotalPlasmaNm * clamp(inp.fuPlasma, 1e-4, 1.0));
  if (inp.dosingMode === 'infusion') return cuScale;
  if (t <= 0) return 0;
  const ka = 1.2;
  const kel = 0.12;
  const tmax = batemanTmax(ka, kel);
  const peakShape = batemanShape(tmax, ka, kel);
  return Math.max(0, cuScale * (batemanShape(t, ka, kel) / Math.max(peakShape, 1e-300)));
}

export function simulateLeiCns(inp: LeiCnsInput): LeiCnsOutput {
  const phys = physiology(inp.species);
  const ps = Math.max(1e-3, inp.psBbbMlH);
  const kpuu = clamp(inp.kpuuBrain, 0.002, 6.0);
  const kpuuPassive = ps / (ps + phys.qEcf);

  let clEff = 0;
  let clUp = 0;
  if (kpuu < kpuuPassive) {
    clEff = Math.max(0, ps / kpuu - ps - phys.qEcf);
  } else {
    clUp = Math.max(0, kpuu * (ps + phys.qEcf) - ps);
  }

  const psBcsfb = 0.5 * ps;
  const clEffBcsfb = clamp(inp.bcsfbEffluxRatio, 0, 1) * clEff;
  const fuB = clamp(inp.fuBrain, 0.005, 1.0);
  const fuP = clamp(inp.fuPlasma, 0.001, 1.0);
  const kCell = clamp(inp.kpuuCellPh, 0.1, 6.0);

  const kpuuEcfSs = (ps + clUp) / (ps + clEff + phys.qEcf);
  const kpuuIcfSs = kpuuEcfSs * kCell;
  const kpuuCsfSs = (phys.qEcf * kpuuEcfSs + psBcsfb) / (psBcsfb + clEffBcsfb + phys.qCsf);
  const kpBrainTotalSs = kpuuEcfSs * (fuP / fuB);

  // Stiff-safe implicit-Euler / semi-implicit integration with small fixed step (480 substeps)
  // Guarantees unconditional stability even at extreme CL_efflux (Loperamide Kp,uu = 0.005)!
  const nOut = 97;
  const subPerOut = 10;
  const dt = inp.durationH / ((nOut - 1) * subPerOut);

  const psBcm = phys.bcmMult * ps;
  const vIcfEff = phys.vIcf / Math.max(fuB, 0.02);

  let ecf = 0;
  let icf = 0;
  let csf = 0;

  const times: number[] = [];
  const cuPlasma: number[] = [];
  const cuEcf: number[] = [];
  const cuIcf: number[] = [];
  const cuCsf: number[] = [];
  const roEcfPct: number[] = [];
  const roCsfPct: number[] = [];

  const ki = Math.max(0.1, inp.targetKiNm);

  for (let i = 0; i < nOut; i += 1) {
    const tNow = (i / (nOut - 1)) * inp.durationH;
    const cup = unboundPlasma(tNow, inp);
    times.push(tNow);
    cuPlasma.push(cup);
    cuEcf.push(ecf);
    cuIcf.push(icf);
    cuCsf.push(csf);
    roEcfPct.push((100 * ecf) / (ecf + ki));
    roCsfPct.push((100 * csf) / (csf + ki));

    if (i === nOut - 1) break;

    for (let s = 0; s < subPerOut; s += 1) {
      const tStep = tNow + (s + 1) * dt;
      const cupStep = unboundPlasma(tStep, inp);

      // Exact 2x2 backward Euler step for coupled (ECF, ICF):
      // (1 + dt * a11) * ecf_new - dt * a12 * icf_new = ecf + dt * b1
      // -dt * a21 * ecf_new + (1 + dt * a22) * icf_new = icf
      const a11 = (ps + clEff + phys.qEcf + psBcm) / phys.vEcf;
      const a12 = psBcm / (kCell * phys.vEcf);
      const b1 = ((ps + clUp) * cupStep) / phys.vEcf;

      const a21 = psBcm / vIcfEff;
      const a22 = psBcm / (kCell * vIcfEff);

      const m11 = 1 + dt * a11;
      const m12 = -dt * a12;
      const m21 = -dt * a21;
      const m22 = 1 + dt * a22;
      const det = m11 * m22 - m12 * m21;

      const r1 = ecf + dt * b1;
      const r2 = icf;
      const ecfNext = Math.max(0, (m22 * r1 - m12 * r2) / det);
      const icfNext = Math.max(0, (-m21 * r1 + m11 * r2) / det);

      // Exact backward Euler step for CSF driven by ecfNext and cupStep
      const kCsfOut = (psBcsfb + clEffBcsfb + phys.qCsf) / phys.vCsf;
      const csfIn = (phys.qEcf * ecfNext + psBcsfb * cupStep) / phys.vCsf;
      const csfNext = Math.max(0, (csf + dt * csfIn) / (1 + dt * kCsfOut));

      ecf = ecfNext;
      icf = icfNext;
      csf = csfNext;
    }
  }

  return {
    times,
    cuPlasma,
    cuEcf,
    cuIcf,
    cuCsf,
    roEcfPct,
    roCsfPct,
    psBbbMlH: ps,
    clEffluxMlH: clEff,
    clUptakeMlH: clUp,
    kpuuEcfSs,
    kpuuIcfSs,
    kpuuCsfSs,
    kpBrainTotalSs,
    csfToEcfRatioSs: kpuuCsfSs / Math.max(kpuuEcfSs, 1e-9),
    peakCuEcfNm: Math.max(...cuEcf),
    peakRoEcfPct: Math.max(...roEcfPct),
    peakRoCsfPct: Math.max(...roCsfPct),
  };
}

export interface MicrospeciesResult {
  fNeutral: number;
  fCation: number;
  fAnion: number;
  fZwitterion: number;
  netCharge: number;
  kpuuIcfEcf: number;
  kpuuLysosome: number;
  kpuuCellEff: number;
  ionClass: string;
}

export function hendersonHasselbalch(
  pkaAcid: number,
  pkaBase: number,
  ph: number
): MicrospeciesResult {
  const ka = pkaAcid < 13.5 ? 10 ** clamp(ph - pkaAcid, -25, 25) : 0;
  const kb = pkaBase > 0.5 ? 10 ** clamp(pkaBase - ph, -25, 25) : 0;
  const pDep = ka / (1 + ka);
  const pProt = kb / (1 + kb);
  const fZwitterion = pDep * pProt;
  const fCation = pProt * (1 - pDep);
  const fAnion = pDep * (1 - pProt);
  const fNeutral = (1 - pProt) * (1 - pDep);

  const ionSum = (p: number) =>
    1 +
    (pkaBase > 0.5 ? 10 ** clamp(pkaBase - p, -25, 25) : 0) +
    (pkaAcid < 13.5 ? 10 ** clamp(p - pkaAcid, -25, 25) : 0);

  const denom = ionSum(7.3);
  const kpuuIcfEcf = ionSum(7.0) / denom;
  const kpuuLysosome = ionSum(5.0) / denom;
  const kpuuCellEff = 0.99 * kpuuIcfEcf + 0.01 * Math.min(kpuuLysosome, 1000);

  let ionClass = 'Neutral';
  if (pkaAcid <= 6.5 && pkaBase >= 6.5) ionClass = 'Zwitterion';
  else if (pkaAcid <= 6.5 && pkaBase < 6.5) ionClass = 'Strong Acid (anionic)';
  else if (pkaBase >= 8.0 && pkaAcid > 6.5) ionClass = 'Strong Base (cationic)';
  else if (pkaBase >= 6.0 && pkaBase < 8.0 && pkaAcid > 6.5) ionClass = 'Weak Base';

  return {
    fNeutral,
    fCation,
    fAnion,
    fZwitterion,
    netCharge: fCation - fAnion,
    kpuuIcfEcf,
    kpuuLysosome,
    kpuuCellEff,
    ionClass,
  };
}
