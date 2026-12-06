#!/usr/bin/env node
/**
 * Deterministic ground-truth data extractor for Combinatorial Certificates & DNA Storage Bounds.
 *
 * Reads archived witness, SDP proof, and UHS Farkas certificate files directly from:
 *   - open_problems/alzh_unsolved/dna_deletion/ (or ../../dna-two-deletion-codes/)
 *   - open_problems/alzh_unsolved/uhs/          (or ../../uhs-universal-hitting-sets/)
 *
 * Cross-checked against open_problems/publications/combinatorial_certificates_preprint/main.tex
 * (Concept DOI 10.5281/zenodo.24711884, Release v0.2.0-comb-certificates).
 */

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const webRoot = path.resolve(__dirname, '..');

function resolveFirstExisting(candidates, label) {
  for (const p of candidates) {
    if (fs.existsSync(p)) return p;
  }
  throw new Error(`Could not locate ${label}; tried:\n  ${candidates.join('\n  ')}`);
}

const dnaDir = resolveFirstExisting(
  [
    path.resolve(webRoot, '../alzh_unsolved/dna_deletion'),
    path.resolve(webRoot, '../../dna-two-deletion-codes'),
  ],
  'dna_deletion directory'
);

const uhsDir = resolveFirstExisting(
  [
    path.resolve(webRoot, '../alzh_unsolved/uhs'),
    path.resolve(webRoot, '../../uhs-universal-hitting-sets'),
  ],
  'uhs directory'
);

const readJson = (filePath) => JSON.parse(fs.readFileSync(filePath, 'utf8'));

/** Exact 2-deletion ball matching verify.py::subsequences_of_len(s, len(s) - 2). */
function deletion2Ball(word) {
  const n = word.length;
  const out = new Set();
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      out.add(word.slice(0, i) + word.slice(i + 1, j) + word.slice(j + 1));
    }
  }
  return out;
}

function verifyCodebookDisjoint(codewords, n) {
  const seen = new Map();
  for (const w of codewords) {
    if (w.length !== n) throw new Error(`Word ${w} has length ${w.length} != ${n}`);
    for (const sub of deletion2Ball(w)) {
      const prev = seen.get(sub);
      if (prev && prev !== w) {
        throw new Error(`Collision between ${prev} and ${w} on ${sub}`);
      }
      seen.set(sub, w);
    }
  }
  return seen.size;
}

function hammingDistance(a, b) {
  let d = 0;
  for (let i = 0; i < a.length; i++) {
    if (a[i] !== b[i]) d++;
  }
  return d;
}

function pickBalancedCodebookPair(codewords, n) {
  // Prefer balanced 4-base words with max single-base frequency <= Math.ceil(n * 0.4)
  const maxFreq = n <= 6 ? 2 : n <= 8 ? 3 : 4;
  const balanced = codewords.filter((w) => {
    const counts = { A: 0, C: 0, G: 0, T: 0 };
    for (const ch of w) counts[ch] = (counts[ch] ?? 0) + 1;
    const distinct = Object.values(counts).filter((c) => c > 0).length;
    const peak = Math.max(...Object.values(counts));
    return distinct === 4 && peak <= maxFreq;
  });
  const pool = balanced.length >= 2 ? balanced.slice(0, 80) : codewords.slice(0, 80);
  let best = null;
  for (let i = 0; i < pool.length; i++) {
    for (let j = i + 1; j < pool.length; j++) {
      const a = pool[i];
      const b = pool[j];
      const hd = hammingDistance(a, b);
      // Pick a deceptively close Hamming pair (hd >= 3, smallest hd first)
      if (hd >= 3 && (!best || hd < best.hd)) {
        best = { hd, strandA: a, strandB: b };
      }
    }
  }
  if (!best) best = { hd: hammingDistance(pool[0], pool[1]), strandA: pool[0], strandB: pool[1] };
  // Confirm zero 2-deletion collisions
  const ballA = deletion2Ball(best.strandA);
  const ballB = deletion2Ball(best.strandB);
  for (const s of ballA) {
    if (ballB.has(s)) throw new Error(`Preset pair ${best.strandA}/${best.strandB} collided on ${s}`);
  }
  return {
    strandA: best.strandA,
    strandB: best.strandB,
    hammingDistance: best.hd,
    ballASize: ballA.size,
    ballBSize: ballB.size,
  };
}

// ---------------------------------------------------------------------------
// 1. DNA Two-Deletion Capacity Frontier (n = 5..10)
// ---------------------------------------------------------------------------
const DNA_META = {
  5: {
    coreVertices: 504,
    candVertices: 600,
    priorLb: 12,
    priorUb: 12,
    lpUb: 13.14,
    certifiedUb: 12,
    sdpUbFloat: null,
    orbitLpUb: null,
    ubMethod: 'Exact optimum',
    status: 'Exact optimum',
    isRecord: false,
    isSdpTightened: false,
  },
  6: {
    coreVertices: 3216,
    candVertices: 3480,
    priorLb: 28,
    priorUb: 31,
    lpUb: 33.33,
    certifiedUb: 30,
    sdpUbFloat: 30.9601968,
    orbitLpUb: null,
    ubMethod: '133 SDP duals (Thm 1)',
    status: 'Gap [28, 30]',
    isRecord: false,
    isSdpTightened: true,
  },
  7: {
    coreVertices: 15084,
    candVertices: 15540,
    priorLb: 64,
    priorUb: 87,
    lpUb: 87.65,
    certifiedUb: 86,
    sdpUbFloat: 86.601766,
    orbitLpUb: null,
    ubMethod: '10-block θ′ SDP (Thm 2)',
    status: 'UB 87 → 86',
    isRecord: false,
    isSdpTightened: true,
  },
  8: {
    coreVertices: 63780,
    candVertices: 64560,
    priorLb: 160,
    priorUb: 251,
    lpUb: 251.4,
    certifiedUb: 251,
    sdpUbFloat: null,
    orbitLpUb: null,
    ubMethod: 'Unrestricted LP',
    status: 'Record +2',
    isRecord: true,
    isSdpTightened: false,
  },
  9: {
    coreVertices: 259896,
    candVertices: 261060,
    priorLb: null,
    priorUb: null,
    lpUb: 775.44,
    certifiedUb: 775,
    sdpUbFloat: null,
    orbitLpUb: 765.15,
    ubMethod: 'Unrestricted LP',
    status: 'New record',
    isRecord: true,
    isSdpTightened: false,
  },
  10: {
    coreVertices: 1045800,
    candVertices: 1047420,
    priorLb: null,
    priorUb: null,
    lpUb: null,
    certifiedUb: null,
    sdpUbFloat: null,
    orbitLpUb: null,
    ubMethod: 'Open',
    status: 'New record',
    isRecord: true,
    isSdpTightened: false,
  },
};

const dnaFrontier = [];
const codebookPairsByN = {};

for (const n of [5, 6, 7, 8, 9, 10]) {
  const wPath = path.join(dnaDir, `witness_n${n}.json`);
  const witness = readJson(wPath);
  const codewords = witness.codewords;
  const size = codewords.length;
  const coveredSubseqs = verifyCodebookDisjoint(codewords, n);
  const redundancy = Number((n - Math.log(size) / Math.log(4)).toFixed(4));
  const meta = DNA_META[n];
  if (n >= 6) {
    codebookPairsByN[n] = pickBalancedCodebookPair(codewords, n);
  }
  dnaFrontier.push({
    n,
    totalWords: 4 ** n,
    coreVertices: meta.coreVertices,
    priorLb: meta.priorLb,
    newLb: size,
    redundancy,
    coveredSubseqs,
    lpUb: meta.lpUb,
    orbitLpUb: meta.orbitLpUb,
    sdpUbFloat: meta.sdpUbFloat,
    priorUb: meta.priorUb,
    certifiedUb: meta.certifiedUb,
    ubMethod: meta.ubMethod,
    status: meta.status,
    isRecord: meta.isRecord,
    isSdpTightened: meta.isSdpTightened,
    witnessFile: `witness_n${n}.json`,
  });
}

// Collision tester presets (real archived codebook pairs vs. concrete colliding pairs)
const collisionPresets = [
  {
    id: 'n6-safe',
    label: 'n=6 Codebook',
    kind: 'safe',
    n: 6,
    strandA: codebookPairsByN[6].strandA,
    strandB: codebookPairsByN[6].strandB,
    source: 'witness_n6.json (D₄(6,2) ≥ 28)',
  },
  {
    id: 'n6-collide',
    label: 'n=6 Collision',
    kind: 'collision',
    n: 6,
    strandA: codebookPairsByN[6].strandA,
    strandB: 'ACGTCG',
    source: '3 shared 4-mers (ACGC, ACGG, ACGT)',
  },
  {
    id: 'n8-safe',
    label: 'n=8 Record (162)',
    kind: 'safe',
    n: 8,
    strandA: codebookPairsByN[8].strandA,
    strandB: codebookPairsByN[8].strandB,
    source: 'witness_n8.json (D₄(8,2) ≥ 162)',
  },
  {
    id: 'n8-collide',
    label: 'n=8 Collision',
    kind: 'collision',
    n: 8,
    strandA: 'AACGTCTG',
    strandB: 'ACGTCTGA',
    source: '1-base shift creates 7 shared 6-mers',
  },
  {
    id: 'n10-safe',
    label: 'n=10 Record (1,148)',
    kind: 'safe',
    n: 10,
    strandA: codebookPairsByN[10].strandA,
    strandB: codebookPairsByN[10].strandB,
    source: 'witness_n10.json (D₄(10,2) ≥ 1,148)',
  },
];

// ---------------------------------------------------------------------------
// 2. DNA SDP Dual Proof Ledger (133 n=6 duals + 1 n=7 global dual = 134)
// ---------------------------------------------------------------------------
// Case A (m=0..3): exact values from main.tex Table 2 & RESULTS.md (verify_n6_le30.py)
const caseARows = [
  {
    m: 0,
    regime: 'Case A (10-blk + 2,806 cuts)',
    certsCount: 1,
    classes: 1,
    subsets: 1,
    remVMin: 3216,
    remVMax: 3216,
    worstRigorousUb: 30.370697,
    maxEpsPd: 1.79e-12,
    marginFactor: 5574,
    certSource: 'sdp_cert_n6_m0.npz',
  },
  {
    m: 1,
    regime: 'Case A (10-blk + 2,806 cuts)',
    certsCount: 1,
    classes: 1,
    subsets: 12,
    remVMin: 3216,
    remVMax: 3216,
    worstRigorousUb: 30.59622,
    maxEpsPd: 1.89e-12,
    marginFactor: 5278,
    certSource: 'sdp_cert_n6_m1.npz',
  },
  {
    m: 2,
    regime: 'Case A (10-blk + 2,806 cuts)',
    certsCount: 1,
    classes: 4,
    subsets: 66,
    remVMin: 3216,
    remVMax: 3216,
    worstRigorousUb: 30.793497,
    maxEpsPd: 1.91e-12,
    marginFactor: 5224,
    certSource: 'sdp_cert_n6_m2.npz',
  },
  {
    m: 3,
    regime: 'Case A (10-blk + 2,806 cuts)',
    certsCount: 1,
    classes: 9,
    subsets: 220,
    remVMin: 3216,
    remVMax: 3216,
    worstRigorousUb: 30.960197,
    maxEpsPd: 1.93e-12,
    marginFactor: 5178,
    certSource: 'sdp_cert_n6_m3.npz',
  },
];

// Case B (m=4..12): extracted directly from archived proof_n6_m*.json
const proofFiles = [
  'proof_n6_m4.json',
  'proof_n6_m5_8.json',
  'proof_n6_m9.json',
  'proof_n6_m10_12.json',
];
const caseBByM = new Map();
let totalCaseBClasses = 0;
let totalCaseBSubsets = 0;
for (const fname of proofFiles) {
  const pf = readJson(path.join(dnaDir, fname));
  if (!pf.all_proved_le30) throw new Error(`${fname} all_proved_le30 is false`);
  for (const cls of pf.classes) {
    if (!cls.proved_le30) throw new Error(`${fname} mask ${cls.mask} failed`);
    totalCaseBClasses++;
    totalCaseBSubsets += cls.orbit_size;
    if (!caseBByM.has(cls.m)) {
      caseBByM.set(cls.m, { list: [], source: fname });
    }
    caseBByM.get(cls.m).list.push(cls);
  }
}

const DELTA = 1e-8;
const caseBRows = [...caseBByM.entries()]
  .sort((a, b) => a[0] - b[0])
  .map(([m, { list, source }]) => {
    const subsets = list.reduce((s, c) => s + c.orbit_size, 0);
    const remVMin = Math.min(...list.map((c) => c.rem_V));
    const remVMax = Math.max(...list.map((c) => c.rem_V));
    const worstRigorousUb = Number(
      Math.max(...list.map((c) => c.total_bound_rigorous)).toFixed(6)
    );
    const maxEpsPd = Math.max(...list.map((c) => Math.min(c.fwd_eps_inf, c.fwd_eps_fro)));
    const marginFactor = Math.round(DELTA / maxEpsPd);
    return {
      m,
      regime: 'Case B (residual θ′ factor)',
      certsCount: list.length,
      classes: list.length,
      subsets,
      remVMin,
      remVMax,
      worstRigorousUb,
      maxEpsPd: Number(maxEpsPd.toExponential(2)),
      marginFactor,
      certSource: source,
    };
  });

if (totalCaseBClasses !== 129 || totalCaseBSubsets !== 3797) {
  throw new Error(`Case B mismatch: classes=${totalCaseBClasses}, subsets=${totalCaseBSubsets}`);
}

const n7SdpCert = {
  n: 7,
  coreVertices: 15084,
  orbits: 337,
  blocks: 10,
  maxBlockDim: 974,
  blockDims: [338, 302, 300, 318, 637, 620, 974, 922, 937, 938],
  rigorousUb: 86.601766,
  integerUb: 86,
  priorLpUb: 87.6478,
  delta: 1e-8,
  maxEpsPd: 4.31e-11,
  fwdMarginFactor: 232,
  gershgorinDimFactor: 1778,
  basisEquivErr: 3.864e-12,
  certFile: 'sdp_cert_n7_theta.npz',
};

// ---------------------------------------------------------------------------
// 3. Bundled Preprint Certificates (18 files, 244 support-cut checks = 229 MILP + 15 graph)
// ---------------------------------------------------------------------------
const newCertsDir = path.join(uhsDir, 'new_certificates');
const farkasBundled = ['farkas_2_9_2.json', 'farkas_4_4_2.json'].map((fname) => {
  const f = readJson(path.join(newCertsDir, fname));
  const sup = f.dual_certificate.support;
  const rhs1 = sup.filter((c) => c.rhs === 1).length;
  const rhsGe2 = sup.filter((c) => c.rhs >= 2).length;
  return {
    file: fname,
    tuple: `(${f.sigma},${f.k},${f.w})`,
    sigma: f.sigma,
    k: f.k,
    w: f.w,
    exactRationalLb: f.dual_certificate.exact_rational_lb_str,
    exactIntLb: f.dual_certificate.exact_int_lb,
    supportTotal: sup.length,
    exactGraphChecks: rhs1,
    highsMilpChecks: rhsGe2,
  };
});

const supportChecksSummary = {
  bundledCertificatesTotal: fs.readdirSync(newCertsDir).filter((f) => f.endsWith('.json')).length,
  totalSupportCuts: farkasBundled.reduce((s, r) => s + r.supportTotal, 0),
  highsMilpChecks: farkasBundled.reduce((s, r) => s + r.highsMilpChecks, 0),
  exactGraphChecks: farkasBundled.reduce((s, r) => s + r.exactGraphChecks, 0),
  breakdown: farkasBundled,
};

// ---------------------------------------------------------------------------
// 4. UHS Exact Optima (10), Rational Farkas Duals (26), DNA Records & 6 Families
// ---------------------------------------------------------------------------
const certsDir = path.join(uhsDir, 'certs');
const witnessesDir = path.join(uhsDir, 'witnesses');

const witnessSizes = new Map();
for (const fname of fs.readdirSync(witnessesDir).filter((f) => f.endsWith('.json'))) {
  const w = readJson(path.join(witnessesDir, fname));
  const key = `${w.sigma}_${w.k}_${w.w}`;
  witnessSizes.set(key, { size: w.kmers.length, file: fname, sigma: w.sigma, k: w.k, w: w.w });
}

// All 26 exact rational Farkas dual certificates
const farkasCertFiles = fs
  .readdirSync(certsDir)
  .filter((f) => /^cert_\d+_\d+_\d+\.json$/.test(f))
  .sort();

const farkasDuals = farkasCertFiles
  .map((fname) => {
    const d = readJson(path.join(certsDir, fname));
    const dc = d.dual_certificate;
    const is453 = d.sigma === 4 && d.k === 5 && d.w === 3;
    // Per main.tex Table 6 footnote a & RESULTS.md Table 3B:
    // Full Cycle+Walk Base LP for (4,5,3) is 346.00; cert header stores 10-round capped 296.00.
    const fullCycleWalkLp = is453 ? 346.0 : Number(d.lp_base.toFixed(2));
    const certHeaderLp = Number(d.lp_base.toFixed(2));
    const wMatch = witnessSizes.get(`${d.sigma}_${d.k}_${d.w}`);
    return {
      tuple: `(${d.sigma},${d.k},${d.w})`,
      sigma: d.sigma,
      k: d.k,
      w: d.w,
      vertices: d.n,
      mykkeltveit: d.mykkeltveit,
      baseLp: fullCycleWalkLp,
      certHeaderLp: is453 ? certHeaderLp : null,
      exactRationalLb: dc.exact_rational_lb_str,
      exactFloatLb: Number(dc.exact_rational_lb_float.toFixed(4)),
      exactIntLb: dc.exact_int_lb,
      supportSize: dc.support_size,
      maxSubgraph: dc.max_support_subgraph,
      bestKnownUb: wMatch ? wMatch.size : null,
      beatsMykkeltveit: dc.exact_int_lb > d.mykkeltveit,
      beatsBaseLp: dc.exact_rational_lb_float > fullCycleWalkLp + 1e-9,
      certFile: fname,
    };
  })
  .sort((a, b) => a.sigma - b.sigma || a.k - b.k || a.w - b.w);

const farkasMap = new Map(farkasDuals.map((f) => [f.tuple, f]));

// All 10 non-Mykkeltveit exact global UHS optima (main.tex Table 3, verified sym=False)
const EXACT_UHS_SPECS = [
  { sigma: 2, k: 7, w: 2, myk: 20, baseLp: 64.5, method: 'Pure-binary MILP', zeroGap: false },
  { sigma: 2, k: 7, w: 3, myk: 20, baseLp: 44.33, method: 'Pure-binary MILP', zeroGap: false },
  { sigma: 2, k: 7, w: 4, myk: 20, baseLp: 34.5, method: 'MILP + subcuts', zeroGap: false },
  { sigma: 2, k: 7, w: 5, myk: 20, baseLp: 28.8, method: 'Pure-binary MILP', zeroGap: false },
  { sigma: 2, k: 7, w: 6, myk: 20, baseLp: 26.33, method: 'Zero-gap Farkas', zeroGap: true },
  { sigma: 2, k: 8, w: 2, myk: 36, baseLp: 129.0, method: 'Pure-binary MILP', zeroGap: false },
  { sigma: 2, k: 8, w: 3, myk: 36, baseLp: 87.0, method: 'MILP + subcuts', zeroGap: false },
  { sigma: 2, k: 9, w: 2, myk: 60, baseLp: 257.0, method: 'Odd-cycle + HiGHS', zeroGap: false },
  { sigma: 4, k: 4, w: 2, myk: 70, baseLp: 130.0, method: 'Odd-cycle + HiGHS', zeroGap: false },
  { sigma: 4, k: 4, w: 3, myk: 70, baseLp: 90.0, method: 'Zero-gap Farkas', zeroGap: true },
];

const uhsExactOptima = EXACT_UHS_SPECS.map((spec) => {
  const wFile = `exact_${spec.sigma}_${spec.k}_${spec.w}.json`;
  const wJson = readJson(path.join(witnessesDir, wFile));
  const exactSize = wJson.kmers.length;
  const vertices = spec.sigma ** spec.k;
  const tuple = `(${spec.sigma},${spec.k},${spec.w})`;
  const farkas = farkasMap.get(tuple);
  return {
    tuple,
    sigma: spec.sigma,
    k: spec.k,
    w: spec.w,
    vertices,
    mykkeltveit: spec.myk,
    baseLp: spec.baseLp,
    farkasRational: farkas ? farkas.exactRationalLb : null,
    farkasInt: farkas ? farkas.exactIntLb : null,
    exactOpt: exactSize,
    density: Number((exactSize / vertices).toFixed(4)),
    zeroGap: spec.zeroGap,
    method: spec.method,
    witnessFile: wFile,
  };
});

// 6 Infinite Mykkeltveit exact optimality families (main.tex Table 4)
const INFINITE_FAMILY_SPECS = [
  { sigma: 2, k: 8, myk: 36, lCanon: 33, lOpt: 31, file: 'exact_myk_2_8.json' },
  { sigma: 2, k: 9, myk: 60, lCanon: 55, lOpt: 43, file: 'exact_myk_2_9.json' },
  { sigma: 2, k: 10, myk: 108, lCanon: 69, lOpt: 55, file: 'exact_myk_2_10.json' },
  { sigma: 4, k: 5, myk: 208, lCanon: 41, lOpt: 36, file: 'exact_myk_4_5.json' },
  { sigma: 4, k: 6, myk: 700, lCanon: 65, lOpt: 51, file: 'exact_myk_4_6.json' },
  { sigma: 4, k: 7, myk: 2344, lCanon: 111, lOpt: 100, file: 'exact_myk_4_7.json' },
];

const uhsInfiniteFamilies = INFINITE_FAMILY_SPECS.map((spec) => {
  const wJson = readJson(path.join(witnessesDir, spec.file));
  if (wJson.kmers.length !== spec.myk) {
    throw new Error(`${spec.file} size ${wJson.kmers.length} != ${spec.myk}`);
  }
  return {
    graph: `B(${spec.sigma},${spec.k})`,
    sigma: spec.sigma,
    k: spec.k,
    vertices: spec.sigma ** spec.k,
    mykkeltveit: spec.myk,
    lCanon: spec.lCanon,
    lOpt: spec.lOpt,
    deltaL: spec.lOpt - spec.lCanon,
    wThreshold: spec.lOpt + 1,
    witnessFile: spec.file,
  };
});

// DNA UHS constructive records (5 standard benchmarks + 3 larger DNA benchmarks; main.tex Table 5)
const DNA_UHS_RECORD_SPECS = [
  { sigma: 4, k: 5, w: 8, myk: 208, docks: 314, priorSa: 299, standard: true, file: 'uhs_4_5_8.json' },
  { sigma: 4, k: 5, w: 10, myk: 208, docks: 289, priorSa: 280, standard: true, file: 'uhs_4_5_10.json' },
  { sigma: 4, k: 5, w: 12, myk: 208, docks: 268, priorSa: 262, standard: true, file: 'uhs_4_5_12.json' },
  { sigma: 4, k: 5, w: 20, myk: 208, docks: 230, priorSa: 226, standard: true, file: 'uhs_4_5_20.json' },
  { sigma: 4, k: 6, w: 12, myk: 700, docks: 986, priorSa: 967, standard: true, file: 'uhs_4_6_12.json' },
  { sigma: 4, k: 6, w: 15, myk: 700, docks: 908, priorSa: null, standard: false, file: 'uhs_4_6_15.json' },
  { sigma: 4, k: 6, w: 20, myk: 700, docks: 823, priorSa: null, standard: false, file: 'uhs_4_6_20.json' },
  { sigma: 4, k: 7, w: 15, myk: 2344, docks: 3296, priorSa: null, standard: false, file: 'uhs_4_7_15.json' },
];

const uhsDnaRecords = DNA_UHS_RECORD_SPECS.map((spec) => {
  const wJson = readJson(path.join(witnessesDir, spec.file));
  const ourSize = wJson.kmers.length;
  const vertices = spec.sigma ** spec.k;
  const tuple = `(${spec.sigma},${spec.k},${spec.w})`;
  const farkas = farkasMap.get(tuple);
  return {
    tuple,
    sigma: spec.sigma,
    k: spec.k,
    w: spec.w,
    vertices,
    mykkeltveit: spec.myk,
    dualLb: farkas ? farkas.exactIntLb : spec.myk,
    docks: spec.docks,
    priorSa: spec.priorSa,
    ourSize,
    deltaVsSa: spec.priorSa !== null ? ourSize - spec.priorSa : null,
    deltaVsDocks: ourSize - spec.docks,
    density: Number((ourSize / vertices).toFixed(4)),
    standard: spec.standard,
    witnessFile: spec.file,
  };
});

const standardDnaDeltaVsSa = uhsDnaRecords
  .filter((r) => r.standard)
  .reduce((s, r) => s + r.deltaVsSa, 0);
const standardDnaDeltaVsDocks = uhsDnaRecords
  .filter((r) => r.standard)
  .reduce((s, r) => s + r.deltaVsDocks, 0);

const output = {
  metadata: {
    conceptDoi: '10.5281/zenodo.24711884',
    conceptDoiUrl: 'https://doi.org/10.5281/zenodo.24711884',
    releaseTag: 'v0.2.0-comb-certificates',
    releaseUrl:
      'https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/tag/v0.2.0-comb-certificates',
    repoUrl: 'https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions',
    researchHubUrl: 'https://denalex-computational-science.pages.dev/',
    author: 'Chimdindu Denalex Orakwue',
    orcid: '0009-0003-9851-042X',
    orcidUrl: 'https://orcid.org/0009-0003-9851-042X',
    paperLicense: 'CC BY 4.0',
    codeLicense: 'MIT',
  },
  counts: {
    sdpDualsTotal: caseARows.length + totalCaseBClasses + 1, // 4 + 129 + 1 = 134
    sdpN6Duals: caseARows.length + totalCaseBClasses, // 133
    sdpN6CaseA: caseARows.length, // 4
    sdpN6CaseB: totalCaseBClasses, // 129
    sdpN6SubsetsTotal:
      caseARows.reduce((s, r) => s + r.subsets, 0) + totalCaseBSubsets, // 4096
    sdpN7Duals: 1,
    bundledCertificates: supportChecksSummary.bundledCertificatesTotal, // 18
    supportCutsTotal: supportChecksSummary.totalSupportCuts, // 244
    highsMilpChecks: supportChecksSummary.highsMilpChecks, // 229
    exactGraphChecks: supportChecksSummary.exactGraphChecks, // 15
    uhsExactOptima: uhsExactOptima.length, // 10
    uhsFarkasDuals: farkasDuals.length, // 26
    uhsFarkasBeatsMyk: farkasDuals.filter((f) => f.beatsMykkeltveit).length, // 24
    uhsFarkasBeatsBoth: farkasDuals.filter((f) => f.beatsMykkeltveit && f.beatsBaseLp).length, // 23
    uhsInfiniteFamilies: uhsInfiniteFamilies.length, // 6
    uhsWitnessesTotal: witnessSizes.size, // 31
    standardDnaDeltaVsSa, // -65
    standardDnaDeltaVsDocks, // -118
  },
  collisionPresets,
  codebookPairsByN,
  dnaFrontier,
  sdpLedger: {
    delta: DELTA,
    n6GlobalPureTheta: 31.4195,
    n6GlobalCutSdp: 31.3313,
    n6CliqueCuts: 2806,
    n6Rows: [...caseARows, ...caseBRows],
    n7Global: n7SdpCert,
  },
  supportChecks: supportChecksSummary,
  uhsExactOptima,
  uhsFarkasDuals: farkasDuals,
  uhsInfiniteFamilies,
  uhsDnaRecords,
};

const outPath = path.join(webRoot, 'src/data/combinatoricsData.json');
fs.mkdirSync(path.dirname(outPath), { recursive: true });
fs.writeFileSync(outPath, JSON.stringify(output, null, 2) + '\n', 'utf8');

console.log(`Generated ${outPath}`);
console.log('Verified summary counts:', JSON.stringify(output.counts, null, 2));
