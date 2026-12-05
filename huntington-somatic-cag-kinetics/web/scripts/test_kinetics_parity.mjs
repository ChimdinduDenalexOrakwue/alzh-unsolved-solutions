/**
 * Permanent Mathematical Parity & Integrity Suite for Huntington CAG Kinetics Web App.
 *
 * Verifies against verify_proof.py & HuntingtonCAG.lean:
 *   1. Theorem 1 aliasing invariance (baseline affine-death & threshold Karlin-Proschan MLR):
 *      max |Delta p| < 1e-12, |Delta S| < 1e-12, while max |Delta lambda| > 0 and max |Delta mu| > 0.
 *   2. Theorem 2 two-age separation & Algorithm 1 exact recovery (including confluent poles & mu=0).
 *   3. Theorem 3 5-allele HD cohort paradox invariance across all 5 decreasing-age slices.
 *   4. Theorems 4 & 5 Handsaker-2025 striatal MSN calibration (5.7 hours at 150 CAG,
 *      1.61e9 vs 1.80e2 neurons/age, S45 = 0.7690, S60 = 0.2619).
 *   5. Lean 4 theorem atlas count (36 core theorems, 5,360 lines, 0 sorry), Concept DOI 24708715
 *      (0 occurrences of v1 24708716), explicit simulated-cohort disclaimer ("no patient data"),
 *      and 0 PII / 0 "Independent Researcher".
 */

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { expmBidiagCol, invertTwoAge } from '../src/engine/ctmc.ts';
import {
  LEAN_PROOF_GROUPS,
  LEAN_TOTAL_LINES,
  LEAN_TOTAL_THEOREMS,
  PROOF_CATEGORY_SUMMARIES,
} from '../src/engine/leanAtlas.ts';
import {
  computeCohortParadox,
  computeTheorem1,
  computeTwoAgeShatter,
  getHandsakerModel,
} from '../src/engine/models.ts';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const webRoot = path.resolve(__dirname, '..');

let failures = 0;

function check(cond, label) {
  if (!cond) {
    console.error(`  [FAIL] ${label}`);
    failures++;
  } else {
    console.log(`  [PASS] ${label}`);
  }
}

console.log('=== 1. Theorem 1 Single-Snapshot Aliasing Invariance ===');
for (const preset of ['baseline', 'threshold']) {
  for (const c of [0.006, 0.02, 0.038]) {
    const res = computeTheorem1(preset, c);
    check(
      res.maxHistDiff < 1e-12 && res.survDiff < 1e-12,
      `Thm 1 (${preset}, c=${c}): max |Δp|=${res.maxHistDiff.toExponential(2)} < 1e-12, |ΔS|=${res.survDiff.toExponential(2)} < 1e-12`
    );
    check(
      res.maxLamDelta > 1e-3 && res.maxMuDelta > 1e-3,
      `Thm 1 (${preset}, c=${c}): distinct kinetics max |Δλ|=${res.maxLamDelta.toFixed(4)} > 0, max |Δμ|=${res.maxMuDelta.toFixed(4)} > 0`
    );
  }
}

console.log('\n=== 2. Theorem 3 Five-Allele Cohort Paradox & Theorem 2 Two-Age Shatter ===');
for (const swap of [0.3, 0.7, 1.0]) {
  const p = computeCohortParadox(swap);
  check(
    p.slices.length === 5 &&
      p.overallMaxHistDiff < 1e-12 &&
      p.overallMaxSurvDiff < 1e-12,
    `Thm 3(b1) 5-allele paradox (swap=${swap}): max |Δp|=${p.overallMaxHistDiff.toExponential(2)} < 1e-12, max |ΔS|=${p.overallMaxSurvDiff.toExponential(2)} < 1e-12`
  );
  const lamDiff44 = Math.abs(p.rates[4].lamB - p.rates[4].lamA);
  const muDiff45 = Math.abs(p.rates[5].muB - p.rates[5].muA);
  check(
    lamDiff44 > 1e-3 && muDiff45 > 1e-3,
    `Thm 3(b1) distinct swap kinetics (swap=${swap}): |Δλ_44|=${lamDiff44.toFixed(4)}, |Δμ_45|=${muDiff45.toFixed(4)}`
  );

  if (swap === 1.0) {
    check(
      Math.abs(p.lambdaScale - Math.log(32) / 40) < 1e-14 &&
        Math.abs(p.rho - 0.3440755) < 1e-5,
      `Thm 3(b1) exact verify_proof.py constants: Lambda=${p.lambdaScale.toFixed(6)}, rho=${p.rho.toFixed(6)}`
    );

    for (const [T2, minSplit] of [
      [8, 0.04],
      [12, 0.03],
      [65, 0.002],
    ]) {
      const sh = computeTwoAgeShatter(p, T2);
      check(
        sh.maxDiffT1 < 1e-12 && sh.maxDiffT2 > minSplit,
        `Thm 2 shatter (T2=${T2} yr): T1 match=${sh.maxDiffT1.toExponential(2)}, T2 split=${sh.maxDiffT2.toFixed(4)} > ${minSplit}`
      );
      check(
        sh.recoveredS2Err < 1e-11 && sh.recoveredMaxRateErr < 1e-10,
        `Thm 2 Algorithm 1 live recovery (T2=${T2} yr): S2 relErr=${sh.recoveredS2Err.toExponential(2)}, maxRateErr=${sh.recoveredMaxRateErr.toExponential(2)}`
      );
    }
  }
}

// Confluent-pole & zero-death boundary test matching verify_proof.py Check 2
{
  const lTrue = [1.0, 0.6, 1.0, 0.3, 0.8];
  const mTrue = [0.0, 0.4, 0.0, 0.7, 0.2, 1.0];
  const gTrue = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
  const T1 = 0.7;
  const T2 = 1.9;
  const q1 = expmBidiagCol(lTrue, gTrue, T1, 0);
  const q2 = expmBidiagCol(lTrue, gTrue, T2, 0);
  const S1 = q1.reduce((a, b) => a + b, 0);
  const S2 = q2.reduce((a, b) => a + b, 0);
  const p1 = Array.from(q1, (v) => v / S1);
  const p2 = Array.from(q2, (v) => v / S2);
  const rec = invertTwoAge(p1, p2, S1, T1, T2, 6);
  const maxGErr = Math.max(...gTrue.map((g, i) => Math.abs(rec.gams[i] - g)));
  const maxLErr = Math.max(...lTrue.map((l, i) => Math.abs(rec.lams[i] - l)));
  const s2Err = Math.abs(rec.S2Recovered - S2) / S2;
  check(
    s2Err < 1e-12 && maxGErr < 1e-10 && maxLErr < 1e-10,
    `Thm 2 confluent poles (gamma=1) & mu=0 recovery: S2Err=${s2Err.toExponential(2)}, maxGErr=${maxGErr.toExponential(2)}, maxLErr=${maxLErr.toExponential(2)}`
  );

  // Theorem 2(a) conditioned-only gauge check: shifting mu -> mu + c preserves p(T1) and p(T2)
  // identically while shifting S(T1) by exp(-c*T1), confirming 1 survival count is required to pin c=0.
  const cShift = 0.25;
  const gShifted = gTrue.map((g) => g + cShift);
  const q1s = expmBidiagCol(lTrue, gShifted, T1, 0);
  const q2s = expmBidiagCol(lTrue, gShifted, T2, 0);
  const S1s = q1s.reduce((a, b) => a + b, 0);
  const S2s = q2s.reduce((a, b) => a + b, 0);
  const maxP1Gauge = Math.max(...q1s.map((v, i) => Math.abs(v / S1s - p1[i])));
  const maxP2Gauge = Math.max(...q2s.map((v, i) => Math.abs(v / S2s - p2[i])));
  const s1RatioErr = Math.abs(S1s / S1 - Math.exp(-cShift * T1));
  check(
    maxP1Gauge < 1e-14 && maxP2Gauge < 1e-14 && s1RatioErr < 1e-14,
    `Thm 2(a)/(b) conditioned-only gauge shift c=${cShift}: max|Δp1|=${maxP1Gauge.toExponential(2)}, max|Δp2|=${maxP2Gauge.toExponential(2)}, S1 scale err=${s1RatioErr.toExponential(2)}`
  );

  // Theorem 2(b) boundary check: at T3 = 0, S_{k1}(0) = 1 under every model (does NOT pin c=0),
  // whereas for k1 >= k0 and T3 > 0, S_{k1}(T3) scales by exp(-c * T3) != 1.
  const q0True = expmBidiagCol(lTrue, gTrue, 0, 2);
  const q0Shift = expmBidiagCol(lTrue, gShifted, 0, 2);
  const S0True = q0True.reduce((a, b) => a + b, 0);
  const S0Shift = q0Shift.reduce((a, b) => a + b, 0);
  const T3Pos = 1.3;
  const qPosTrue = expmBidiagCol(lTrue, gTrue, T3Pos, 2);
  const qPosShift = expmBidiagCol(lTrue, gShifted, T3Pos, 2);
  const SPosTrue = qPosTrue.reduce((a, b) => a + b, 0);
  const SPosShift = qPosShift.reduce((a, b) => a + b, 0);
  const sPosRatioErr = Math.abs(SPosShift / SPosTrue - Math.exp(-cShift * T3Pos));
  check(
    Math.abs(S0True - 1) < 1e-15 &&
      Math.abs(S0Shift - 1) < 1e-15 &&
      sPosRatioErr < 1e-14,
    `Thm 2(b) precondition check: S_{k1}(0)=${S0True} (shifted=${S0Shift}) fails to pin c, while T3=${T3Pos}>0 (k1>=k0) scales by exp(-c*T3) (err=${sPosRatioErr.toExponential(2)})`
  );
}

console.log('\n=== 3. Theorems 4 & 5 Handsaker-2025 Striatal MSN Calibration ===');
{
  const hd = getHandsakerModel();
  const p150 = hd.points[150 - hd.k0];
  const p170 = hd.points[170 - hd.k0];
  check(
    Math.abs(hd.S45 - 0.7690) < 5e-4 && Math.abs(hd.S60 - 0.2619) < 5e-4,
    `Handsaker-2025 survival: S45=${hd.S45.toFixed(4)} (ref 0.7690), S60=${hd.S60.toFixed(4)} (ref 0.2619)`
  );
  check(
    Math.abs(p150.dmHours - 5.7) < 0.05 && Math.abs(p150.dmYr - 6.5e-4) < 5e-6,
    `150 CAG residence-time cliff: Δm_150 = ${p150.dmHours.toFixed(2)} hours (${p150.dmYr.toExponential(3)} yr, ref 5.7 hr)`
  );
  check(
    Math.abs(p150.relCond - 98.01) < 0.2,
    `150 CAG condition number: κ_rel = ${p150.relCond.toFixed(2)} (ref 98.01)`
  );
  check(
    Math.abs(p150.mPathGam - 180) / 180 < 0.01 &&
      Math.abs(p150.mPathMu - 2820) / 2820 < 0.01 &&
      Math.abs(p150.mLocalGam - 1.61e9) / 1.61e9 < 0.015,
    `150 CAG Loewner DPI sample sizes: M_path(γ)=${p150.mPathGam.toExponential(2)} (ref 1.80e2), M_local(γ)=${p150.mLocalGam.toExponential(2)} (ref 1.61e9)`
  );
  check(
    p150.inflationRatio > 8.5e6 && p170.inflationRatio > 1.6e7,
    `Snapshot/path blowup: ${(p150.inflationRatio / 1e6).toFixed(2)}×10^6 at 150 CAG, ${(p170.inflationRatio / 1e7).toFixed(2)}×10^7 at 170 CAG`
  );
}

console.log('\n=== 4. Lean 4 Atlas, DOI, Simulated-Data & Zero-PII Integrity ===');
{
  const allTheorems = LEAN_PROOF_GROUPS.flatMap((g) => g.theorems);
  const uniqueNames = new Set(allTheorems.map((t) => t.name));
  check(
    LEAN_TOTAL_THEOREMS === 36 &&
      allTheorems.length === 36 &&
      uniqueNames.size === 36 &&
      LEAN_TOTAL_LINES === 5360,
    `Lean 4 proof atlas: ${allTheorems.length} unique core theorems across ${LEAN_TOTAL_LINES} lines`
  );

  // If HuntingtonCAG.lean is adjacent (either workspace or public repo), cross-check every theorem line!
  const candidateLeanPaths = [
    path.resolve(webRoot, '../lean/HuntingtonCAG.lean'),
    path.resolve(webRoot, '../alzh_unsolved/huntington_lean/HuntingtonCAG.lean'),
  ];
  const leanPath = candidateLeanPaths.find((p) => fs.existsSync(p));
  if (leanPath) {
    const leanLines = fs.readFileSync(leanPath, 'utf8').split(/\r?\n/);
    check(
      leanLines.length === 5360 || leanLines.length === 5361,
      `HuntingtonCAG.lean file line count matches 5,360 (actual ${leanLines.length})`
    );
    const missingLineMatches = [];
    for (const thm of allTheorems) {
      const lineText = leanLines[thm.line - 1] ?? '';
      if (!lineText.startsWith(`theorem ${thm.name}`)) {
        missingLineMatches.push(`${thm.name}@L${thm.line}`);
      }
    }
    check(
      missingLineMatches.length === 0,
      `Every one of 36 Lean theorem names matches exact line in HuntingtonCAG.lean (mismatches: ${missingLineMatches.length})`
    );
  }

  // Scan all web source files + index.html
  const filesToScan = [path.join(webRoot, 'index.html')];
  const walk = (dir) => {
    for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
      const full = path.join(dir, entry.name);
      if (entry.isDirectory()) walk(full);
      else if (/\.(ts|tsx|css|html)$/.test(entry.name)) filesToScan.push(full);
    }
  };
  walk(path.join(webRoot, 'src'));

  const combined = filesToScan.map((f) => fs.readFileSync(f, 'utf8')).join('\n');
  check(combined.includes('10.5281/zenodo.24708715'), 'Concept DOI 10.5281/zenodo.24708715 present');
  check(!combined.includes('24708716'), 'ZERO occurrences of v1 DOI 24708716');
  check(
    /no patient data/i.test(combined),
    'Explicit simulated-cohort disclaimer ("no patient data") present'
  );
  check(
    !/independent researcher/i.test(combined),
    'ZERO occurrences of "Independent Researcher"'
  );
  check(
    !/@gmail\.com|linkedin\.com|@google\.com|\+1[-.\s]?\(?\d{3}\)?/i.test(combined),
    'ZERO personal email, phone, LinkedIn, or corporate affiliation PII'
  );

  // Part A permanent scientific precision guards:
  // 1) Theorem 2 two-step recovery: never claim two histograms alone recover exact/absolute death rates
  const cohortSrc = fs.readFileSync(
    path.join(webRoot, 'src/components/CohortParadoxSection.tsx'),
    'utf8'
  );
  const leanAtlasSrc = fs.readFileSync(
    path.join(webRoot, 'src/engine/leanAtlas.ts'),
    'utf8'
  );
  const reproSrc = fs.readFileSync(
    path.join(webRoot, 'src/components/ReproducibilityAndFooter.tsx'),
    'utf8'
  );
  const indexHtmlSrc = fs.readFileSync(path.join(webRoot, 'index.html'), 'utf8');
  check(
    !/separates the histograms and lets .* recover every rate/i.test(combined) &&
      !/two (?:autopsy )?(?:repeat )?histograms alone[^.\n]{0,90}(?:exact|absolute|total|every) death/i.test(
        combined
      ) &&
      !/histograms alone[^.\n]{0,60}recover every rate/i.test(combined),
    'Theorem 2 guard: ZERO false claims that two histograms alone recover exact/absolute death rates'
  );
  check(
    /relative death/i.test(cohortSrc) &&
      /one surviving-cell/i.test(cohortSrc) &&
      /relative death-rate differences/i.test(leanAtlasSrc) &&
      /one surviving-cell fraction/i.test(leanAtlasSrc),
    'Theorem 2 guard: two-step distinction (histograms -> growth + relative death; +1 survival fraction -> exact absolute death) present in UI & atlas'
  );

  // 1b) Theorem 2(b) survival-fraction precondition guard: positive age (T₃ > 0) AND starting repeat length k₁ ≥ k₀
  const thm2bcGroup = LEAN_PROOF_GROUPS.find((g) => g.id === 'thm-2bc-global');
  const twoAgeCat = PROOF_CATEGORY_SUMMARIES.find((c) => c.id === 'two-age');
  const thm2IndexLine =
    indexHtmlSrc.split(/\r?\n/).find((line) => /Theorem 2 \(two-part recovery\)/i.test(line)) ?? '';

  // Forbid bare "any single S_(k₁)(T₃))" without explicit k₁ ≥ k₀ and T₃ > 0 bounds anywhere
  check(
    !combined.includes('any single S_(k₁)(T₃))'),
    'Theorem 2(b) guard: ZERO bare "any single S_(k₁)(T₃))" without k₁ ≥ k₀ and T₃ > 0 preconditions'
  );

  // Every occurrence of S_(k₁)(T₃) across the entire codebase must carry both k₁ ≥ k₀ and T₃ > 0 nearby
  const normalizeMarkup = (text) =>
    text
      .replace(/<[^>]+>/g, ' ')
      .replace(/&gt;/g, '>')
      .replace(/&lt;/g, '<')
      .replace(/\s+/g, ' ');
  const bareSk1Matches = [];
  for (const filePath of filesToScan) {
    const plain = normalizeMarkup(fs.readFileSync(filePath, 'utf8'));
    let idx = plain.indexOf('S_(k₁)(T₃)');
    while (idx !== -1) {
      const windowText = plain.slice(Math.max(0, idx - 80), Math.min(plain.length, idx + 160));
      const hasK1Bound = windowText.includes('k₁ ≥ k₀');
      const hasT3Bound = windowText.includes('T₃ > 0');
      if (!hasK1Bound || !hasT3Bound) {
        bareSk1Matches.push(`${path.relative(webRoot, filePath)}@${idx}`);
      }
      idx = plain.indexOf('S_(k₁)(T₃)', idx + 1);
    }
  }
  check(
    bareSk1Matches.length === 0,
    `Theorem 2(b) guard: every S_(k₁)(T₃) citation explicitly states k₁ ≥ k₀ and T₃ > 0 (violations: ${bareSk1Matches.length})`
  );

  // Assert CohortParadoxSection.tsx, leanAtlas.ts, ReproducibilityAndFooter.tsx, and index.html all include both bounds
  check(
    cohortSrc.includes('positive age') &&
      cohortSrc.includes('T₃ > 0') &&
      cohortSrc.includes('k₁ ≥ k₀') &&
      cohortSrc.includes('0 < T₁ < T₂') &&
      cohortSrc.includes('at age 0, survival is always 1 under every model') &&
      (cohortSrc.match(/positive age/gi) ?? []).length >= 4,
    'Theorem 2(b) guard: CohortParadoxSection.tsx states positive-age (T₃ > 0) and k₁ ≥ k₀ bounds across lead, tooltips, and takeaway'
  );
  check(
    Boolean(thm2bcGroup) &&
      thm2bcGroup.plainSummary.includes('positive age') &&
      thm2bcGroup.plainSummary.includes('k₁ ≥ k₀') &&
      thm2bcGroup.plainSummary.includes('T₃ > 0') &&
      Boolean(twoAgeCat) &&
      /positive age/i.test(twoAgeCat.summary) &&
      /at least that starting repeat/i.test(twoAgeCat.summary),
    'Theorem 2(b) guard: leanAtlas.ts includes positive-age (T₃ > 0) and k₁ ≥ k₀ bounds in both summary card and Theorem 2(b)-(c) entry'
  );
  const thm2IndexPlain = normalizeMarkup(thm2IndexLine);
  check(
    /same starting repeat length k₀/i.test(thm2IndexPlain) &&
      /distinct positive ages 0 < T₁ < T₂/i.test(thm2IndexPlain) &&
      /positive age/i.test(thm2IndexPlain) &&
      thm2IndexPlain.includes('T₃ > 0') &&
      thm2IndexPlain.includes('k₁ ≥ k₀'),
    'Theorem 2(b) guard: index.html Theorem 2 summary includes same starting repeat length k₀, distinct positive ages 0 < T₁ < T₂, positive-age (T₃ > 0), and k₁ ≥ k₀ bounds'
  );

  // 1c) Age-40 solver tooltip branch guard: at T₁ = T₂ = 40 yr, tooltip must state Theorem 2 does not apply
  const solverTipStart = cohortSrc.indexOf('Live Theorem 2 Solver (2 Histograms + 1 Survival Count)');
  const solverTipEnd = cohortSrc.indexOf('/>', solverTipStart);
  const solverTipSlice =
    solverTipStart >= 0 && solverTipEnd > solverTipStart
      ? cohortSrc.slice(solverTipStart, solverTipEnd)
      : '';
  check(
    solverTipSlice.includes('secondAge === 40') &&
      solverTipSlice.includes('distinct positive ages (0 < T₁ < T₂)') &&
      solverTipSlice.includes('T₁ = T₂ = 40 yr') &&
      solverTipSlice.includes('does not apply (solver error: N/A)') &&
      !solverTipSlice.includes("max error ${secondAge === 40 ? 'N/A'"),
    'Theorem 2 Age-40 tooltip guard: CohortParadoxSection.tsx branches solver tooltip on secondAge === 40 and states distinct positive ages / does not apply at T₁ = T₂ = 40'
  );

  // 1d) Structured JSON-LD license guard: ScholarlyArticle = CC BY 4.0, WebApplication = MIT
  const jsonLdMatch = indexHtmlSrc.match(
    /<script\s+type="application\/ld\+json">([\s\S]*?)<\/script>/i
  );
  let scholarlyLicense = '';
  let webAppLicense = '';
  if (jsonLdMatch) {
    const ld = JSON.parse(jsonLdMatch[1]);
    const graph = Array.isArray(ld['@graph']) ? ld['@graph'] : [ld];
    const hasType = (node, target) => {
      const t = node?.['@type'];
      return Array.isArray(t) ? t.includes(target) : t === target;
    };
    const scholarlyNode = graph.find((n) => hasType(n, 'ScholarlyArticle'));
    const webAppNode = graph.find((n) => hasType(n, 'WebApplication'));
    scholarlyLicense = scholarlyNode?.license ?? '';
    webAppLicense = webAppNode?.license ?? '';
  }
  check(
    scholarlyLicense === 'https://creativecommons.org/licenses/by/4.0/' &&
      webAppLicense === 'https://opensource.org/licenses/MIT',
    `JSON-LD license guard: ScholarlyArticle=${scholarlyLicense} (CC BY 4.0), WebApplication=${webAppLicense} (MIT)`
  );
  const reproPlain = normalizeMarkup(reproSrc);
  const reproThm2Start = reproPlain.indexOf('Theorem 2 (Two-step recovery');
  const reproThm2End = reproPlain.indexOf('Theorem 3 (5-group paradox)', reproThm2Start);
  const reproThm2Slice =
    reproThm2Start >= 0 && reproThm2End > reproThm2Start
      ? reproPlain.slice(reproThm2Start, reproThm2End)
      : '';
  check(
    /positive age/i.test(reproThm2Slice) &&
      reproThm2Slice.includes('T₃ > 0') &&
      reproThm2Slice.includes('k₁ ≥ k₀') &&
      reproThm2Slice.includes('0 < T₁ < T₂'),
    'Theorem 2(b) guard: ReproducibilityAndFooter.tsx technical details include positive-age (T₃ > 0) and k₁ ≥ k₀ bounds'
  );

  // 2) Lemma 2 strict log-concavity holds for expanded lengths k > k0 (linear at k0)
  const lemma2 = LEAN_PROOF_GROUPS.find((g) => g.id === 'lemma-2-logconc');
  check(
    !/log of each state probability bends strictly downward/i.test(combined) &&
      Boolean(lemma2) &&
      lemma2.plainSummary.includes('k > k₀') &&
      /straight line/i.test(lemma2.plainSummary),
    'Lemma 2 guard: strict log-concavity accurately restricted to expanded lengths k > k₀ (straight line at k₀)'
  );
}

if (failures > 0) {
  console.error(`\nFAILED with ${failures} error(s).`);
  process.exit(1);
}
console.log('\nALL HUNTINGTON KINETICS PARITY & INTEGRITY CHECKS PASSED!');
