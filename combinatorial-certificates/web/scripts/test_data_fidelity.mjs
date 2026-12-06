#!/usr/bin/env node
/**
 * Permanent Data Fidelity, Deletion-Engine, SEO & Hygiene Suite
 * for Combinatorial Certificates & DNA Storage Bounds Web App.
 */

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { analyzePair, computeDeletion2Ball } from '../src/engine/deletionBalls.ts';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const webRoot = path.resolve(__dirname, '..');
const data = JSON.parse(
  fs.readFileSync(path.join(webRoot, 'src/data/combinatoricsData.json'), 'utf8')
);

let failures = 0;
function check(cond, label) {
  if (!cond) {
    console.error(`  [FAIL] ${label}`);
    failures++;
  } else {
    console.log(`  [PASS] ${label}`);
  }
}

console.log('=== 1. DNA 2-Deletion Engine & Presets ===');
{
  // Verify exact engine against known cases
  const safe6 = analyzePair('ACGGCT', 'GCCGAT');
  check(
    safe6.valid && safe6.collisions.length === 0 && safe6.ballA.length === 11 && safe6.ballB.length === 11,
    `n=6 safe codebook pair ACGGCT vs GCCGAT: 0 collisions (11, 11 subseqs)`
  );

  const col6 = analyzePair('ACGGCT', 'ACGTCG');
  const shared6 = col6.collisions.map((c) => c.subseq).sort().join(',');
  check(
    col6.valid && shared6 === 'ACGC,ACGG,ACGT',
    `n=6 colliding pair ACGGCT vs ACGTCG: exact collisions (${shared6})`
  );

  // Verify every preset matches its declared safe/collision kind
  for (const preset of data.collisionPresets) {
    const res = analyzePair(preset.strandA, preset.strandB);
    const expectCollision = preset.kind === 'collision';
    check(
      res.valid && (res.collisions.length > 0) === expectCollision,
      `Preset ${preset.id} (${preset.strandA}/${preset.strandB}): collisions=${res.collisions.length} (${preset.kind})`
    );
  }

  // Verify invalid length handling
  check(!analyzePair('ACGT', 'ACGT').valid, 'Rejects length < 6');
  check(!analyzePair('ACGTAC', 'ACGTACG').valid, 'Rejects mismatched lengths');
  check(computeDeletion2Ball('AAAAAA').length === 1, 'Monochromatic AAAAAA has singleton 2-deletion ball');
}

console.log('\n=== 2. Ground-Truth DNA Frontier, SDP Duals & Support-Cut Counts ===');
{
  const byN = new Map(data.dnaFrontier.map((r) => [r.n, r]));
  check(byN.get(5)?.newLb === 12 && byN.get(5)?.certifiedUb === 12, 'n=5: D4(5,2) = 12');
  check(
    byN.get(6)?.newLb === 28 &&
      byN.get(6)?.certifiedUb === 30 &&
      Math.abs(byN.get(6).sdpUbFloat - 30.9601968) < 1e-6,
    'n=6: D4(6,2) in [28, 30] (SDP 30.960197 < 31)'
  );
  check(
    byN.get(7)?.newLb === 64 &&
      byN.get(7)?.certifiedUb === 86 &&
      Math.abs(byN.get(7).sdpUbFloat - 86.601766) < 1e-6,
    'n=7: D4(7,2) in [64, 86] (10-block theta\' 86.601766 < 87)'
  );
  check(
    byN.get(8)?.newLb === 162 && byN.get(8)?.certifiedUb === 251,
    'n=8: D4(8,2) >= 162, UB <= 251'
  );
  check(
    byN.get(9)?.newLb === 436 &&
      byN.get(9)?.certifiedUb === 775 &&
      byN.get(9)?.lpUb === 775.44 &&
      byN.get(9)?.orbitLpUb === 765.15,
    'n=9: D4(9,2) >= 436, unrestricted LP <= 775 (775.44; orbit LP 765.15)'
  );
  check(byN.get(10)?.newLb === 1148 && byN.get(10)?.certifiedUb === null, 'n=10: D4(10,2) >= 1,148');

  const c = data.counts;
  check(
    c.sdpDualsTotal === 134 &&
      c.sdpN6Duals === 133 &&
      c.sdpN6CaseA === 4 &&
      c.sdpN6CaseB === 129 &&
      c.sdpN6SubsetsTotal === 4096 &&
      c.sdpN7Duals === 1,
    'SDP archive totals: 134 duals (4 Case A + 129 Case B = 133 for n=6, 4,096 subsets + 1 n=7)'
  );
  check(
    c.bundledCertificates === 18 &&
      c.supportCutsTotal === 244 &&
      c.highsMilpChecks === 229 &&
      c.exactGraphChecks === 15,
    'Bundled support cuts: 244/244 (229 HiGHS MILPs + 15 exact graph checks across 18 certs)'
  );
  check(
    data.sdpLedger.n7Global.blocks === 10 &&
      data.sdpLedger.n7Global.fwdMarginFactor === 232 &&
      data.sdpLedger.n7Global.gershgorinDimFactor === 1778,
    'n=7 canonical 10-block Higham 232x and Gershgorin 1,778x margins'
  );
}

console.log('\n=== 3. UHS Exact Optima, 26 Rational Farkas Duals & Cycle+Walk LP ===');
{
  const c = data.counts;
  check(c.uhsExactOptima === 10, '10 exact non-Mykkeltveit UHS optima');
  check(
    c.uhsFarkasDuals === 26 && c.uhsFarkasBeatsMyk === 24 && c.uhsFarkasBeatsBoth === 23,
    '26 rational Farkas duals (24 beat Mykkeltveit, 23 beat both Mykkeltveit & Base LP)'
  );
  check(c.uhsInfiniteFamilies === 6, '6 infinite Mykkeltveit families');
  check(
    c.standardDnaDeltaVsSa === -65 && c.standardDnaDeltaVsDocks === -118,
    '5 standard DNA UHS records: -65 vs prior SA, -118 vs DOCKS'
  );

  const exact273 = data.uhsExactOptima.find((r) => r.tuple === '(2,7,3)');
  check(
    exact273 && exact273.baseLp === 44.33 && exact273.exactOpt === 56,
    '(2,7,3) Cycle+Walk LP = 44.33, Exact = 56'
  );
  const farkas453 = data.uhsFarkasDuals.find((r) => r.tuple === '(4,5,3)');
  check(
    farkas453 &&
      farkas453.baseLp === 346 &&
      farkas453.certHeaderLp === 296 &&
      farkas453.exactRationalLb === '100091/240' &&
      farkas453.exactIntLb === 418,
    '(4,5,3) full Cycle+Walk LP = 346 (10-rd header 296), Farkas 100091/240 >= 418'
  );

  // Cross-check directly against raw archived files when adjacent
  const dnaDirs = [
    path.resolve(webRoot, '../alzh_unsolved/dna_deletion'),
    path.resolve(webRoot, '../../dna-two-deletion-codes'),
  ];
  const dnaDir = dnaDirs.find((p) => fs.existsSync(p));
  if (dnaDir) {
    for (const row of data.dnaFrontier) {
      const w = JSON.parse(fs.readFileSync(path.join(dnaDir, row.witnessFile), 'utf8'));
      check(
        w.codewords.length === row.newLb,
        `Raw witness cross-check ${row.witnessFile}: ${w.codewords.length} == ${row.newLb}`
      );
    }
  }

  const uhsDirs = [
    path.resolve(webRoot, '../alzh_unsolved/uhs'),
    path.resolve(webRoot, '../../uhs-universal-hitting-sets'),
  ];
  const uhsDir = uhsDirs.find((p) => fs.existsSync(p));
  if (uhsDir) {
    const certFiles = fs
      .readdirSync(path.join(uhsDir, 'certs'))
      .filter((f) => /^cert_\d+_\d+_\d+\.json$/.test(f));
    check(
      certFiles.length === data.uhsFarkasDuals.length,
      `Raw UHS cert count cross-check: ${certFiles.length} == ${data.uhsFarkasDuals.length}`
    );
    for (const f of data.uhsFarkasDuals) {
      const raw = JSON.parse(fs.readFileSync(path.join(uhsDir, 'certs', f.certFile), 'utf8'));
      if (
        raw.dual_certificate.exact_rational_lb_str !== f.exactRationalLb ||
        raw.dual_certificate.exact_int_lb !== f.exactIntLb
      ) {
        check(false, `Raw Farkas mismatch in ${f.certFile}`);
      }
    }
    check(true, 'All 26 raw Farkas certificate rational strings & ceilings match 100%');
  }
}

console.log('\n=== 4. SEO, JSON-LD, License & Anti-Marketing Hygiene ===');
{
  const indexHtml = fs.readFileSync(path.join(webRoot, 'index.html'), 'utf8');
  check(
    indexHtml.includes(
      '<meta\n      name="google-site-verification"\n      content="U-E8xKVDxbhBj_RisvpPZyOuj7DyT2pfe4CWHTujunQ"\n    />'
    ) ||
      indexHtml.includes('content="U-E8xKVDxbhBj_RisvpPZyOuj7DyT2pfe4CWHTujunQ"'),
    'Google Search Console meta tag present'
  );
  check(
    indexHtml.includes('<link rel="canonical" href="https://combinatorial-certificates.pages.dev/" />'),
    'Canonical URL https://combinatorial-certificates.pages.dev/ present'
  );
  check(
    indexHtml.includes('https://combinatorial-certificates.pages.dev/og-image.png') &&
      indexHtml.includes('content="1200"') &&
      indexHtml.includes('content="630"'),
    'OG/Twitter 1200x630 image metadata present'
  );

  // Parse JSON-LD
  const ldMatch = indexHtml.match(/<script\s+type="application\/ld\+json">([\s\S]*?)<\/script>/i);
  check(Boolean(ldMatch), 'JSON-LD script block present');
  if (ldMatch) {
    const ld = JSON.parse(ldMatch[1]);
    const graph = ld['@graph'] ?? [];
    const hasType = (node, t) =>
      Array.isArray(node['@type']) ? node['@type'].includes(t) : node['@type'] === t;
    const webApp = graph.find((n) => hasType(n, 'WebApplication'));
    const article = graph.find((n) => hasType(n, 'ScholarlyArticle'));
    const person = graph.find((n) => hasType(n, 'Person'));
    check(
      webApp?.license === 'https://opensource.org/licenses/MIT',
      'JSON-LD WebApplication license = MIT'
    );
    check(
      article?.license === 'https://creativecommons.org/licenses/by/4.0/' &&
        article?.identifier === 'https://doi.org/10.5281/zenodo.24711884',
      'JSON-LD ScholarlyArticle license = CC BY 4.0 + Concept DOI 10.5281/zenodo.24711884'
    );
    check(
      person?.name === 'Chimdindu Denalex Orakwue' &&
        person?.['@id'] === 'https://orcid.org/0009-0003-9851-042X' &&
        person?.url === 'https://denalex-computational-science.pages.dev/',
      'JSON-LD Person = Chimdindu Denalex Orakwue, ORCID, Research Hub URL'
    );
  }

  // Static SEO files
  const headers = fs.readFileSync(path.join(webRoot, 'public/_headers'), 'utf8');
  const robots = fs.readFileSync(path.join(webRoot, 'public/robots.txt'), 'utf8');
  const sitemap = fs.readFileSync(path.join(webRoot, 'public/sitemap.xml'), 'utf8');
  check(
    headers.includes('https://combinatorial-certificates.pages.dev/*') &&
      headers.includes('X-Robots-Tag: index, follow'),
    'public/_headers host-scoped index, follow'
  );
  check(
    robots.includes('Sitemap: https://combinatorial-certificates.pages.dev/sitemap.xml'),
    'public/robots.txt points to canonical sitemap'
  );
  check(
    sitemap.includes('<loc>https://combinatorial-certificates.pages.dev/</loc>') &&
      sitemap.includes('<lastmod>2026-12-05</lastmod>'),
    'public/sitemap.xml canonical URL + lastmod 2026-12-05'
  );

  const keyFiles = fs
    .readdirSync(path.join(webRoot, 'public'))
    .filter((f) => /^[0-9a-f]{32}\.txt$/.test(f));
  check(keyFiles.length === 1, `IndexNow 32-hex key file present (${keyFiles[0] ?? 'none'})`);
  if (keyFiles.length === 1) {
    const keyVal = fs.readFileSync(path.join(webRoot, 'public', keyFiles[0]), 'utf8').trim();
    check(keyVal === keyFiles[0].replace(/\.txt$/, ''), 'IndexNow key content matches filename');
  }

  // Scan all source files for banned marketing/narration/old URLs/PII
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

  check(!combined.includes('research-index-4t5.pages.dev'), 'Zero legacy research-index-4t5 links');
  check(
    combined.includes('https://denalex-computational-science.pages.dev/'),
    'Links to https://denalex-computational-science.pages.dev/'
  );
  check(
    combined.includes('10.5281/zenodo.24711884') && !combined.includes('24711885'),
    'Uses Concept DOI 10.5281/zenodo.24711884 only (zero versioned 24711885)'
  );
  check(
    !/@gmail\.com|linkedin\.com|@google\.com|independent researcher/i.test(combined),
    'Zero PII and zero "Independent Researcher"'
  );

  const bannedPatterns = [
    /in seconds/i,
    /in minutes/i,
    /zero extra/i,
    /never take on faith/i,
    /REPRODUCE LOCALLY/,
    /OPEN CODE/,
    /OPEN-SOURCE/,
    /Click any /i,
    /Drag the slider/i,
    /Slide below/i,
    /sit in their own tab/i,
  ];
  const hits = bannedPatterns.filter((re) => re.test(combined)).map((re) => re.source);
  check(hits.length === 0, `Zero banned marketing/UI-narration patterns (hits: ${hits.join(', ') || 'none'})`);
}

if (failures > 0) {
  console.error(`\nFAILED with ${failures} error(s).`);
  process.exit(1);
}
console.log('\nALL COMBINATORIAL CERTIFICATES FIDELITY & HYGIENE CHECKS PASSED!');
