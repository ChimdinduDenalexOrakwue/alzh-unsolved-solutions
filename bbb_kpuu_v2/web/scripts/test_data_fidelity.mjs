#!/usr/bin/env node
/**
 * Data fidelity check: asserts src/data/bbbData.json matches source verified v2 + v3 JSON/CSV artifacts verbatim.
 */
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);
const WEB_ROOT = path.resolve(__dirname, '..');
const BBB_ROOT = path.resolve(WEB_ROOT, '../alzh_unsolved/bbb_kpuu_v2');

const data = JSON.parse(fs.readFileSync(path.join(WEB_ROOT, 'src/data/bbbData.json'), 'utf8'));
const v2Res = JSON.parse(fs.readFileSync(path.join(BBB_ROOT, 'results/v2_nested_cv_results.json'), 'utf8'));
const v3Res = JSON.parse(fs.readFileSync(path.join(BBB_ROOT, 'outputs_v3/v3_results.json'), 'utf8'));
const nfRes = JSON.parse(fs.readFileSync(path.join(BBB_ROOT, 'outputs_v3/noise_floor_analysis.json'), 'utf8'));
const adBench = JSON.parse(fs.readFileSync(path.join(BBB_ROOT, 'outputs_v3/ad_drugs_benchmark.json'), 'utf8'));
const auxMan = JSON.parse(fs.readFileSync(path.join(BBB_ROOT, 'data/aux_expanded/manifest.json'), 'utf8'));

assert.equal(data.meta.dataStatus, 'v3_verified', 'Must be synced to v3_verified');
assert.equal(data.meta.nWtRat, 663, 'WT Rat N must equal 663');
assert.equal(data.parityPoints.length, 663, 'Parity points must have exact N=663');
assert.equal(data.headline.v2.r2, v2Res.rat_only_nested_cv.Grand_6Paradigm_Consensus_RatOnly.r2);
assert.equal(data.headline.v2.rmse, v2Res.rat_only_nested_cv.Grand_6Paradigm_Consensus_RatOnly.rmse);
assert.equal(data.headline.v3.r2, v3Res.headline.r2, 'V3 headline R2 must match v3_results.json verbatim');
assert.equal(data.headline.v3.rmse, v3Res.headline.rmse, 'V3 headline RMSE must match v3_results.json verbatim');
assert.equal(data.headline.v3.spearman_rho, v3Res.headline.spearman_rho, 'V3 Spearman rho must match verbatim');
assert.equal(data.headline.v3.within_3fold_pct, v3Res.headline.within_3fold_pct, 'V3 Within 3x must match verbatim');
assert.equal(data.noiseFloor.floorV3Rmse, v3Res.headline.floor_rmse, 'V3 floor RMSE must match verbatim');
assert.equal(
  data.noiseFloor.primaryDedupSigma,
  nfRes.empirical_assay_noise_ceilings.primary_dedup_cross_source_anova_1e3.sigma_single_lab,
  'Deduplicated WT Rat ANOVA sigma must match noise_floor_analysis.json verbatim'
);
assert.equal(data.noiseFloor.floorLloqVerifiedInRawMetadata, false, 'Repeated-minimum floor LLOQ caveat must be preserved');
assert.equal(
  data.satoHumanMatched.n13.v3.r2,
  v3Res.multispecies_sato2021_validation.sato2021_human_brain_matched_n13.v3.r2,
  'Matched N=13 Sato human R2 must match verbatim'
);
assert.equal(
  data.satoHumanMatched.n16.v3.r2,
  v3Res.multispecies_sato2021_validation.sato2021_human_brain_matched_n16.v3.r2,
  'Matched N=16 Sato human R2 must match verbatim'
);
assert.equal(data.v3StepAblations.length, 6, 'Must include all 6 v3 ablation steps');
assert.equal(data.meta.nAuxV3, auxMan.transporters_summary.n_unique_standardized_molecules);
assert.equal(data.adSummary.n_favorable_cns_ge_040, adBench.summary.n_favorable_cns_ge_040_v3);
assert.equal(data.adSummary.n_high_efflux_excluded_lt_015, adBench.summary.n_high_efflux_excluded_lt_015_v3);
assert.ok(data.meta.maxPrimaryCrossFoldTanimoto <= 0.40, 'Max cross-fold Tanimoto must be <= 0.40');
assert.ok(Math.abs(data.noiseFloor.r2RequiredForRmse042 - 0.6151) < 0.001, 'R2 required for RMSE <= 0.42 must be ~0.6151');

for (const pt of data.parityPoints) {
  assert.ok(
    Number.isFinite(pt.yTrue) && Number.isFinite(pt.predV2) && Number.isFinite(pt.predV3),
    `Non-finite parity point ${pt.ik14}`
  );
}

// Retraction & honest disclosure checks across src/
const retractedBbbPatterns = [/17\.78%/, /Martins Polar/i, /15\.72%/, /w\s*∝\s*σ/];
function scanSrc(dir) {
  for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
    const full = path.join(dir, entry.name);
    if (entry.isDirectory()) scanSrc(full);
    else if (/\.(ts|tsx|css|json)$/.test(entry.name)) {
      const txt = fs.readFileSync(full, 'utf8');
      for (const re of retractedBbbPatterns) {
        assert.ok(!re.test(txt), `Retracted pattern ${re} found in ${path.relative(WEB_ROOT, full)}`);
      }
    }
  }
}
scanSrc(path.join(WEB_ROOT, 'src'));
const qsSrc = fs.readFileSync(path.join(WEB_ROOT, 'src/components/QuickstartAndFooter.tsx'), 'utf8');
assert.ok(
  qsSrc.includes('never routed through') && qsSrc.includes('−0.3109') && qsSrc.includes('Cefotaxime'),
  'QuickstartAndFooter.tsx must state direct rat-trained ML Sato scope and −0.3109 without Cefotaxime'
);
const typesSrc = fs.readFileSync(path.join(WEB_ROOT, 'src/data/types.ts'), 'utf8');
const indexSrc = fs.readFileSync(path.join(WEB_ROOT, 'index.html'), 'utf8');
assert.ok(
  typesSrc.includes('https://doi.org/10.5281/zenodo.25245313') &&
    indexSrc.includes('https://doi.org/10.5281/zenodo.25245313'),
  'bbb_web must wire live Concept DOI https://doi.org/10.5281/zenodo.25245313'
);

console.log(
  `[PASS] bbb_web v3 data fidelity verified (${data.meta.dataStatus}): ` +
    `N=${data.parityPoints.length} parity pts, ${data.drugCatalog.length} drugs, ` +
    `V2 R2=${data.headline.v2.r2} -> V3 R2=${data.headline.v3.r2} (RMSE=${data.headline.v3.rmse}, rho=${data.headline.v3.spearman_rho}, 3x=${data.headline.v3.within_3fold_pct}%), 0 retracted strings`
);
