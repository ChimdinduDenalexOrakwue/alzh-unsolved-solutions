#!/usr/bin/env node
/**
 * End-to-end Playwright verification for open_problems/bbb_web/dist/.
 * Checks zero console/page errors, all 4 interactive modules, tabs, sliders, filters,
 * cross-module AD->LeiCNS jump, SEO/JSON-LD metadata, and desktop + mobile viewports.
 * Uses pre-cached Chromium headless shell (zero browser downloads).
 */
import assert from 'node:assert/strict';
import http from 'node:http';
import fs from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);
const WEB_ROOT = path.resolve(__dirname, '..');
const DIST_DIR = path.join(WEB_ROOT, 'dist');
const BBB_DATA = JSON.parse(fs.readFileSync(path.join(WEB_ROOT, 'src/data/bbbData.json'), 'utf8'));

const pwPkgPath = process.env.PW_CORE_PATH || '/tmp/bbb-web-pw/node_modules/playwright-core';
const require = createRequire(import.meta.url);
const { chromium } = require(pwPkgPath);

const CHROME_BIN =
  process.env.CHROME_EXECUTABLE ||
  path.join(
    process.env.HOME || '',
    'Library/Caches/ms-playwright/chromium_headless_shell-1248/chrome-headless-shell-mac-arm64/chrome-headless-shell'
  );

const MIME = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'application/javascript; charset=utf-8',
  '.css': 'text/css; charset=utf-8',
  '.json': 'application/json; charset=utf-8',
  '.svg': 'image/svg+xml',
  '.png': 'image/png',
  '.xml': 'application/xml',
  '.txt': 'text/plain',
};

function startStaticServer(dir) {
  return new Promise((resolve) => {
    const server = http.createServer((req, res) => {
      const urlPath = (req.url || '/').split('?')[0];
      let filePath = path.join(dir, urlPath === '/' ? 'index.html' : urlPath);
      if (!fs.existsSync(filePath) || fs.statSync(filePath).isDirectory()) {
        filePath = path.join(dir, 'index.html');
      }
      const ext = path.extname(filePath);
      res.writeHead(200, { 'Content-Type': MIME[ext] || 'application/octet-stream' });
      fs.createReadStream(filePath).pipe(res);
    });
    server.listen(0, '127.0.0.1', () => {
      const addr = server.address();
      resolve({ server, port: addr.port });
    });
  });
}

async function run() {
  const { server, port } = await startStaticServer(DIST_DIR);
  const url = `http://127.0.0.1:${port}/`;
  const browser = await chromium.launch({ executablePath: CHROME_BIN, headless: true });

  const consoleErrors = [];
  const pageErrors = [];

  try {
    // 1. Desktop viewport check
    const page = await browser.newPage({ viewport: { width: 1366, height: 900 } });
    page.on('console', (msg) => {
      if (msg.type() === 'error') consoleErrors.push(msg.text());
    });
    page.on('pageerror', (err) => pageErrors.push(err.message));

    await page.goto(url, { waitUntil: 'networkidle' });

    // Check SEO & JSON-LD
    const title = await page.title();
    assert.ok(title.includes('BBB Kp,uu'), `Unexpected title: ${title}`);
    const ldJson = await page.locator('script[type="application/ld+json"]').textContent();
    const parsedLd = JSON.parse(ldJson || '{}');
    assert.ok(Array.isArray(parsedLd['@graph']) && parsedLd['@graph'].length >= 4, 'JSON-LD @graph incomplete');

    // Check Hero (no marketing KPI strip) + Hero SVG zero text overflow/clipping
    const h1 = await page.locator('h1.hero-title').textContent();
    assert.ok(h1 && h1.includes('blood–brain barrier'), `Unexpected H1: ${h1}`);
    assert.equal(await page.locator('.hero-metric-strip').count(), 0);
    const heroOverflowTexts = await page.evaluate(() => {
      const svg = document.querySelector('.hero-diagram-frame .desktop-only-block svg');
      if (!svg) return ['MISSING_DESKTOP_HERO_SVG'];
      const vb = svg.viewBox.baseVal;
      const issues = [];
      for (const t of svg.querySelectorAll('text')) {
        const b = t.getBBox();
        if (b.x < vb.x || b.x + b.width > vb.x + vb.width - 2 || b.y < vb.y || b.y + b.height > vb.y + vb.height) {
          issues.push(`${t.textContent?.trim()}: [${b.x.toFixed(1)}..${(b.x + b.width).toFixed(1)} / ${vb.width}]`);
        }
      }
      return issues;
    });
    assert.deepEqual(heroOverflowTexts, [], `Hero SVG text overflow: ${heroOverflowTexts.join('; ')}`);
    if (process.env.PW_SHOT_DIR) {
      await page.locator('.hero-diagram-frame').screenshot({ path: path.join(process.env.PW_SHOT_DIR, 'hero_desktop.png') });
    }

    // Module 1: Parity scatter & right-panel tabs
    const circles = await page.locator('#benchmarks .svg-chart-wrap svg circle, #benchmarks .svg-chart-wrap svg rect[style*="cursor"]').count();
    assert.equal(circles, 663, `Expected 663 WT Rat scatter points, got ${circles}`);
    const expR2 = BBB_DATA.headline.v3.r2.toFixed(4);
    const expRmse = BBB_DATA.headline.v3.rmse.toFixed(4);
    const expFl = BBB_DATA.noiseFloor.floorV3Rmse.toFixed(4);
    const benchInitial = await page.locator('#benchmarks .parity-stats-row').textContent();
    assert.ok(benchInitial && benchInitial.includes(expR2) && benchInitial.includes(expRmse), `Expected V3 headline ${expR2}/${expRmse}: ${benchInitial}`);
    await page.getByRole('tab', { name: 'Models & Ablations' }).click();
    assert.ok(await page.locator('#benchmarks').textContent().then((t) => t.includes('V3 Strictly Nested Per-Fold Headline')));
    await page.getByRole('tab', { name: 'Tobit & Shrinkage' }).click();
    assert.ok(await page.locator('#benchmarks').textContent().then((t) => t.includes('CHEMBL4373746') && t.includes(expFl)));
    await page.getByRole('tab', { name: 'Noise Floor & Proof' }).click();
    const nfText = await page.locator('#benchmarks').textContent();
    assert.ok(nfText && nfText.includes('0.6151') && nfText.includes(BBB_DATA.noiseFloor.primaryDedupSigma.toFixed(4)));
    assert.ok(!nfText.includes('0.2745'), 'Deprecated mixed-species 0.2745 heuristic must not appear');

    // Module 2: LeiCNS-PK3.0 presets & slider update + Rat PS_BBB responsiveness
    await page.getByRole('button', { name: /Diazepam/i }).click();
    const diazText = await page.locator('#leicns-pk .telemetry-grid').textContent();
    assert.ok(diazText && diazText.includes('1.070'), `Expected Diazepam Kp,uu 1.070 in telemetry: ${diazText}`);
    await page.getByRole('button', { name: /Loperamide/i }).click();
    const lopText = await page.locator('#leicns-pk .telemetry-grid').textContent();
    assert.ok(lopText && lopText.includes('0.007'), `Expected Loperamide Kp,uu 0.007 in telemetry: ${lopText}`);
    await page.getByRole('button', { name: /^Rat$/i }).click();
    const psSlider = page.locator('#leicns-pk input[type="range"]').nth(1);
    await psSlider.fill('25');
    await psSlider.dispatchEvent('input');
    const ratLowPs = await page.locator('#leicns-pk .telemetry-grid').textContent();
    const ratLowPath = await page.locator('#leicns-pk .svg-chart-wrap svg path').last().getAttribute('d');
    await psSlider.fill('300');
    await psSlider.dispatchEvent('input');
    const ratHighPs = await page.locator('#leicns-pk .telemetry-grid').textContent();
    const ratHighPath = await page.locator('#leicns-pk .svg-chart-wrap svg path').last().getAttribute('d');
    assert.notEqual(ratLowPs, ratHighPs, 'Rat PS_BBB slider must update ODE telemetry (no 1.0 mL/h clamp bug)');
    assert.notEqual(ratLowPath, ratHighPath, 'Rat PS_BBB slider must update ODE SVG trajectory');
    await page.getByRole('button', { name: /^Human$/i }).click();

    // Module 3: Transporter selector & Micro-pKa preset
    await page.getByRole('tab', { name: /OAT3/i }).click();
    assert.ok(await page.locator('#transporters-pka .tx-detail-box').textContent().then((t) => t.includes('Organic Anion Transporter 3')));
    await page.getByRole('button', { name: /Zwitterion \(Gabapentin\)/i }).click();
    assert.ok(await page.locator('#transporters-pka').textContent().then((t) => t.includes('Zwitterion')));

    // Module 4: AD Explorer search & Load into LeiCNS-PK3.0 cross-module jump
    const search = page.locator('#ad-explorer input[type="search"]');
    await search.fill('Atorvastatin');
    await page.locator('#ad-explorer tbody tr').first().click();
    const detailText = await page.locator('#ad-explorer .explorer-grid').textContent();
    assert.ok(detailText && detailText.includes('LEADe'), 'Expected Atorvastatin LEADe clinical note');
    const pillTexts = await page.locator('#ad-explorer .liabilities-row .tag-badge').allTextContents();
    assert.equal(new Set(pillTexts.map((s) => s.trim())).size, pillTexts.length, `Duplicate liability pills: ${pillTexts.join(', ')}`);
    await page.getByRole('button', { name: /Load ATORVASTATIN into LeiCNS-PK3\.0/i }).click();
    const loadedBanner = await page.locator('#leicns-pk .custom-loaded-banner').textContent();
    assert.ok(loadedBanner && loadedBanner.includes('ATORVASTATIN'), 'Expected cross-module load banner');

    // Quickstart console tabs + collapsible drawers
    await page.getByRole('tab', { name: 'CLI', exact: true }).click();
    assert.ok(await page.locator('#quickstart .console-pre').textContent().then((t) => t.includes('bbb-kpuu simulate')));

    // Check horizontal overflow on desktop
    const desktopOverflow = await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth + 2);
    assert.equal(desktopOverflow, false, 'Desktop horizontal overflow detected');
    await page.close();

    // 2. Mobile viewport check (390 x 844)
    const mPage = await browser.newPage({ viewport: { width: 390, height: 844 } });
    mPage.on('console', (msg) => {
      if (msg.type() === 'error') consoleErrors.push(`[mobile] ${msg.text()}`);
    });
    mPage.on('pageerror', (err) => pageErrors.push(`[mobile] ${err.message}`));
    await mPage.goto(url, { waitUntil: 'networkidle' });
    const mobileOverflow = await mPage.evaluate(() => document.documentElement.scrollWidth > window.innerWidth + 2);
    assert.equal(mobileOverflow, false, 'Mobile horizontal overflow detected');
    await mPage.close();

    assert.equal(consoleErrors.length, 0, `Console errors: ${consoleErrors.join('; ')}`);
    assert.equal(pageErrors.length, 0, `Page errors: ${pageErrors.join('; ')}`);

    console.log(
      '[PASS] Playwright E2E verification PASSED: 0 console errors, 0 page errors, 663 parity pts, all 4 modules + desktop/mobile responsive checks verified!'
    );
  } finally {
    await browser.close();
    server.close();
  }
}

run().catch((err) => {
  console.error('[FAIL] Playwright verification failed:', err);
  process.exit(1);
});
