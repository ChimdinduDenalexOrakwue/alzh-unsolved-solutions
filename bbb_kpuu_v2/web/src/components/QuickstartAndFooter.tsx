import { useState } from 'react';
import rawData from '../data/bbbData.json';
import { ORCID_URL, PAPER_DOI_URL, PROBLEM_REF_URL, type BbbWebData } from '../data/types.ts';
import { CheckIcon, ClipboardIcon } from './Icons.tsx';
import { InfoTooltip } from './InfoTooltip.tsx';
import { FooterSuiteNav } from './ProjectSwitcher.tsx';

const DATA = rawData as unknown as BbbWebData;

type CodeTab = 'pip' | 'python' | 'cli' | 'verify';

const CODE_TABS: Record<CodeTab, { label: string; meta: string; code: string }> = {
  pip: {
    label: 'Install',
    meta: 'Py 3.11+',
    code: 'pip install -e open_problems/alzh_unsolved/bbb_kpuu_v2',
  },
  python: {
    label: 'Python',
    meta: 'Predict + simulate',
    code: [
      'from bbb_kpuu import predict_kpuu, simulate_leicns_pk, LeiCNSParameters',
      '',
      'preds = predict_kpuu(["Cn1cnc2c1c(=O)n(C)c(=O)n2C"])  # Caffeine',
      'print(preds[0].ik14, preds[0].log10_kpuu, preds[0].regime)',
      '',
      'sim = simulate_leicns_pk(LeiCNSParameters(kpuu_brain=0.053, fu_plasma=0.10, fu_brain=0.03))',
      'print(f"Kp,uu,ECF={sim.kpuu_ecf_ss:.3f}  CSF/ECF={sim.csf_to_ecf_ratio_ss:.2f}x")',
    ].join('\n'),
  },
  cli: {
    label: 'CLI',
    meta: 'Command line',
    code: [
      'bbb-kpuu predict "Cn1cnc2c1c(=O)n(C)c(=O)n2C"',
      'bbb-kpuu ionize "CC(=O)Oc1ccccc1C(=O)O" --ph 7.4',
      'bbb-kpuu simulate --kpuu 0.053 --fup 0.10 --fub 0.03 --ki-nm 10 --hours 24',
      'bbb-kpuu inspect',
    ].join('\n'),
  },
  verify: {
    label: 'Verify',
    meta: 'Leak-free check suite',
    code: [
      'cd open_problems/alzh_unsolved/bbb_kpuu_v2',
      'OMP_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 .venv/bin/python tests/verify_bbb_v2.py',
      'OMP_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 .venv/bin/python tests/verify_v3_zero_leakage.py',
      'OMP_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 .venv/bin/python tests/test_bbb_kpuu_pkg.py',
    ].join('\n'),
  },
};

export function QuickstartAndFooter() {
  const [tab, setTab] = useState<CodeTab>('pip');
  const [copied, setCopied] = useState<boolean>(false);

  const active = CODE_TABS[tab];

  const handleCopy = async () => {
    try {
      await navigator.clipboard.writeText(active.code);
      setCopied(true);
      window.setTimeout(() => setCopied(false), 1800);
    } catch {
      setCopied(false);
    }
  };

  return (
    <>
      <section id="quickstart" className="band-section">
        <div className="container">
          <div className="section-header-row">
            <div className="section-heading-stack">
              <h2 className="section-title">
                Run locally{' '}
                <InfoTooltip
                  ariaLabel="Local Python package, CLI, and leak verification checks"
                  content="Install the Python package (Python 3.11 or newer) to predict free brain-to-blood ratios, calculate drug charge at any pH, run the 24-hour brain simulator, and replay our leak-free verification tests."
                />
              </h2>
            </div>
          </div>

          <div className="console-box">
            <div className="terminal-chrome">
              <div className="terminal-chrome-left">
                <div className="terminal-switcher" role="tablist" aria-label="Code snippet selector">
                  {(['pip', 'python', 'cli', 'verify'] as const).map((k) => (
                    <button
                      key={k}
                      type="button"
                      role="tab"
                      aria-selected={tab === k}
                      className={`terminal-switch-tab mono${tab === k ? ' active' : ''}`}
                      onClick={() => setTab(k)}
                    >
                      {CODE_TABS[k].label}
                    </button>
                  ))}
                </div>
                <span className="terminal-title mono">{active.meta}</span>
              </div>
              <button type="button" className="term-copy-btn" onClick={() => void handleCopy()}>
                {copied ? <CheckIcon /> : <ClipboardIcon />}
                <span>{copied ? 'Copied' : 'Copy'}</span>
              </button>
            </div>
            <pre className="console-pre">
              <code>{active.code}</code>
            </pre>
          </div>
        </div>
      </section>

      <section className="drawers-section">
        <div className="container drawers-stack">
          <details className="drawer-card">
            <summary className="drawer-trigger">
              <span className="drawer-title">Method &amp; verification</span>
              <span className="drawer-icon" aria-hidden="true" />
            </summary>
            <div className="drawer-body">
              <div className="details-grid">
                <div>
                  <div className="glossary-term">Direct Free Brain Measurements Only</div>
                  <div className="glossary-def">
                    Every training and test target is a continuous lab measurement of free drug in brain tissue compared
                    with free drug in blood. We excluded broad total-brain ratios and yes/no screening lists because
                    fatty drugs can stick to brain tissue without ever reaching their active targets—for example,
                    verapamil (0.053) and loperamide (0.007) are strongly pumped out despite looking brain-friendly on
                    total-brain scales, unlike diazepam (1.07) and caffeine (0.96).
                  </div>
                </div>
                <div>
                  <div className="glossary-term">Strict Isolation of New Chemical Families</div>
                  <div className="glossary-def">
                    All {DATA.meta.nWtRat} rat drugs were partitioned into five isolated chemical groups so that no test
                    molecule has a fingerprint similarity above 0.40 to any training drug (maximum observed:{' '}
                    {DATA.meta.maxPrimaryCrossFoldTanimoto.toFixed(4)}, with zero tautomer duplicates across all 932
                    curated compounds). Every helper dataset for barrier pumps and acidity is scrubbed against each
                    outer test fold before training, and inner validation checks never touch held-out target answers.
                  </div>
                </div>
                <div>
                  <div className="glossary-term">3D Physics, Quantum Chemistry &amp; Barrier Pumps</div>
                  <div className="glossary-def">
                    The model combines three layers of physical chemistry: quantum solvation energies across eight
                    solvents (DMSO solvation alone correlates at r = +0.55 with brain entry), 3D docking into human
                    P-gp (7A69, 6C0V) and BCRP (6ETI) cryo-EM pump structures, trained acidity models for blood and
                    cell-pH charge balance, and a low-end floor adjustment.
                  </div>
                </div>
                <div>
                  <div className="glossary-term">Prediction Ranges &amp; Human Brain Check</div>
                  <div className="glossary-def">
                    Calibrated 90% ranges cover{' '}
                    {(DATA.conformal.levels['90pct'].adaptive_conformal_coverage * 100).toFixed(1)}% of unseen drugs
                    (width {DATA.conformal.levels['90pct'].adaptive_mean_width_log10.toFixed(2)} log units). Checks on
                    the 16-drug Sato human study use direct rat-trained ML predictions. They are never routed through
                    the 5-compartment brain ODE. On all 16 drugs, R² is{' '}
                    {DATA.satoHumanMatched?.n16?.v3.r2.toFixed(4) ?? '0.3557'} (RMSE{' '}
                    {DATA.satoHumanMatched?.n16?.v3.rmse.toFixed(3) ?? '0.487'}), but drops to R² = −0.3109 without
                    Cefotaxime. On the 13 drugs with paired rat data, R² is{' '}
                    {DATA.satoHumanMatched?.n13?.v3.r2.toFixed(4) ?? '−0.4973'}. Model RMSE (
                    {DATA.satoHumanMatched?.n13?.v3.rmse.toFixed(3) ?? '0.514'}) edges out wet-lab rat (
                    {DATA.satoHumanMatched?.n13?.wet_lab_rat_brain.rmse.toFixed(3) ?? '0.545'}), yet trails wet-lab rat
                    on MAE, Pearson r, and rank correlation.
                  </div>
                </div>
              </div>
            </div>
          </details>

          <details className="drawer-card">
            <summary className="drawer-trigger">
              <span className="drawer-title">Limits &amp; noise floor</span>
              <span className="drawer-icon" aria-hidden="true" />
            </summary>
            <div className="drawer-body">
              <div className="details-grid">
                <div>
                  <div className="glossary-term">Why Lab Noise Sets a Natural Ceiling</div>
                  <div className="glossary-def">
                    On these {DATA.noiseFloor.nWtRat} drugs (data variance {DATA.noiseFloor.varY.toFixed(4)}), error and
                    R² are linked by exact algebra: hitting error ≤ 0.42 mathematically requires R² ≥{' '}
                    {DATA.noiseFloor.r2RequiredForRmse042.toFixed(3)}. Meanwhile, comparing repeat rat measurements of
                    the exact same drug across different labs ({DATA.noiseFloor.primaryDedupNCompounds} drugs after
                    removing {DATA.noiseFloor.primaryDedupCopiesRemoved} copied records) reveals natural lab scatter of
                    ±{DATA.noiseFloor.primaryDedupSigma.toFixed(3)} log units, which places an upper accuracy ceiling
                    near R² ≈ {DATA.noiseFloor.r2AssayCeilingWeighted.toFixed(2)}.
                  </div>
                </div>
                <div>
                  <div className="glossary-term">Hardest Drug Classes &amp; Low-End Floor Caveat</div>
                  <div className="glossary-def">
                    Across the central 81.5% of drugs (540 compounds), prediction error is already below 0.40. Most
                    remaining error concentrates in three difficult groups: 9 drugs stuck at the exact low value of
                    0.0018 from one study (CHEMBL4373746, where raw records did not confirm a formal detection floor;
                    our floor-adjusted model reduces their error from {DATA.noiseFloor.floorV2Rmse.toFixed(3)} to{' '}
                    {(DATA.noiseFloor.floorV3Rmse ?? DATA.noiseFloor.floorV2Rmse).toFixed(3)}), 55 drugs actively pulled
                    into the brain by entry carriers, and strongly acidic or dual-charged molecules.
                  </div>
                </div>
              </div>
            </div>
          </details>
        </div>
      </section>

      <footer className="site-footer">
        <div className="container">
          <FooterSuiteNav currentId="bbb" />

          <div className="footer-links">
            <a
              href={PAPER_DOI_URL}
              target="_blank"
              rel="noreferrer"
              className="footer-link"
              title="Zenodo Concept DOI 10.5281/zenodo.25245313"
            >
              Paper
            </a>
            <span className="footer-vrule" aria-hidden="true" />
            <a href={PROBLEM_REF_URL} target="_blank" rel="noreferrer" className="footer-link">
              Problem
            </a>
            <span className="footer-vrule" aria-hidden="true" />
            <a
              href={ORCID_URL}
              target="_blank"
              rel="noreferrer"
              className="footer-link"
              aria-label="Denalex Orakwue ORCID 0009-0003-9851-042X"
              title="ORCID 0009-0003-9851-042X"
            >
              Denalex Orakwue
            </a>
          </div>
        </div>
      </footer>
    </>
  );
}
