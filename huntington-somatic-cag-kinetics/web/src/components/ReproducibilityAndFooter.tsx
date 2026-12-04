import { useState } from 'react';
import {
  AlertIcon,
  BookIcon,
  CheckIcon,
  ClipboardIcon,
  DocIcon,
  GitHubIcon,
  GridIcon,
} from './Icons.tsx';

export const RESEARCH_HUB_URL = 'https://research-index-4t5.pages.dev';
export const GITHUB_REPO_URL =
  'https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/tree/main/huntington-somatic-cag-kinetics';
export const ZENODO_CONCEPT_DOI_URL = 'https://doi.org/10.5281/zenodo.24708715';
export const ORCID_URL = 'https://orcid.org/0009-0003-9851-042X';

type VerifyTab = 'lean' | 'python';
type CopyState = 'idle' | 'copied' | 'failed';

const VERIFY_COMMANDS: Record<VerifyTab, string> = {
  lean: [
    '# Verify all 36 theorems in Lean 4 (v4.33.1, 0 sorry, standard axioms)',
    'git clone https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions.git',
    'cd alzh-unsolved-solutions/huntington-somatic-cag-kinetics/lean',
    'lake exe cache get',
    'lake build',
  ].join('\n'),
  python: [
    '# Run all 6/6 symbolic & 60-to-100-digit mpmath verification suites',
    'cd alzh-unsolved-solutions/huntington-somatic-cag-kinetics/analytical',
    'python3 verify_proof.py',
    '# Checks: symbolic ODEs, 100-digit Algorithm 1, m=1 aliasing,',
    '#         5-allele HD cohort paradox, Loewner DPI & Handsaker-2025 table',
  ].join('\n'),
};

const GLOSSARY_ITEMS = [
  {
    term: 'CAG repeat',
    def: 'A three-letter DNA pattern in the HTT gene. People with Huntington’s disease inherit 40 or more copies, and brain cells slowly add extra copies over decades.',
  },
  {
    term: 'Autopsy snapshot',
    def: 'A single post-mortem count of repeat lengths in surviving brain cells at donor age T, plus the fraction of cells still alive S(T).',
  },
  {
    term: 'Aliasing',
    def: 'When two different sets of biological rates (fast growth + fast death vs. slow growth + slow death) produce the exact same autopsy data.',
  },
  {
    term: 'Residence-time gap (Δm_k)',
    def: 'How much longer a surviving cell at age T₂ has stayed at repeat length k compared to age T₁. At 150 CAG this gap shrinks to just 5.7 hours.',
  },
  {
    term: 'Loewner DPI (I_snap ⪯ I_path)',
    def: 'A statistical law proving that cross-sectional autopsy snapshots can never beat watching live cell trajectories over time.',
  },
  {
    term: 'Lean 4 (0 sorry)',
    def: 'A computer proof checker that verifies every logical step of our 36 theorems from first axioms with zero skipped steps.',
  },
];

export function ReproducibilityAndFooter() {
  const [tab, setTab] = useState<VerifyTab>('lean');
  const [copyState, setCopyState] = useState<CopyState>('idle');
  const [limitsOpen, setLimitsOpen] = useState(false);
  const [glossaryOpen, setGlossaryOpen] = useState(false);

  const handleCopy = async () => {
    const text = VERIFY_COMMANDS[tab];
    try {
      if (!navigator.clipboard || typeof navigator.clipboard.writeText !== 'function') {
        throw new Error('Clipboard unavailable');
      }
      await navigator.clipboard.writeText(text);
      setCopyState('copied');
    } catch {
      setCopyState('failed');
    }
    window.setTimeout(() => setCopyState('idle'), 2000);
  };

  return (
    <>
      <section id="reproducibility" className="band-section band-tinted">
        <div className="container">
          <div className="repro-grid">
            {/* Left: Dark Console for Local Verification */}
            <div className="repro-console-col">
              <p className="eyebrow mono">REPRODUCE LOCALLY · OPEN CODE</p>
              <h2 className="section-title">Check the proofs on your own machine</h2>
              <p className="section-intro">
                Compile all 36 Lean 4 theorems from scratch or run all 6/6 arbitrary-precision
                Python checks in minutes.
              </p>

              <div className="console-box">
                <div className="console-tabs-bar">
                  <div className="console-tabs" role="tablist" aria-label="Verification runtime">
                    <button
                      type="button"
                      role="tab"
                      aria-selected={tab === 'lean'}
                      className={`console-tab${tab === 'lean' ? ' active' : ''}`}
                      onClick={() => {
                        setTab('lean');
                        setCopyState('idle');
                      }}
                    >
                      Lean 4 (36 theorems)
                    </button>
                    <button
                      type="button"
                      role="tab"
                      aria-selected={tab === 'python'}
                      className={`console-tab${tab === 'python' ? ' active' : ''}`}
                      onClick={() => {
                        setTab('python');
                        setCopyState('idle');
                      }}
                    >
                      Python verify_proof.py (6/6)
                    </button>
                  </div>

                  <button
                    type="button"
                    className={`console-copy-btn mono${copyState === 'failed' ? ' copy-failed' : ''}`}
                    aria-label="Copy verification commands"
                    onClick={handleCopy}
                  >
                    {copyState === 'copied' ? (
                      <>
                        <CheckIcon />
                        <span>Copied</span>
                      </>
                    ) : copyState === 'failed' ? (
                      <span>Copy failed</span>
                    ) : (
                      <>
                        <ClipboardIcon />
                        <span>Copy</span>
                      </>
                    )}
                  </button>
                </div>

                <pre className="console-pre">
                  <code>{VERIFY_COMMANDS[tab]}</code>
                </pre>
              </div>
            </div>

            {/* Right: Collapsible Honest Limits & Plain-English Glossary */}
            <div className="repro-drawers-col">
              <div className="drawer-card">
                <button
                  type="button"
                  className="drawer-trigger"
                  aria-expanded={limitsOpen}
                  onClick={() => setLimitsOpen((v) => !v)}
                >
                  <span className="drawer-title-wrap">
                    <AlertIcon />
                    <span className="drawer-title">Honest limits &amp; model scope</span>
                  </span>
                  <span className="drawer-icon mono" aria-hidden="true">
                    {limitsOpen ? '−' : '+'}
                  </span>
                </button>
                {limitsOpen && (
                  <div className="drawer-body">
                    <ul className="limits-list">
                      <li>
                        <strong>Illustrative simulations only:</strong> Every curve and cohort on
                        this page is generated live from our mechanistic CTMC equations (no patient
                        records or new clinical data).
                      </li>
                      <li>
                        <strong>One-step forward jumps:</strong> The proved model tracks unit
                        expansions (<code className="inline-code">k → k + 1</code>) and cell death (
                        <code className="inline-code">k → Δ</code>) with constant-in-time rates.
                        Repeat contractions or multi-step jumps need extended models.
                      </li>
                      <li>
                        <strong>Donor-to-donor variation:</strong> Real donors carry DNA-repair
                        modifier genes (like <em>MSH3</em> or <em>FAN1</em>) that shift rates across
                        people. Our theorems cover exact noiseless population distributions; finite
                        cohorts also need smooth pooling above 150 CAG.
                      </li>
                      <li>
                        <strong>Formalization boundary:</strong> Lean 4 verifies all 36 core
                        theorems (Lemmas 1–4, 6; Theorems 1–4; Corollary 3.1). General-gap Chebyshev
                        multisets (Lemma 5) and Fisher-matrix DPI bounds (Theorem 5) are proved
                        analytically and checked in <code className="inline-code">verify_proof.py</code>.
                      </li>
                    </ul>
                  </div>
                )}
              </div>

              <div className="drawer-card">
                <button
                  type="button"
                  className="drawer-trigger"
                  aria-expanded={glossaryOpen}
                  onClick={() => setGlossaryOpen((v) => !v)}
                >
                  <span className="drawer-title-wrap">
                    <BookIcon />
                    <span className="drawer-title">Words you&apos;ll see</span>
                  </span>
                  <span className="drawer-icon mono" aria-hidden="true">
                    {glossaryOpen ? '−' : '+'}
                  </span>
                </button>
                {glossaryOpen && (
                  <div className="drawer-body">
                    <div className="glossary-grid">
                      {GLOSSARY_ITEMS.map((item) => (
                        <div key={item.term}>
                          <div className="glossary-term">{item.term}</div>
                          <div className="glossary-def">{item.def}</div>
                        </div>
                      ))}
                    </div>
                  </div>
                )}
              </div>
            </div>
          </div>
        </div>
      </section>

      <footer className="site-footer">
        <div className="container">
          <div className="footer-row">
            <div className="footer-author">
              <strong>Chimdindu Denalex Orakwue</strong>
              <span className="footer-dot" aria-hidden="true">
                ·
              </span>
              <a
                href={ORCID_URL}
                target="_blank"
                rel="noreferrer"
                className="footer-inline-link mono"
              >
                ORCID 0009-0003-9851-042X
              </a>
              <span className="footer-dot" aria-hidden="true">
                ·
              </span>
              <span>MIT / CC-BY 4.0</span>
            </div>

            <div className="footer-links">
              <a
                href={ZENODO_CONCEPT_DOI_URL}
                target="_blank"
                rel="noreferrer"
                className="footer-icon-link mono"
              >
                <DocIcon color="currentColor" />
                <span>DOI 10.5281/zenodo.24708715</span>
              </a>
              <span className="footer-vrule" aria-hidden="true" />
              <a
                href={GITHUB_REPO_URL}
                target="_blank"
                rel="noreferrer"
                className="footer-icon-link"
              >
                <GitHubIcon />
                <span>GitHub</span>
              </a>
              <span className="footer-vrule" aria-hidden="true" />
              <a
                href={RESEARCH_HUB_URL}
                target="_blank"
                rel="noreferrer"
                className="footer-icon-link"
              >
                <GridIcon color="currentColor" />
                <span>Research Hub</span>
              </a>
            </div>
          </div>
        </div>
      </footer>
    </>
  );
}
