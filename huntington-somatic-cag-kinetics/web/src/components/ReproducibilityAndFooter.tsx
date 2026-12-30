import { useState } from 'react';
import {
  AlertIcon,
  BookIcon,
  CheckIcon,
  ClipboardIcon,
  DocIcon,
  GitHubIcon,
} from './Icons.tsx';
import { FooterSuiteNav } from './ProjectSwitcher.tsx';

export const RESEARCH_HUB_URL = 'https://denalex-computational-science.pages.dev/';
export const GITHUB_REPO_URL =
  'https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/tree/main/huntington-somatic-cag-kinetics';
export const ZENODO_CONCEPT_DOI_URL = 'https://doi.org/10.5281/zenodo.24708715';
export const ORCID_URL = 'https://orcid.org/0009-0003-9851-042X';

type VerifyTab = 'lean' | 'python';
type CopyState = 'idle' | 'copied' | 'failed';

const VERIFY_COMMANDS: Record<VerifyTab, string> = {
  lean: [
    'git clone https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions.git',
    'cd alzh-unsolved-solutions/huntington-somatic-cag-kinetics/lean',
    'lake exe cache get && lake build',
  ].join('\n'),
  python: [
    'cd alzh-unsolved-solutions/huntington-somatic-cag-kinetics/analytical',
    'python3 verify_proof.py',
  ].join('\n'),
};

const GLOSSARY_ITEMS = [
  {
    term: 'DNA repeat (CAG)',
    def: 'A three-letter DNA pattern in the Huntington gene. People with the condition inherit 40 or more copies, and brain cells slowly add extra copies over decades.',
  },
  {
    term: 'Autopsy snapshot',
    def: 'A single after-death measurement of repeat lengths in surviving brain cells at one age, paired with the share of cells still alive.',
  },
  {
    term: 'Hidden overlap (aliasing)',
    def: 'When two very different diseases—fast repeat growth with fast cell death versus slow growth with slow death—leave the exact same autopsy picture.',
  },
  {
    term: 'Age timing gap (5.7 hours at 150 repeats)',
    def: 'How much longer a surviving cell at age 60 has spent at a given repeat length compared with age 45. Past 150 repeats this gap shrinks to hours.',
  },
  {
    term: 'Smooth curve fitting',
    def: 'Borrowing statistical strength across neighboring repeat lengths instead of trying to estimate one single repeat length by itself.',
  },
  {
    term: 'Machine-checked proof (Lean 4)',
    def: 'A computer proof checker that verifies every logical step from basic math rules, leaving zero skipped steps (known as 0 sorry).',
  },
];

export function ReproducibilityAndFooter() {
  const [tab, setTab] = useState<VerifyTab>('lean');
  const [copyState, setCopyState] = useState<CopyState>('idle');
  const [mathOpen, setMathOpen] = useState(false);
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
            {/* Left: Always-Visible Dark Console for Local Verification */}
            <div className="repro-console-col">
              <h2 className="section-title">Verify locally</h2>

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
                      Lean 4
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
                      Python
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

            {/* Right: Collapsible Methods, Limits & Glossary */}
            <div className="repro-drawers-col">
              <div className="drawer-card">
              <button
                type="button"
                className="drawer-trigger"
                aria-expanded={mathOpen}
                onClick={() => setMathOpen((v) => !v)}
              >
                <span className="drawer-title-wrap">
                  <DocIcon color="currentColor" />
                  <span className="drawer-title">Methods</span>
                </span>
                <span className="drawer-icon mono" aria-hidden="true">
                  {mathOpen ? '−' : '+'}
                </span>
              </button>
                {mathOpen && (
                  <div className="drawer-body">
                    <ul className="limits-list">
                      <li>
                        <strong>Step-by-step cell model:</strong> Each simulated brain cell starts at
                        repeat length <code className="inline-code">k₀</code> and either grows by one
                        copy at rate <code className="inline-code">λ_k</code> or dies at rate{' '}
                        <code className="inline-code">μ_k</code> per year, giving a combined exit speed{' '}
                        <code className="inline-code">γ_k = λ_k + μ_k</code>.
                      </li>
                      <li>
                        <strong>Theorem 1 (Single-age overlap):</strong> Whenever any brain cells die
                        before autopsy (<code className="inline-code">S &lt; 1</code>), a full
                        continuous family of different growth and death speeds leaves the exact same
                        repeat bars and surviving-cell fraction at one age.
                      </li>
                      <li>
                        <strong>Theorem 2 (Two-step recovery):</strong> Two repeat histograms for the
                        same starting repeat length <code className="inline-code">k₀</code> at distinct
                        positive ages (<code className="inline-code">0 &lt; T₁ &lt; T₂</code>) uniquely
                        recover every growth speed (<code className="inline-code">λ_k</code>) and every
                        relative death difference (<code className="inline-code">μ_k − μ_(k₀)</code>),
                        up to one shared baseline shift <code className="inline-code">c</code>. Adding
                        one surviving-cell fraction <code className="inline-code">S_(k₁)(T₃)</code> at
                        a positive age (<code className="inline-code">T₃ &gt; 0</code>) and a starting
                        repeat of at least <code className="inline-code">k₀</code> (
                        <code className="inline-code">k₁ ≥ k₀</code>; at age 0, survival is always 1)
                        pins <code className="inline-code">c = 0</code>, locks in every exact death rate
                        via a guaranteed one-variable search, and recovers the second survival fraction
                        automatically.
                      </li>
                      <li>
                        <strong>Theorem 3 (5-group paradox):</strong> When longer inherited repeats are
                        only seen at younger ages, swapping two exit speeds (at lengths 45 and 46)
                        creates two distinct diseases that match all five autopsy histograms and
                        survival rates identically.
                      </li>
                      <li>
                        <strong>Theorems 4 &amp; 5 (150-repeat cliff):</strong> Using rates calibrated
                        to the 2025 Handsaker brain-cell study, the timing gap between ages 45 and 60
                        shrinks to 5.7 hours at 150 repeats (sensitivity factor 98.0). By a fundamental
                        information law, static autopsy snapshots then require{' '}
                        <code className="inline-code">1.61×10⁹</code> cells per age compared with{' '}
                        <code className="inline-code">180</code> cells for live cell tracking—a ~9M× gap
                        at 150 repeats and ~17M× at 170 repeats.
                      </li>
                    </ul>
                  </div>
                )}
              </div>

              <div className="drawer-card">
                <button
                  type="button"
                  className="drawer-trigger"
                  aria-expanded={limitsOpen}
                  onClick={() => setLimitsOpen((v) => !v)}
                >
                  <span className="drawer-title-wrap">
                    <AlertIcon />
                    <span className="drawer-title">Limits</span>
                  </span>
                  <span className="drawer-icon mono" aria-hidden="true">
                    {limitsOpen ? '−' : '+'}
                  </span>
                </button>
                {limitsOpen && (
                  <div className="drawer-body">
                    <ul className="limits-list">
                      <li>
                        <strong>Simulated examples only:</strong> Every chart on this page is computed
                        live from our math equations—with no patient data or new clinical records.
                      </li>
                      <li>
                        <strong>One-step forward growth:</strong> The proved model tracks single-step
                        repeat growth (<code className="inline-code">k → k + 1</code>) and cell death
                        with steady rates. Repeat shrinkage or multi-step jumps would require larger
                        models.
                      </li>
                      <li>
                        <strong>Differences between people:</strong> DNA-repair genes (such as{' '}
                        <em>MSH3</em> or <em>FAN1</em>) shift repeat growth speeds from person to
                        person. Our theorems describe exact population curves, while real finite studies
                        also need smooth curve fitting above ~150 repeats.
                      </li>
                      <li>
                        <strong>What Lean 4 checks:</strong> Lean 4 formally checks all 36 core
                        theorems (Lemmas 1–4 and 6, Theorems 1–4, and Corollary 3.1) with zero skipped
                        steps. Two remaining results—general-gap Lemma 5 and the information-bound
                        Theorem 5—are proved on paper and verified numerically in{' '}
                        <code className="inline-code">verify_proof.py</code>.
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
                    <span className="drawer-title">Glossary</span>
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
          <FooterSuiteNav currentId="huntington" />

          <div className="footer-links">
            <a
              href={ZENODO_CONCEPT_DOI_URL}
              target="_blank"
              rel="noreferrer"
              className="footer-icon-link"
            >
              <DocIcon color="currentColor" />
              <span>Paper</span>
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
              href={ORCID_URL}
              target="_blank"
              rel="noreferrer"
              className="footer-icon-link"
              aria-label="Denalex Orakwue ORCID 0009-0003-9851-042X"
              title="ORCID 0009-0003-9851-042X"
            >
              <span>Denalex Orakwue</span>
            </a>
          </div>
        </div>
      </footer>
    </>
  );
}
