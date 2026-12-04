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
    '# Check all 36 proofs in Lean 4 (v4.33.1, 0 sorry, standard axioms)',
    'git clone https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions.git',
    'cd alzh-unsolved-solutions/huntington-somatic-cag-kinetics/lean',
    'lake exe cache get',
    'lake build',
  ].join('\n'),
  python: [
    '# Run all 6/6 high-precision Python verification checks',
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
    def: 'A single after-death count of repeat lengths in surviving brain cells at one age, plus the share of cells still alive.',
  },
  {
    term: 'Hidden overlap (aliasing)',
    def: 'When two different diseases (fast growth + fast death vs. slow growth + slow death) leave the exact same autopsy picture.',
  },
  {
    term: 'Timing gap (5.7 hours at 150 repeats)',
    def: 'How much longer a surviving cell at age 60 has spent at a repeat length compared to age 45. Past 150 repeats this gap shrinks to hours.',
  },
  {
    term: 'Smooth models',
    def: 'Fitting a smooth curve across nearby repeat lengths instead of trying to count one single repeat length at a time.',
  },
  {
    term: 'Machine-checked proof (Lean 4)',
    def: 'A computer program that checks every math step from basic rules, leaving zero skipped steps (called 0 sorry).',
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
            {/* Left: Dark Console for Local Verification */}
            <div className="repro-console-col">
              <h2 className="section-title">Run the checks on your own computer</h2>
              <p className="section-intro">
                Compile all 36 proofs in Lean 4 or run the 6 Python numerical tests in minutes.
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
                      Lean 4 (36 proofs)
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
                      Python checks (6/6)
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

            {/* Right: Collapsible Technical Details, Honest Limits & Plain-English Words */}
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
                    <span className="drawer-title">Technical math details</span>
                  </span>
                  <span className="drawer-icon mono" aria-hidden="true">
                    {mathOpen ? '−' : '+'}
                  </span>
                </button>
                {mathOpen && (
                  <div className="drawer-body">
                    <ul className="limits-list">
                      <li>
                        <strong>CTMC model:</strong> Each neuron evolves on repeat lengths{' '}
                        <code className="inline-code">k ≥ k₀</code> with expansion rate{' '}
                        <code className="inline-code">λ_k &gt; 0</code>, death hazard{' '}
                        <code className="inline-code">μ_k ≥ 0</code>, and total exit rate{' '}
                        <code className="inline-code">γ_k = λ_k + μ_k</code>.
                      </li>
                      <li>
                        <strong>Theorem 1 (Single-age aliasing):</strong> Whenever{' '}
                        <code className="inline-code">S_(k₀)(T) &lt; 1</code>, an exact continuous
                        family of distinct models matches both{' '}
                        <code className="inline-code">p_(k₀,T)</code> and{' '}
                        <code className="inline-code">S_(k₀)(T)</code> identically (closed-form
                        affine death in Thm 1(c); universal Karlin–Proschan family in Thm 1(b)).
                      </li>
                      <li>
                        <strong>Theorem 2 (Two-step recovery &amp; Algorithm 1):</strong> Two
                        conditioned repeat histograms{' '}
                        <code className="inline-code">(p_(k₀,T₁), p_(k₀,T₂))</code> at ages{' '}
                        <code className="inline-code">0 &lt; T₁ &lt; T₂</code> alone uniquely
                        recover all <code className="inline-code">λ_k</code> and all relative death
                        differences <code className="inline-code">μ_k − μ_(k₀)</code> up to one
                        shared baseline shift <code className="inline-code">c</code>. Adding one
                        surviving-cell fraction <code className="inline-code">S_(k₁)(T₃)</code> at
                        a positive age (<code className="inline-code">T₃ &gt; 0</code>) and starting
                        repeat length at least <code className="inline-code">k₀</code> (
                        <code className="inline-code">k₁ ≥ k₀</code>; at age 0, survival is always
                        1) sets <code className="inline-code">c = 0</code>, pinning every absolute{' '}
                        <code className="inline-code">μ_k</code> via globally convergent 1D
                        bisection (even with confluent poles or{' '}
                        <code className="inline-code">μ_k = 0</code>) and recovering{' '}
                        <code className="inline-code">S_(k₀)(T₂)</code> algebraically.
                      </li>
                      <li>
                        <strong>Theorem 3 (5-group paradox):</strong> Decreasing-age cohorts{' '}
                        <code className="inline-code">T₁ &gt; … &gt; T_r</code> admit an exact{' '}
                        <code className="inline-code">γ₄₅ ↔ γ₄₆</code> swap matching all 5
                        histograms and survival fractions identically.
                      </li>
                      <li>
                        <strong>Theorems 4 &amp; 5 (150-repeat cliff &amp; Loewner DPI):</strong> In
                        the calibrated Handsaker-2025 striatal MSN model,{' '}
                        <code className="inline-code">Δm₁₅₀ = 5.7 hr</code> (
                        <code className="inline-code">κ_rel = 98.0</code>, collapsing as{' '}
                        <code className="inline-code">O(γ_k⁻²)</code>), and the Loewner DPI{' '}
                        <code className="inline-code">I_snap ⪯ I_path</code> yields{' '}
                        <code className="inline-code">1.61×10⁹</code> vs.{' '}
                        <code className="inline-code">180</code> cells/age (~9M× blowup at 150 CAG,
                        ~17M× at 170 CAG).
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
                    <span className="drawer-title">Honest limits</span>
                  </span>
                  <span className="drawer-icon mono" aria-hidden="true">
                    {limitsOpen ? '−' : '+'}
                  </span>
                </button>
                {limitsOpen && (
                  <div className="drawer-body">
                    <ul className="limits-list">
                      <li>
                        <strong>Simulated examples only:</strong> Every chart on this page is
                        computed live from our math equations — no patient records or new clinical
                        data.
                      </li>
                      <li>
                        <strong>One-step forward jumps:</strong> The proved model tracks single-step
                        repeat growth (<code className="inline-code">k → k + 1</code>) and cell
                        death with steady rates. Repeat contractions or multi-step jumps need larger
                        models.
                      </li>
                      <li>
                        <strong>Differences between people:</strong> DNA-repair genes (like{' '}
                        <em>MSH3</em> or <em>FAN1</em>) change repeat growth rates across people.
                        Our theorems cover exact population curves; real finite studies also need
                        smooth curve fitting above ~150 repeats.
                      </li>
                      <li>
                        <strong>What Lean 4 checks:</strong> Lean 4 checks all 36 core theorems
                        (Lemmas 1–4, 6; Theorems 1–4; Corollary 3.1; 0 sorry). General-gap Lemma 5
                        and Fisher-matrix Theorem 5 are proved on paper and tested in{' '}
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
