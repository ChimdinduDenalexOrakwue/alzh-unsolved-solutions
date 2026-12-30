import { useState } from 'react';
import data from '../data/combinatoricsData.json';
import { CheckIcon, ClipboardIcon, DocIcon, GitHubIcon, OrcidIcon } from './Icons.tsx';
import { FooterSuiteNav } from './ProjectSwitcher.tsx';

type VerifyTab = 'witnesses' | 'sdp';
type CopyState = 'idle' | 'copied' | 'failed';

const VERIFY_COMMANDS: Record<VerifyTab, string> = {
  witnesses: [
    'git clone https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions.git',
    'cd alzh-unsolved-solutions',
    'python3 verify.py deletion_code dna-two-deletion-codes/witness_n8.json',
    'python3 uhs-universal-hitting-sets/verify_preprint_certificates.py all',
  ].join('\n'),
  sdp: [
    'cd alzh-unsolved-solutions/dna-two-deletion-codes',
    'curl -fsSL https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/releases/download/v0.2.0-comb-certificates/case_b_129_dual_factors.tar.gz | tar -xz',
    'OPENBLAS_NUM_THREADS=2 python3 verify_n6_le30.py --case-b-dir case_b_certs',
    'OPENBLAS_NUM_THREADS=2 python3 verify_n7_le86.py',
  ].join('\n'),
};

export function VerifyAndFooterSection() {
  const [tab, setTab] = useState<VerifyTab>('witnesses');
  const [copyState, setCopyState] = useState<CopyState>('idle');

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
    window.setTimeout(() => setCopyState('idle'), 2200);
  };

  return (
    <>
      <section id="verify" className="band-section">
        <div className="container">
          <div className="verify-grid">
            <div className="verify-col">
              <div className="section-head verify-head">
                <h2 className="section-title">Verify</h2>
                <a
                  href={data.metadata.releaseUrl}
                  target="_blank"
                  rel="noreferrer"
                  className="release-pill mono"
                >
                  v0.2.0 ↗
                </a>
              </div>

              <div className="console-box">
                <div className="console-tabs-bar">
                  <div className="console-tabs" role="tablist" aria-label="Verification commands">
                    <button
                      type="button"
                      role="tab"
                      aria-selected={tab === 'witnesses'}
                      className={`console-tab${tab === 'witnesses' ? ' active' : ''}`}
                      onClick={() => {
                        setTab('witnesses');
                        setCopyState('idle');
                      }}
                    >
                      Witnesses
                    </button>
                    <button
                      type="button"
                      role="tab"
                      aria-selected={tab === 'sdp'}
                      className={`console-tab${tab === 'sdp' ? ' active' : ''}`}
                      onClick={() => {
                        setTab('sdp');
                        setCopyState('idle');
                      }}
                    >
                      SDP Proofs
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

            <div className="notes-col">
              <details className="notes-drawer">
                <summary className="notes-summary">Notes</summary>
                <div className="notes-body">
                  <ul className="notes-list">
                    <li>
                      <strong>Shrinking the search graph without losing accuracy:</strong> All-same-letter
                      strands (like <code className="inline-code">AAAAAA</code>) always fit cleanly, and
                      redundant strands whose deletion sets sit inside another strand’s can be dropped
                      safely. That shrinks the exact problem to <code className="inline-code">3,216</code>{' '}
                      core strands at length 6 and <code className="inline-code">15,084</code> at length 7.
                    </li>
                    <li>
                      <strong>Floating-point rounding safety bounds:</strong> Every one of the 134 matrix
                      upper-bound proofs is re-checked in 64-bit Cholesky arithmetic with a{' '}
                      <code className="inline-code">10⁻⁸</code> safety cushion that stays 56× to 5,574×
                      larger than worst-case rounding error. All 129 Case-B proofs also pass an unshifted
                      direct-factor check.
                    </li>
                    <li>
                      <strong>Exact universal hitting set proofs:</strong> Tighter integer-program constraints
                      sharpen standard cycle bounds by <code className="inline-code">2(w−1)/w</code>. All 10
                      exact answers are proved directly without symmetry assumptions, and all 26 lower-bound
                      proofs use exact Python fractions (zero rounding error) backed by independent HiGHS
                      solver checks.
                    </li>
                    <li>
                      <strong>What stays open:</strong> Exact values inside remaining gaps such as{' '}
                      <code className="inline-code">D₄(6,2) ∈ [28, 30]</code>,{' '}
                      <code className="inline-code">D₄(7,2) ∈ [64, 86]</code>, and{' '}
                      <code className="inline-code">(2,8,20) ∈ [37, 41]</code> remain open math problems.
                    </li>
                  </ul>
                </div>
              </details>
            </div>
          </div>
        </div>
      </section>

      <footer className="site-footer">
        <div className="container">
          <FooterSuiteNav currentId="combinatorics" />
          <div className="footer-ants-row">
            <a
              href={data.metadata.conceptDoiUrl}
              target="_blank"
              rel="noreferrer"
              className="footer-icon-link"
            >
              <DocIcon color="currentColor" />
              <span>Paper</span>
            </a>
            <span className="footer-vrule" aria-hidden="true" />
            <a
              href={data.metadata.repoUrl}
              target="_blank"
              rel="noreferrer"
              className="footer-icon-link"
            >
              <GitHubIcon />
              <span>GitHub</span>
            </a>
            <span className="footer-vrule" aria-hidden="true" />
            <a
              href={data.metadata.orcidUrl}
              target="_blank"
              rel="noreferrer"
              className="footer-icon-link"
              title={`ORCID ${data.metadata.orcid} — ${data.metadata.author}`}
            >
              <OrcidIcon />
              <span>ORCID</span>
            </a>
          </div>
        </div>
      </footer>
    </>
  );
}
