import { useState } from 'react';
import data from '../data/combinatoricsData.json';
import { CheckIcon, ClipboardIcon, DocIcon, GitHubIcon, GridIcon } from './Icons.tsx';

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
                <h2 className="section-title">Verify locally</h2>
                <a
                  href={data.metadata.releaseUrl}
                  target="_blank"
                  rel="noreferrer"
                  className="release-pill mono"
                >
                  Release {data.metadata.releaseTag} ↗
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
                      verify.py &amp; 244 cuts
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
                      134 SDP duals (n=6, 7)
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
                <summary className="notes-summary">Technical notes &amp; scope</summary>
                <div className="notes-body">
                  <ul className="notes-list">
                    <li>
                      <strong>Core reduction:</strong> Monochromatic words and strict 2-deletion
                      ball dominance preserve <code className="inline-code">D₄(n,2) = 4 + α(G_n^core)</code>{' '}
                      (<code className="inline-code">3,216</code> vertices at n=6;{' '}
                      <code className="inline-code">15,084</code> at n=7).
                    </li>
                    <li>
                      <strong>Higham forward-error envelopes:</strong> All 134 SDP duals pass{' '}
                      <code className="inline-code">float64</code> Cholesky checks at{' '}
                      <code className="inline-code">δ = 10⁻⁸</code> bounding{' '}
                      <code className="inline-code">|L Lᵀ − (S − δI)|</code> with{' '}
                      <code className="inline-code">|L||L|ᵀ</code> matmul and shift roundoff; all
                      129 Case-B factors also pass zero-shift Gram replay (<code className="inline-code">F Fᵀ ⪰ 0</code>).
                    </li>
                    <li>
                      <strong>UHS formulations:</strong> Single-sided DAG-potential MILP tightens
                      cycle LP bounds by exact factor <code className="inline-code">2(w−1)/w</code>;
                      all 10 exact non-Mykkeltveit optima are verified without symmetry breaking;
                      26 rational Farkas duals use exact <code className="inline-code">Fraction</code>{' '}
                      arithmetic plus standalone HiGHS infeasibility checks.
                    </li>
                    <li>
                      <strong>Open gaps:</strong> Remaining intervals such as{' '}
                      <code className="inline-code">D₄(6,2) ∈ [28, 30]</code>,{' '}
                      <code className="inline-code">D₄(7,2) ∈ [64, 86]</code>, and{' '}
                      <code className="inline-code">(2,8,20) ∈ [37, 41]</code> stay open.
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
          <div className="footer-row">
            <div className="footer-author">
              <strong>{data.metadata.author}</strong>
              <span className="footer-dot" aria-hidden="true">
                ·
              </span>
              <a
                href={data.metadata.orcidUrl}
                target="_blank"
                rel="noreferrer"
                className="footer-inline-link mono"
              >
                ORCID {data.metadata.orcid}
              </a>
              <span className="footer-dot" aria-hidden="true">
                ·
              </span>
              <span>
                {data.metadata.codeLicense} / {data.metadata.paperLicense}
              </span>
            </div>

            <div className="footer-links">
              <a
                href={data.metadata.conceptDoiUrl}
                target="_blank"
                rel="noreferrer"
                className="footer-icon-link mono"
              >
                <DocIcon color="currentColor" />
                <span>DOI {data.metadata.conceptDoi}</span>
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
                href={data.metadata.researchHubUrl}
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
