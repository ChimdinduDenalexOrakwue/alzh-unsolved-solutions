import { useState } from 'react';
import data from '../data/combinatoricsData.json';
import { InfoTooltip } from './InfoTooltip.tsx';

type LedgerTab = 'sdp' | 'uhs';
type UhsSubView = 'exact' | 'farkas' | 'records';
type AlphabetFilter = 'all' | 'dna' | 'binary';

const UHS_HIGHLIGHT_BARS = [
  {
    tuple: '(2,7,3)',
    myk: 20,
    baseLp: 44.33,
    farkas: null,
    upper: 56,
    exact: true,
  },
  {
    tuple: '(2,8,10)',
    myk: 36,
    baseLp: 38.2,
    farkas: 46,
    upper: 52,
    exact: false,
  },
  {
    tuple: '(2,9,2)',
    myk: 60,
    baseLp: 257.0,
    farkas: 285,
    upper: 286,
    exact: true,
  },
  {
    tuple: '(4,4,2)',
    myk: 70,
    baseLp: 130.0,
    farkas: 156,
    upper: 159,
    exact: true,
  },
  {
    tuple: '(4,4,3)',
    myk: 70,
    baseLp: 90.0,
    farkas: 130,
    upper: 130,
    exact: true,
  },
  {
    tuple: '(4,5,3)',
    myk: 208,
    baseLp: 346.0,
    farkas: 418,
    upper: null,
    exact: false,
  },
];

function formatSci(v: number): string {
  return v.toExponential(2);
}

export function CertificateLedgerSection() {
  const [activeTab, setActiveTab] = useState<LedgerTab>('sdp');
  const [showAllStrata, setShowAllStrata] = useState(false);
  const [uhsSubView, setUhsSubView] = useState<UhsSubView>('exact');
  const [alphaFilter, setAlphaFilter] = useState<AlphabetFilter>('all');

  const n6Rows = data.sdpLedger.n6Rows;
  const n7 = data.sdpLedger.n7Global;

  // Compact 4-band summary of all 134 SDP dual certificates
  const compactSdpBands = [
    {
      id: 'case-a',
      label: 'n=6 Case A (m = 0..3)',
      regime: '10-blk + 2,806 cuts',
      certs: 4,
      subsets: '299',
      worstUb: '30.9602',
      maxEps: '1.93e-12',
      margin: '≥ 5,178×',
    },
    {
      id: 'case-b-mid',
      label: 'n=6 Case B (m = 4..8)',
      regime: 'Residual θ′ factors',
      certs: 114,
      subsets: '3,498',
      worstUb: '30.9593',
      maxEps: '1.78e-10',
      margin: '≥ 56×',
    },
    {
      id: 'case-b-hi',
      label: 'n=6 Case B (m = 9..12)',
      regime: 'Residual θ′ factors',
      certs: 15,
      subsets: '299',
      worstUb: '30.8732',
      maxEps: '7.10e-11',
      margin: '≥ 141×',
    },
    {
      id: 'n7-global',
      label: 'n=7 Global θ′',
      regime: '10-blk S₄×C₂ (15,084 V)',
      certs: 1,
      subsets: 'All',
      worstUb: '86.6018',
      maxEps: '4.31e-11',
      margin: '232×',
    },
  ];

  // Points for Higham forward-error margin SVG (log10 of margin factor, range 10..10000)
  const marginSeries = [
    ...n6Rows.map((r) => ({
      label: `m=${r.m}`,
      factor: r.marginFactor,
      eps: r.maxEpsPd,
      kind: r.m <= 3 ? 'caseA' : 'caseB',
    })),
    {
      label: 'n=7',
      factor: n7.fwdMarginFactor,
      eps: n7.maxEpsPd,
      kind: 'n7',
    },
  ];

  const filteredFarkas = data.uhsFarkasDuals.filter((f) => {
    if (alphaFilter === 'dna') return f.sigma === 4;
    if (alphaFilter === 'binary') return f.sigma === 2;
    return true;
  });

  const mW = 540;
  const mH = 196;
  const mPadL = 52;
  const mPadR = 16;
  const mPadT = 20;
  const mPadB = 34;
  const mPlotW = mW - mPadL - mPadR;
  const mPlotH = mH - mPadT - mPadB;
  const logMinM = Math.log10(10);
  const logMaxM = Math.log10(10000);
  const yMargin = (val: number) =>
    mPadT + mPlotH * (1 - (Math.log10(val) - logMinM) / (logMaxM - logMinM));

  return (
    <section id="proof-ledger" className="band-section band-tinted">
      <div className="container">
        <div className="section-head">
          <div className="section-title-wrap">
            <h2 className="section-title">Certificate and UHS ledger</h2>
            <InfoTooltip
              ariaLabel="Verification scope"
              title="Independent Replay Architecture"
              content="Every SDP dual passes float64 Cholesky verification with conservative Higham forward-error roundoff envelopes at δ = 10⁻⁸. Every UHS Farkas dual is checked in exact Python Fraction arithmetic plus standalone HiGHS MILP infeasibility checks."
            />
          </div>

          <div className="tab-strip" role="tablist" aria-label="Certificate ledger view">
            <button
              type="button"
              role="tab"
              aria-selected={activeTab === 'sdp'}
              className={`tab-btn${activeTab === 'sdp' ? ' active' : ''}`}
              onClick={() => setActiveTab('sdp')}
            >
              SDP Duals &amp; Support Checks (134 + 244)
            </button>
            <button
              type="button"
              role="tab"
              aria-selected={activeTab === 'uhs'}
              className={`tab-btn${activeTab === 'uhs' ? ' active' : ''}`}
              onClick={() => setActiveTab('uhs')}
            >
              UHS Optima &amp; Farkas Duals (10 + 26)
            </button>
          </div>
        </div>

        {activeTab === 'sdp' ? (
          <div className="ledger-stack" role="tabpanel" aria-label="SDP duals and support checks">
            <div className="stat-row-4">
              <div className="mini-stat">
                <span className="mini-stat-val mono kpi-cobalt">134 / 134</span>
                <span className="mini-stat-lbl">SDP dual matrices</span>
              </div>
              <div className="mini-stat">
                <span className="mini-stat-val mono">4,096 / 4,096</span>
                <span className="mini-stat-lbl">
                  O<sub>a³b³</sub> subsets (2¹²)
                </span>
              </div>
              <div className="mini-stat">
                <span className="mini-stat-val mono kpi-pine">244 / 244</span>
                <span className="mini-stat-lbl">229 HiGHS MILPs + 15 graph</span>
              </div>
              <div className="mini-stat">
                <span className="mini-stat-val mono">56× – 5,574×</span>
                <span className="mini-stat-lbl">
                  Higham margin δ / ε<sub>PD</sub>
                </span>
              </div>
            </div>

            <div className="sdp-two-col">
              {/* Higham Forward-Error Positivity Margin Chart */}
              <div className="panel chart-panel">
                <div className="subpanel-head">
                  <h3 className="subpanel-title">
                    Higham forward-error margins (δ / ε<sub>PD</sub>)
                  </h3>
                  <InfoTooltip
                    ariaLabel="Higham forward-error margin explanation"
                    title="Proposition 1 · Exact Positivity Margin"
                    content="At shift δ = 10⁻⁸, a dual block is strictly positive definite in exact real arithmetic whenever spectral perturbation ε_PD = min(ε_∞, ε_F) < δ. Every single one of the 134 archived matrices exceeds 56× safety margin (0/134 failures)."
                  />
                </div>

                <svg
                  viewBox={`0 0 ${mW} ${mH}`}
                  className="margin-svg"
                  role="img"
                  aria-label="Log-scale bar chart of Higham positivity safety margins from 56x to 5,574x across m=0..12 and n=7"
                >
                  {[10, 100, 1000, 10000].map((tick) => {
                    const y = yMargin(tick);
                    return (
                      <g key={tick}>
                        <line
                          x1={mPadL}
                          y1={y}
                          x2={mW - mPadR}
                          y2={y}
                          stroke="#ECE9E0"
                          strokeWidth="1"
                        />
                        <text
                          x={mPadL - 6}
                          y={y + 4}
                          textAnchor="end"
                          className="axis-mono"
                          fill="#5C6573"
                        >
                          {tick >= 1000 ? `${tick / 1000}k×` : `${tick}×`}
                        </text>
                      </g>
                    );
                  })}

                  {/* Threshold 1x baseline note at bottom */}
                  <line
                    x1={mPadL}
                    y1={mH - mPadB}
                    x2={mW - mPadR}
                    y2={mH - mPadB}
                    stroke="#C5C1B5"
                    strokeWidth="1"
                  />

                  {marginSeries.map((item, idx) => {
                    const step = mPlotW / marginSeries.length;
                    const barW = Math.max(14, step - 10);
                    const x = mPadL + idx * step + (step - barW) / 2;
                    const yTop = yMargin(item.factor);
                    const barH = Math.max(2, mH - mPadB - yTop);
                    const fill =
                      item.kind === 'caseA'
                        ? '#2457C5'
                        : item.kind === 'n7'
                          ? '#16735B'
                          : '#6B9BFF';
                    return (
                      <g key={item.label}>
                        <rect
                          x={x}
                          y={yTop}
                          width={barW}
                          height={barH}
                          rx="1.5"
                          fill={fill}
                        >
                          <title>{`${item.label}: ${item.factor.toLocaleString()}× (ε_PD = ${formatSci(item.eps)})`}</title>
                        </rect>
                        <text
                          x={x + barW / 2}
                          y={mH - 14}
                          textAnchor="middle"
                          className="axis-mono-sm"
                          fill="#434C59"
                        >
                          {item.label}
                        </text>
                      </g>
                    );
                  })}
                </svg>

                <div className="chart-legend legend-compact">
                  <span className="legend-item">
                    <span className="legend-square sq-cobalt" />
                    n=6 Case A (4)
                  </span>
                  <span className="legend-item">
                    <span className="legend-square sq-sky" />
                    n=6 Case B (129)
                  </span>
                  <span className="legend-item">
                    <span className="legend-square sq-pine" />
                    n=7 Global (1)
                  </span>
                </div>
              </div>

              {/* 244 Support-Cut Checks Panel */}
              <div className="panel table-panel">
                <div className="subpanel-head">
                  <h3 className="subpanel-title">Bundled support-cut checks (244 / 244)</h3>
                  <InfoTooltip
                    ariaLabel="Support-cut verification method"
                    title="18 Bundled Preprint Certificates"
                    content="verify_preprint_certificates.py verifies 6 DNA codebooks, 10 UHS witnesses, and 2 odd-cycle Farkas duals. Every rhs = 1 cut is checked by Kahn acyclicity + longest-walk DP (15 checks); every rhs ≥ 2 cut is proved infeasible by HiGHS MILP (229 checks)."
                    align="right"
                  />
                </div>

                <div className="table-scroll">
                  <table className="data-table">
                    <thead>
                      <tr>
                        <th>Certificate</th>
                        <th className="num">Exact LB</th>
                        <th className="num">HiGHS MILP</th>
                        <th className="num">Graph DP</th>
                        <th className="num">Total</th>
                      </tr>
                    </thead>
                    <tbody>
                      {data.supportChecks.breakdown.map((row) => (
                        <tr key={row.file}>
                          <td className="mono">{row.tuple}</td>
                          <td className="num mono">
                            {row.exactRationalLb} (≥{row.exactIntLb})
                          </td>
                          <td className="num mono">{row.highsMilpChecks}</td>
                          <td className="num mono">{row.exactGraphChecks}</td>
                          <td className="num mono">
                            <strong>{row.supportTotal}</strong>
                          </td>
                        </tr>
                      ))}
                      <tr className="row-total">
                        <td>
                          <strong>Total (18 certs)</strong>
                        </td>
                        <td className="num mono">0 skipped</td>
                        <td className="num mono">
                          <strong>{data.counts.highsMilpChecks}</strong>
                        </td>
                        <td className="num mono">
                          <strong>{data.counts.exactGraphChecks}</strong>
                        </td>
                        <td className="num mono">
                          <strong className="val-pine">{data.counts.supportCutsTotal}</strong>
                        </td>
                      </tr>
                    </tbody>
                  </table>
                </div>

                <div className="n7-note mono">
                  n=7 canonical 10-block dims: 338..974 · Gershgorin 1,778× · Higham 232×
                </div>
              </div>
            </div>

            {/* SDP Dual Ledger Table (Compact by default, toggleable to all 14 strata) */}
            <div className="panel table-panel">
              <div className="subpanel-head">
                <h3 className="subpanel-title">SDP dual archive (134 certificates)</h3>
                <button
                  type="button"
                  className="pill-btn"
                  onClick={() => setShowAllStrata((v) => !v)}
                >
                  {showAllStrata ? 'Compact summary' : 'All 14 strata (m=0..12 + n=7)'}
                </button>
              </div>

              <div className="table-scroll">
                <table className="data-table">
                  <thead>
                    <tr>
                      <th>Stratum</th>
                      <th>Regime</th>
                      <th className="num">Duals</th>
                      <th className="num">Subsets</th>
                      <th className="num">Worst UB</th>
                      <th className="num">
                        Max ε<sub>PD</sub>
                      </th>
                      <th className="num">Margin</th>
                    </tr>
                  </thead>
                  <tbody>
                    {showAllStrata ? (
                      <>
                        {n6Rows.map((row) => (
                          <tr key={row.m}>
                            <td className="mono">
                              <strong>n=6, m={row.m}</strong>
                            </td>
                            <td>{row.regime}</td>
                            <td className="num mono">{row.certsCount}</td>
                            <td className="num mono">{row.subsets.toLocaleString()}</td>
                            <td className="num mono">{row.worstRigorousUb.toFixed(6)}</td>
                            <td className="num mono">{formatSci(row.maxEpsPd)}</td>
                            <td className="num mono val-cobalt">
                              {row.marginFactor.toLocaleString()}×
                            </td>
                          </tr>
                        ))}
                        <tr className="row-total">
                          <td className="mono">
                            <strong>n=7 global</strong>
                          </td>
                          <td>10-blk S₄×C₂ θ′</td>
                          <td className="num mono">1</td>
                          <td className="num mono">All</td>
                          <td className="num mono val-cobalt">{n7.rigorousUb.toFixed(6)}</td>
                          <td className="num mono">{formatSci(n7.maxEpsPd)}</td>
                          <td className="num mono val-pine">{n7.fwdMarginFactor}×</td>
                        </tr>
                      </>
                    ) : (
                      compactSdpBands.map((b) => (
                        <tr key={b.id}>
                          <td className="mono">
                            <strong>{b.label}</strong>
                          </td>
                          <td>{b.regime}</td>
                          <td className="num mono">{b.certs}</td>
                          <td className="num mono">{b.subsets}</td>
                          <td className="num mono val-cobalt">{b.worstUb}</td>
                          <td className="num mono">{b.maxEps}</td>
                          <td className="num mono val-pine">{b.margin}</td>
                        </tr>
                      ))
                    )}
                  </tbody>
                </table>
              </div>
            </div>
          </div>
        ) : (
          <div className="ledger-stack" role="tabpanel" aria-label="UHS optima and Farkas duals">
            <div className="uhs-controls-bar">
              <div className="preset-bar" role="group" aria-label="UHS ledger sub-view">
                <button
                  type="button"
                  className={`pill-btn${uhsSubView === 'exact' ? ' active' : ''}`}
                  onClick={() => setUhsSubView('exact')}
                >
                  10 Exact Optima
                </button>
                <button
                  type="button"
                  className={`pill-btn${uhsSubView === 'farkas' ? ' active' : ''}`}
                  onClick={() => setUhsSubView('farkas')}
                >
                  26 Farkas Duals
                </button>
                <button
                  type="button"
                  className={`pill-btn${uhsSubView === 'records' ? ' active' : ''}`}
                  onClick={() => setUhsSubView('records')}
                >
                  DNA Records &amp; 6 Families
                </button>
              </div>

              {uhsSubView === 'farkas' && (
                <div className="preset-bar" role="group" aria-label="Alphabet filter">
                  {(['all', 'dna', 'binary'] as AlphabetFilter[]).map((flt) => (
                    <button
                      key={flt}
                      type="button"
                      className={`pill-btn${alphaFilter === flt ? ' active' : ''}`}
                      onClick={() => setAlphaFilter(flt)}
                    >
                      {flt === 'all' ? 'All 26' : flt === 'dna' ? 'DNA (σ=4)' : 'Binary (σ=2)'}
                    </button>
                  ))}
                </div>
              )}
            </div>

            {/* Landmark LP vs Farkas vs Exact/UB SVG Comparison */}
            <div className="panel chart-panel">
              <div className="subpanel-head">
                <h3 className="subpanel-title">Cycle+Walk LP vs. Farkas duals &amp; exact optima</h3>
                <InfoTooltip
                  ariaLabel="Cycle+Walk LP baseline details"
                  title="Closing LP Integrality Gaps"
                  content="Bars show excess above Mykkeltveit M(σ,k). Standard Cycle+Walk LP yields 44.33 on (2,7,3) (exact 56) and 346.00 on (4,5,3) (Farkas 100091/240 ≥ 418; cert header stores 10-round capped 296)."
                  align="right"
                />
              </div>

              <svg
                viewBox="0 0 720 184"
                className="uhs-svg"
                role="img"
                aria-label="Comparison of Cycle+Walk LP, Farkas rational duals, and exact UHS sizes across six instances"
              >
                {UHS_HIGHLIGHT_BARS.map((item, idx) => {
                  const y = 16 + idx * 27;
                  const maxVal = Math.max(item.upper ?? 0, item.farkas ?? 0, item.baseLp);
                  const excessMax = Math.max(1, maxVal - item.myk);
                  const barMaxW = 390;
                  const x0 = 112;
                  const lpW = ((item.baseLp - item.myk) / excessMax) * barMaxW;
                  const farkasW =
                    item.farkas !== null ? ((item.farkas - item.myk) / excessMax) * barMaxW : null;
                  const ubW =
                    item.upper !== null ? ((item.upper - item.myk) / excessMax) * barMaxW : null;

                  return (
                    <g key={item.tuple}>
                      <text x="100" y={y + 12} textAnchor="end" className="axis-mono" fill="#14181F">
                        {item.tuple}
                      </text>
                      {/* Full track up to UB or Farkas */}
                      <rect
                        x={x0}
                        y={y + 2}
                        width={ubW ?? farkasW ?? lpW}
                        height="13"
                        rx="1.5"
                        fill="#EBF6F2"
                        stroke="#C0E2D5"
                        strokeWidth="1"
                      />
                      {farkasW !== null && (
                        <rect
                          x={x0}
                          y={y + 2}
                          width={Math.max(3, farkasW)}
                          height="13"
                          rx="1.5"
                          fill="#2457C5"
                          fillOpacity="0.82"
                        />
                      )}
                      <rect
                        x={x0}
                        y={y + 4}
                        width={Math.max(3, lpW)}
                        height="9"
                        rx="1"
                        fill="#C84B31"
                        fillOpacity="0.85"
                      />
                      <text
                        x={x0 + barMaxW + 12}
                        y={y + 12}
                        className="axis-mono-sm"
                        fill="#434C59"
                      >
                        {`LP ${item.baseLp.toFixed(item.baseLp % 1 === 0 ? 0 : 2)}`}
                        {item.farkas !== null ? ` · Dual ≥${item.farkas}` : ''}
                        {item.upper !== null ? ` · ${item.exact ? '=' : '≤'}${item.upper}` : ''}
                      </text>
                    </g>
                  );
                })}
              </svg>

              <div className="chart-legend legend-compact">
                <span className="legend-item">
                  <span className="legend-square sq-vermilion" />
                  Cycle+Walk Base LP
                </span>
                <span className="legend-item">
                  <span className="legend-square sq-cobalt" />
                  Rational Farkas Dual
                </span>
                <span className="legend-item">
                  <span className="legend-square sq-pine-tint" />
                  Exact |U*| / Best UB
                </span>
              </div>
            </div>

            {uhsSubView === 'exact' && (
              <div className="panel table-panel">
                <div className="table-scroll">
                  <table className="data-table">
                    <thead>
                      <tr>
                        <th>(σ, k, w)</th>
                        <th className="num">|V|</th>
                        <th className="num">Myk M</th>
                        <th className="num">Base LP</th>
                        <th className="num">Farkas LB</th>
                        <th className="num">Exact |U*|</th>
                        <th className="num">Density</th>
                        <th>Method</th>
                      </tr>
                    </thead>
                    <tbody>
                      {data.uhsExactOptima.map((row) => (
                        <tr key={row.tuple}>
                          <td className="mono">
                            <strong>{row.tuple}</strong>
                          </td>
                          <td className="num mono">{row.vertices}</td>
                          <td className="num mono">{row.mykkeltveit}</td>
                          <td className="num mono">{row.baseLp.toFixed(2)}</td>
                          <td className="num mono">
                            {row.farkasRational
                              ? `${row.farkasRational} (≥${row.farkasInt})`
                              : '—'}
                          </td>
                          <td className="num mono val-pine">
                            <strong>{row.exactOpt}</strong>
                          </td>
                          <td className="num mono">{row.density.toFixed(4)}</td>
                          <td>
                            <span className={`tag${row.zeroGap ? ' tag-pine' : ''}`}>
                              {row.method}
                            </span>
                          </td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              </div>
            )}

            {uhsSubView === 'farkas' && (
              <div className="panel table-panel">
                <div className="table-scroll">
                  <table className="data-table">
                    <thead>
                      <tr>
                        <th>(σ, k, w)</th>
                        <th className="num">Myk M</th>
                        <th className="num">Cycle+Walk LP</th>
                        <th className="num">Exact ℚ Dual</th>
                        <th className="num">⌈Dual⌉</th>
                        <th className="num">Support</th>
                        <th className="num">Best UB</th>
                      </tr>
                    </thead>
                    <tbody>
                      {filteredFarkas.map((row) => (
                        <tr key={row.tuple}>
                          <td className="mono">
                            <strong>{row.tuple}</strong>
                          </td>
                          <td className="num mono">{row.mykkeltveit}</td>
                          <td className="num mono">
                            {row.baseLp.toFixed(2)}
                            {row.certHeaderLp !== null && (
                              <InfoTooltip
                                ariaLabel="(4,5,3) LP note"
                                title="(4,5,3) Full Cycle+Walk LP"
                                content={`Full Cycle+Walk Base LP is 346.00 (beaten by +72 by Farkas 100091/240 ≥ 418). The legacy 10-round capped separation LP stored in cert_4_5_3.json header is ${row.certHeaderLp.toFixed(2)}.`}
                                align="right"
                              />
                            )}
                          </td>
                          <td className="num mono">{row.exactRationalLb}</td>
                          <td className="num mono val-cobalt">
                            <strong>≥ {row.exactIntLb}</strong>
                          </td>
                          <td className="num mono">{row.supportSize}</td>
                          <td className="num mono">
                            {row.bestKnownUb !== null ? row.bestKnownUb : '—'}
                          </td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              </div>
            )}

            {uhsSubView === 'records' && (
              <div className="sdp-two-col">
                <div className="panel table-panel">
                  <div className="subpanel-head">
                    <h3 className="subpanel-title">DNA UHS records (−65 vs. SA · −118 vs. DOCKS)</h3>
                  </div>
                  <div className="table-scroll">
                    <table className="data-table">
                      <thead>
                        <tr>
                          <th>(σ,k,w)</th>
                          <th className="num">DOCKS</th>
                          <th className="num">Prior SA</th>
                          <th className="num">Our |U|</th>
                          <th className="num">Δ</th>
                        </tr>
                      </thead>
                      <tbody>
                        {data.uhsDnaRecords.map((row) => (
                          <tr key={row.tuple}>
                            <td className="mono">
                              <strong>{row.tuple}</strong>
                            </td>
                            <td className="num mono">{row.docks.toLocaleString()}</td>
                            <td className="num mono">
                              {row.priorSa !== null ? row.priorSa.toLocaleString() : '—'}
                            </td>
                            <td className="num mono val-pine">
                              <strong>{row.ourSize.toLocaleString()}</strong>
                            </td>
                            <td className="num mono val-pine">
                              {row.deltaVsSa !== null ? row.deltaVsSa : `${row.deltaVsDocks}*`}
                            </td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                </div>

                <div className="panel table-panel">
                  <div className="subpanel-head">
                    <h3 className="subpanel-title">6 infinite Mykkeltveit families</h3>
                  </div>
                  <div className="table-scroll">
                    <table className="data-table">
                      <thead>
                        <tr>
                          <th>Graph</th>
                          <th className="num">|V|</th>
                          <th className="num">Myk M</th>
                          <th className="num">
                            L<sub>opt</sub>
                          </th>
                          <th>Exact range</th>
                        </tr>
                      </thead>
                      <tbody>
                        {data.uhsInfiniteFamilies.map((row) => (
                          <tr key={row.graph}>
                            <td className="mono">
                              <strong>{row.graph}</strong>
                            </td>
                            <td className="num mono">{row.vertices.toLocaleString()}</td>
                            <td className="num mono">{row.mykkeltveit.toLocaleString()}</td>
                            <td className="num mono">
                              {row.lOpt} ({row.deltaL})
                            </td>
                            <td className="mono val-pine">∀ w ≥ {row.wThreshold}</td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                </div>
              </div>
            )}
          </div>
        )}
      </div>
    </section>
  );
}
