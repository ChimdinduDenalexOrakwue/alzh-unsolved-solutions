import { useState } from 'react';
import data from '../data/combinatoricsData.json';
import { InfoTooltip } from './InfoTooltip.tsx';

interface DnaFrontierSectionProps {
  onLoadCodebookPair: (n: number, a: string, b: string) => void;
}

const Y_TICKS = [10, 30, 100, 300, 1000];
const Y_MIN = 8;
const Y_MAX = 1600;

const PLAIN_BOUND_CLAUSE: Record<number, string> = {
  5: 'where the exact maximum is known (12)',
  6: 'with the upper limit proven by 133 checked matrix proofs',
  7: 'with the upper limit proven by a 10-block symmetry matrix proof',
  8: 'with the upper limit bounded by linear programming',
  9: 'with the upper limit bounded by linear programming',
  10: 'with the upper limit still open',
};

function yToSvg(val: number, plotTop: number, plotH: number): number {
  const logMin = Math.log10(Y_MIN);
  const logMax = Math.log10(Y_MAX);
  const frac = (Math.log10(val) - logMin) / (logMax - logMin);
  return plotTop + plotH * (1 - frac);
}

export function DnaFrontierSection({ onLoadCodebookPair }: DnaFrontierSectionProps) {
  const [selectedN, setSelectedN] = useState<number>(6);
  const rows = data.dnaFrontier;
  const activeRow = rows.find((r) => r.n === selectedN) ?? rows[1];

  const width = 560;
  const height = 286;
  const padL = 52;
  const padR = 24;
  const padT = 22;
  const padB = 38;
  const plotW = width - padL - padR;
  const plotH = height - padT - padB;

  const xOf = (n: number) => padL + ((n - 5) / 5) * plotW;

  const lbPoints = rows.map((r) => `${xOf(r.n)},${yToSvg(r.newLb, padT, plotH)}`).join(' ');
  const lpRows = rows.filter((r) => r.lpUb !== null);
  const lpPoints = lpRows.map((r) => `${xOf(r.n)},${yToSvg(r.lpUb!, padT, plotH)}`).join(' ');
  const ubRows = rows.filter((r) => r.certifiedUb !== null);

  // Shaded feasible interval polygon for n = 5..9
  const bandPoly = [
    ...ubRows.map((r) => `${xOf(r.n)},${yToSvg(r.certifiedUb!, padT, plotH)}`),
    ...[...ubRows].reverse().map((r) => `${xOf(r.n)},${yToSvg(r.newLb, padT, plotH)}`),
  ].join(' ');

  const pairMap = data.codebookPairsByN as Record<
    string,
    { strandA: string; strandB: string; hammingDistance: number }
  >;

  return (
    <section id="dna-frontier" className="band-section">
      <div className="container">
        <div className="section-head">
          <div className="section-title-wrap">
            <h2 className="section-title">DNA Code Bounds</h2>
            <InfoTooltip
              ariaLabel="Core graph reduction details"
              title="DNA Capacity Bounds (n = 5 to 10)"
              content={`Green circles show the largest verified DNA codebooks we built (lower limits), and blue squares show proven ceilings (upper limits). At length n = ${activeRow.n}, trimming all-same-letter and redundant strands leaves ${activeRow.coreVertices.toLocaleString()} core words (${activeRow.redundancy.toFixed(2)} redundancy bits), ${PLAIN_BOUND_CLAUSE[activeRow.n] ?? 'with the upper limit under active study'}.`}
            />
          </div>
          <span className="section-meta mono">n = 5..10</span>
        </div>

        <div className="frontier-grid">
          {/* SVG Bounds Chart */}
          <div className="panel chart-panel">
            <div className="chart-legend" aria-label="Chart legend">
              <span className="legend-item">
                <span className="legend-dot dot-pine" />
                Code (LB)
              </span>
              <span className="legend-item">
                <span className="legend-square sq-cobalt" />
                Proof (UB)
              </span>
              <span className="legend-item">
                <span className="legend-dash" />
                LP
              </span>
            </div>

            <svg
              viewBox={`0 0 ${width} ${height}`}
              className="frontier-svg"
              role="img"
              aria-label="Log-scale plot of DNA two-deletion lower and upper bounds from n=5 to n=10"
            >
              {/* Horizontal grid lines */}
              {Y_TICKS.map((tick) => {
                const y = yToSvg(tick, padT, plotH);
                return (
                  <g key={tick}>
                    <line
                      x1={padL}
                      y1={y}
                      x2={width - padR}
                      y2={y}
                      stroke="#ECE9E0"
                      strokeWidth="1"
                    />
                    <text
                      x={padL - 8}
                      y={y + 4}
                      textAnchor="end"
                      className="axis-mono"
                      fill="#5C6573"
                    >
                      {tick.toLocaleString()}
                    </text>
                  </g>
                );
              })}

              {/* Vertical guide for selected n */}
              <line
                x1={xOf(selectedN)}
                y1={padT}
                x2={xOf(selectedN)}
                y2={height - padB}
                stroke="#C5C1B5"
                strokeWidth="1"
                strokeDasharray="3 3"
              />

              {/* Feasible interval band */}
              <polygon points={bandPoly} fill="#2457C5" fillOpacity="0.08" />

              {/* Unrestricted LP dashed line */}
              <polyline
                points={lpPoints}
                fill="none"
                stroke="#2457C5"
                strokeOpacity="0.45"
                strokeWidth="1.5"
                strokeDasharray="4 3"
              />

              {/* Certified UB polyline */}
              <polyline
                points={ubRows.map((r) => `${xOf(r.n)},${yToSvg(r.certifiedUb!, padT, plotH)}`).join(' ')}
                fill="none"
                stroke="#2457C5"
                strokeWidth="2"
              />

              {/* Constructive LB polyline */}
              <polyline points={lbPoints} fill="none" stroke="#16735B" strokeWidth="2.2" />

              {/* Data points */}
              {rows.map((r) => {
                const x = xOf(r.n);
                const yLb = yToSvg(r.newLb, padT, plotH);
                const isSel = r.n === selectedN;
                const yUb = r.certifiedUb !== null ? yToSvg(r.certifiedUb, padT, plotH) : null;
                return (
                  <g
                    key={r.n}
                    className="svg-point-group"
                    onClick={() => setSelectedN(r.n)}
                    role="button"
                    tabIndex={0}
                    aria-label={`Select length n=${r.n}`}
                    onKeyDown={(e) => {
                      if (e.key === 'Enter' || e.key === ' ') {
                        e.preventDefault();
                        setSelectedN(r.n);
                      }
                    }}
                  >
                    {/* Invisible wider hit column */}
                    <rect
                      x={x - 24}
                      y={padT}
                      width="48"
                      height={plotH}
                      fill="transparent"
                    />
                    {yUb !== null && r.certifiedUb !== r.newLb && (
                      <>
                        <rect
                          x={x - (isSel ? 5 : 4)}
                          y={yUb - (isSel ? 5 : 4)}
                          width={isSel ? 10 : 8}
                          height={isSel ? 10 : 8}
                          fill={r.isSdpTightened ? '#2457C5' : '#FFFFFF'}
                          stroke="#2457C5"
                          strokeWidth="2"
                        />
                        <text
                          x={x}
                          y={yUb - 10}
                          textAnchor="middle"
                          className="point-val-mono"
                          fill="#2457C5"
                        >
                          ≤{r.certifiedUb}
                        </text>
                      </>
                    )}

                    <circle
                      cx={x}
                      cy={yLb}
                      r={isSel ? 5.5 : 4.2}
                      fill={r.isRecord ? '#16735B' : '#FFFFFF'}
                      stroke="#16735B"
                      strokeWidth="2.2"
                    />
                    <text
                      x={r.n === 5 ? x + 10 : x}
                      y={r.n === 5 ? yLb - 8 : yLb + 16}
                      textAnchor={r.n === 5 ? 'start' : 'middle'}
                      className="point-val-mono"
                      fill="#16735B"
                    >
                      {r.n === 5 ? '=12' : r.newLb.toLocaleString()}
                    </text>

                    <text
                      x={x}
                      y={height - 12}
                      textAnchor="middle"
                      className={isSel ? 'axis-mono axis-active' : 'axis-mono'}
                      fill={isSel ? '#14181F' : '#5C6573'}
                    >
                      n={r.n}
                    </text>
                  </g>
                );
              })}
            </svg>

            <div className="selected-readout mono">
              <span>
                <strong>n = {activeRow.n}</strong> · |V<sub>core</sub>| ={' '}
                {activeRow.coreVertices.toLocaleString()}
              </span>
              <span>
                LB = {activeRow.newLb.toLocaleString()} · UB ={' '}
                {activeRow.certifiedUb !== null
                  ? activeRow.n === 5
                    ? '= 12'
                    : `≤ ${activeRow.certifiedUb}`
                  : 'open'}
              </span>
              <span>{activeRow.ubMethod}</span>
            </div>
          </div>

          {/* Interactive Table */}
          <div className="panel table-panel">
            <div className="table-scroll">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>n</th>
                    <th className="num">Core |V|</th>
                    <th className="num">Code LB</th>
                    <th className="num">Red.</th>
                    <th className="num">LP UB</th>
                    <th className="num">Certified UB</th>
                    <th>Status</th>
                  </tr>
                </thead>
                <tbody>
                  {rows.map((row) => {
                    const isSel = row.n === selectedN;
                    const pair = pairMap[String(row.n)];
                    return (
                      <tr
                        key={row.n}
                        className={isSel ? 'row-selected' : undefined}
                        onClick={() => setSelectedN(row.n)}
                      >
                        <td className="mono">
                          <strong>{row.n}</strong>
                        </td>
                        <td className="num mono">{row.coreVertices.toLocaleString()}</td>
                        <td className="num mono">
                          <span className={row.isRecord ? 'val-pine' : undefined}>
                            {row.newLb.toLocaleString()}
                          </span>
                        </td>
                        <td className="num mono">{row.redundancy.toFixed(4)}</td>
                        <td className="num mono">
                          {row.lpUb !== null ? row.lpUb.toFixed(2) : '—'}
                          {row.orbitLpUb !== null && (
                            <>
                              {' '}
                              <InfoTooltip
                                ariaLabel="n=9 LP details"
                                title="General vs. Symmetric Ceiling (n = 9)"
                                content="A linear-program ceiling across all possible 9-letter codebooks gives 775.44, proving no codebook can exceed 775 strands. Restricting to symmetry-invariant codebooks tightens that ceiling to 765.15."
                                align="right"
                              />
                            </>
                          )}
                        </td>
                        <td className="num mono">
                          {row.certifiedUb !== null ? (
                            <span className={row.isSdpTightened ? 'val-cobalt' : undefined}>
                              {row.n === 5 ? '= 12' : `≤ ${row.certifiedUb}`}
                            </span>
                          ) : (
                            '—'
                          )}
                        </td>
                        <td className="status-cell">
                          <span
                            className={`tag${
                              row.isSdpTightened
                                ? ' tag-cobalt'
                                : row.isRecord
                                  ? ' tag-pine'
                                  : ''
                            }`}
                          >
                            {row.status}
                          </span>
                          {pair && (
                            <button
                              type="button"
                              className="mini-link-btn"
                              onClick={(e) => {
                                e.stopPropagation();
                                onLoadCodebookPair(row.n, pair.strandA, pair.strandB);
                              }}
                            >
                              Test pair
                            </button>
                          )}
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          </div>
        </div>
      </div>
    </section>
  );
}
