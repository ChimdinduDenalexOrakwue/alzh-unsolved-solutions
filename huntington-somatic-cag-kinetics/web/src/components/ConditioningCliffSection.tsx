import { useMemo, useState } from 'react';
import { getHandsakerModel } from '../engine/models.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

function formatPlainCells(val: number): string {
  if (!Number.isFinite(val)) return '∞';
  if (val >= 1e9) return `${(val / 1e9).toFixed(2)}B`;
  if (val >= 1e6) return `${(val / 1e6).toFixed(1)}M`;
  if (val >= 1e3) return Math.round(val).toLocaleString('en-US');
  return String(Math.round(val));
}

function formatMultiplier(ratio: number): string {
  if (!Number.isFinite(ratio)) return '∞';
  if (ratio >= 2e6) return `~${Math.round(ratio / 1e6)}M×`;
  if (ratio >= 1e6) return `~${(ratio / 1e6).toFixed(1)}M×`;
  if (ratio >= 1e4) return `~${Math.round(ratio / 1e3)}k×`;
  if (ratio >= 1e3) return `~${(ratio / 1e3).toFixed(1)}k×`;
  return `${ratio.toFixed(1)}×`;
}

function formatDuration(years: number): string {
  if (years >= 1) return `${years.toFixed(1)} yr`;
  const days = years * 365.25;
  if (days >= 2) return `${days.toFixed(1)} d`;
  const hours = days * 24;
  return `${hours.toFixed(1)} hr`;
}

const QUICK_CAGS = [43, 80, 120, 150, 160, 170] as const;

export function ConditioningCliffSection({ embedded = false }: { embedded?: boolean }) {
  const [selectedCag, setSelectedCag] = useState<number>(150);
  const model = useMemo(() => getHandsakerModel(), []);

  // Plot range 43..170 repeats (calibrated k0 = 42 brain-cell model)
  const plotPoints = useMemo(() => model.points.slice(1, 170 - 42 + 1), [model]);
  const pt = model.points[selectedCag - model.k0] ?? model.points[150 - 42];

  // Left SVG: Residence-Time Cliff (log10 years vs repeat length 43..170)
  const wL = 540;
  const hL = 250;
  const padL = 52;
  const padR = 16;
  const padT = 22;
  const padB = 40;
  const pW = wL - padL - padR;
  const pH = hL - padT - padB;

  const minCag = 43;
  const maxCag = 170;
  const logMin = -4; // ~0.9 hr
  const logMax = 1.5; // ~31 yr

  const xCag = (c: number) => padL + ((c - minCag) / (maxCag - minCag)) * pW;
  const yLog = (yr: number) => {
    const lv = Math.max(logMin, Math.min(logMax, Math.log10(Math.max(yr, 1e-6))));
    return padT + pH * (1 - (lv - logMin) / (logMax - logMin));
  };

  const buildPath = (getter: (idx: number) => number) =>
    plotPoints
      .map(
        (p, idx) =>
          `${idx === 0 ? 'M' : 'L'}${xCag(p.cag).toFixed(1)},${yLog(getter(idx)).toFixed(1)}`
      )
      .join(' ');

  const dmPath = useMemo(() => buildPath((i) => plotPoints[i].dmYr), [plotPoints]);
  const tauPath = useMemo(() => buildPath((i) => plotPoints[i].tauYr), [plotPoints]);
  const constPath = useMemo(() => buildPath((i) => plotPoints[i].dmConstYr), [plotPoints]);

  // Right SVG: Cell-Count Comparison Bar (log10 cells/age from 10^1 to 10^11)
  const wR = 540;
  const hR = 236;
  const rPadL = 96;
  const rPadR = 20;
  const rPadT = 26;
  const rPadB = 38;
  const rPlotW = wR - rPadL - rPadR;
  const rPlotH = hR - rPadT - rPadB;

  const logNMin = 1;
  const logNMax = 11;
  const xLogN = (n: number) => {
    const lv = Math.max(logNMin, Math.min(logNMax, Math.log10(Math.max(n, 10))));
    return rPadL + ((lv - logNMin) / (logNMax - logNMin)) * rPlotW;
  };

  const bars = [
    {
      label: 'Live growth',
      val: pt.mPathGam,
      color: '#16735B',
      y: rPadT + 14,
    },
    {
      label: 'Live death',
      val: pt.mPathMu,
      color: '#2457C5',
      y: rPadT + 66,
    },
    {
      label: 'Autopsy',
      val: pt.mLocalGam,
      color: '#C84B31',
      y: rPadT + 118,
    },
  ];

  const practicalX1 = xLogN(1e4);
  const practicalX2 = xLogN(1e5);

  const plate = (
    <div className="workbench-plate">
          {/* DNA Repeat Length Scrubber */}
          <div className="control-bar">
            <div className="dial-group">
              <div className="dial-header">
                <span className="dial-label-wrap">
                  <label htmlFor="cag-scrubber" className="control-label">
                    Repeat length: <span className="mono">{selectedCag}</span>
                  </label>
                  <InfoTooltip
                    ariaLabel="Details on the calibrated 150-repeat speed cliff"
                    title="Calibrated Brain-Cell Model (Theorems 4 & 5)"
                    content={`Calibrated to the 2025 Handsaker study of human striatal brain cells (starting at 42 repeats, with 76.9% of cells alive at age 45 and 26.2% alive at age 60). At ${selectedCag} repeats, cells grow at ${pt.lam.toFixed(2)} copies/year and die at ${pt.mu.toFixed(3)}/year—causing the age timing signal to collapse fast (sensitivity factor ${pt.relCond.toFixed(1)}).`}
                  />
                </span>
                <span className="dial-readout mono">
                  {formatMultiplier(pt.inflationRatio)}
                </span>
              </div>
              <input
                id="cag-scrubber"
                type="range"
                className="tactile-slider"
                min={43}
                max={170}
                step={1}
                value={selectedCag}
                onChange={(e) => setSelectedCag(parseInt(e.target.value, 10))}
              />
            </div>

            <div className="quick-cag-pills" role="group" aria-label="Jump to repeat lengths">
              {QUICK_CAGS.map((k) => (
                <button
                  key={k}
                  type="button"
                  className={`cag-pill mono${selectedCag === k ? ' active' : ''}${k === 150 ? ' cliff-pill' : ''}`}
                  onClick={() => setSelectedCag(k)}
                >
                  {k}
                </button>
              ))}
            </div>
          </div>

          {/* Live 4-Cell Readout Bar */}
          <div className="kpi-ledger">
            <div className="kpi-cell">
              <span className="kpi-label">
                Stay time{' '}
                <InfoTooltip
                  ariaLabel="What stay time means"
                  content="Average time a brain cell stays at this exact repeat length before growing another copy or dying."
                />
              </span>
              <span className="kpi-val mono">{formatDuration(pt.tauYr)}</span>
            </div>
            <div className="kpi-cell kpi-cell-highlight">
              <span className="kpi-label">
                Age gap{' '}
                <InfoTooltip
                  ariaLabel="What age gap means"
                  content="How much longer a cell stays at this repeat length in an age-60 snapshot compared with age 45. When this gap shrinks to hours, static autopsies lose timing information."
                />
              </span>
              <span className="kpi-val mono">{formatDuration(pt.dmYr)}</span>
            </div>
            <div className="kpi-cell">
              <span className="kpi-label">
                Live cells{' '}
                <InfoTooltip
                  ariaLabel="Cells needed with live tracking"
                  content="Brain cells needed per age if scientists could watch live cells evolve over time (only 180 cells per age at 150 repeats)."
                />
              </span>
              <span className="kpi-val mono kpi-pine">
                {formatPlainCells(pt.mPathGam)}
              </span>
            </div>
            <div className="kpi-cell">
              <span className="kpi-label">
                Autopsy cells{' '}
                <InfoTooltip
                  align="right"
                  ariaLabel="Cells needed from static autopsies"
                  content="Brain cells needed per age to pin down this single repeat length from static autopsy snapshots alone (1.61 billion cells per age at 150 repeats)."
                />
              </span>
              <span className="kpi-val mono kpi-verm">
                {formatPlainCells(pt.mLocalGam)}
              </span>
            </div>
          </div>

          {/* Dual Live Charts */}
          <div className="dual-chart-grid">
            {/* LEFT: Speed Cliff */}
            <div className="chart-panel">
              <div className="chart-panel-head">
                <h3 className="panel-title">Stay &amp; age gap</h3>
                <span className="delta-badge mono shifted">
                  {formatDuration(pt.dmYr)}
                </span>
              </div>

              <svg
                viewBox={`0 0 ${wL} ${hL}`}
                className="chart-svg"
                role="img"
                aria-label="Chart showing cell stay time and age timing gap dropping from years at 43 repeats to 5.7 hours at 150 repeats"
              >
                {/* Fast cliff zone >= 150 repeats */}
                <rect
                  x={xCag(150)}
                  y={padT}
                  width={xCag(170) - xCag(150)}
                  height={pH}
                  fill="#FAF0ED"
                />
                <line
                  x1={xCag(150)}
                  x2={xCag(150)}
                  y1={padT}
                  y2={padT + pH}
                  stroke="#C84B31"
                  strokeWidth="1"
                  strokeDasharray="3 3"
                />
                <text
                  x={xCag(150) - 5}
                  y={padT + 12}
                  textAnchor="end"
                  fill="#A63923"
                  fontSize="8.5"
                  fontWeight="600"
                  fontFamily="JetBrains Mono, monospace"
                >
                  150+ →
                </text>

                {[
                  { yr: 10, label: '10 yr' },
                  { yr: 1, label: '1 yr' },
                  { yr: 0.1, label: '36 d' },
                  { yr: 0.01, label: '3.6 d' },
                  { yr: 0.001, label: '9 hr' },
                  { yr: 0.0001, label: '1 hr' },
                ].map((tick) => {
                  const y = yLog(tick.yr);
                  return (
                    <g key={tick.label}>
                      <line
                        x1={padL}
                        x2={wL - padR}
                        y1={y}
                        y2={y}
                        stroke="#ECEAE2"
                        strokeWidth="0.9"
                      />
                      <text
                        x={padL - 7}
                        y={y + 3}
                        textAnchor="end"
                        fill="#5F6877"
                        fontSize="8.8"
                        fontFamily="JetBrains Mono, monospace"
                      >
                        {tick.label}
                      </text>
                    </g>
                  );
                })}

                <path
                  d={constPath}
                  fill="none"
                  stroke="#9AA3B0"
                  strokeWidth="1.4"
                  strokeDasharray="4 3"
                />
                <path
                  d={tauPath}
                  fill="none"
                  stroke="#16735B"
                  strokeWidth="1.8"
                  opacity="0.88"
                />
                <path
                  d={dmPath}
                  fill="none"
                  stroke="#C84B31"
                  strokeWidth="2.5"
                />

                <line
                  x1={xCag(selectedCag)}
                  x2={xCag(selectedCag)}
                  y1={padT}
                  y2={padT + pH}
                  stroke="#14181F"
                  strokeWidth="1.1"
                />
                <circle
                  cx={xCag(selectedCag)}
                  cy={yLog(pt.tauYr)}
                  r="3.8"
                  fill="#16735B"
                  stroke="#FFFFFF"
                  strokeWidth="1.2"
                />
                <circle
                  cx={xCag(selectedCag)}
                  cy={yLog(pt.dmYr)}
                  r="4.5"
                  fill="#C84B31"
                  stroke="#FFFFFF"
                  strokeWidth="1.4"
                />

                {[43, 60, 80, 100, 120, 150, 170].map((c) => (
                  <text
                    key={c}
                    x={xCag(c)}
                    y={hL - 20}
                    textAnchor="middle"
                    fill={c === 150 ? '#A63923' : '#47505E'}
                    fontSize="9.2"
                    fontWeight={c === 150 ? '700' : '400'}
                    fontFamily="JetBrains Mono, monospace"
                  >
                    {c}
                  </text>
                ))}
                <text
                  x={padL + pW / 2}
                  y={hL - 6}
                  textAnchor="middle"
                  fill="#5F6877"
                  fontSize="9"
                  fontFamily="IBM Plex Sans, sans-serif"
                >
                  Repeats
                </text>
              </svg>

              <div className="chart-legend">
                <span className="legend-item">
                  <span className="swatch swatch-verm-solid" /> Age gap
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-pine-solid" /> Stay time
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-muted-dash" /> Steady speed
                </span>
              </div>
            </div>

            {/* RIGHT: Cell-Count Comparison Bar */}
            <div className="chart-panel">
              <div className="chart-panel-head">
                <h3 className="panel-title">
                  Cells needed ({selectedCag} CAG)
                </h3>
                <InfoTooltip
                  align="right"
                  ariaLabel="Why autopsy cell counts explode past 150 repeats"
                  title="Information Loss Law (Theorem 5)"
                  content="A fundamental information law (the Data Processing Inequality) proves static autopsies can never beat watching live cells evolve. At 150 repeats, a single-length autopsy needs 1.61 billion cells per age versus 180 for live tracking (~9 million× harder, rising to ~17 million× at 170 repeats), so real studies must fit smooth curves across nearby repeat lengths."
                />
              </div>

              <svg
                viewBox={`0 0 ${wR} ${hR}`}
                className="chart-svg"
                role="img"
                aria-label={`Bar chart at ${selectedCag} repeats comparing live cell tracking against autopsy snapshot cell count requirements`}
              >
                {/* Typical lab sample size band (10k - 100k cells) */}
                <rect
                  x={practicalX1}
                  y={rPadT}
                  width={practicalX2 - practicalX1}
                  height={rPlotH}
                  fill="#EBF6F2"
                />
                <text
                  x={(practicalX1 + practicalX2) / 2}
                  y={rPadT - 7}
                  textAnchor="middle"
                  fill="#16735B"
                  fontSize="8.4"
                  fontWeight="600"
                  fontFamily="IBM Plex Sans, sans-serif"
                >
                  Typical lab
                </text>

                {[
                  { exp: 1, label: '10' },
                  { exp: 3, label: '1k' },
                  { exp: 5, label: '100k' },
                  { exp: 7, label: '10M' },
                  { exp: 9, label: '1B' },
                  { exp: 11, label: '100B' },
                ].map(({ exp, label }) => {
                  const x = xLogN(Math.pow(10, exp));
                  return (
                    <g key={exp}>
                      <line
                        x1={x}
                        x2={x}
                        y1={rPadT}
                        y2={rPadT + rPlotH}
                        stroke="#ECEAE2"
                        strokeWidth="0.9"
                      />
                      <text
                        x={x}
                        y={hR - 20}
                        textAnchor="middle"
                        fill="#47505E"
                        fontSize="9.2"
                        fontFamily="JetBrains Mono, monospace"
                      >
                        {label}
                      </text>
                    </g>
                  );
                })}

                {bars.map((bar) => {
                  const bx = xLogN(bar.val);
                  const bw = Math.max(6, bx - rPadL);
                  const labelInside = bx > wR - 115;
                  return (
                    <g key={bar.label}>
                      <text
                        x={rPadL - 10}
                        y={bar.y + 19}
                        textAnchor="end"
                        fill="#14181F"
                        fontSize="10.2"
                        fontWeight="600"
                        fontFamily="IBM Plex Sans, sans-serif"
                      >
                        {bar.label}
                      </text>
                      <rect
                        x={rPadL}
                        y={bar.y + 4}
                        width={rPlotW}
                        height="24"
                        rx="2"
                        fill="#F4F1EA"
                        stroke="#E2DFD7"
                      />
                      <rect
                        x={rPadL}
                        y={bar.y + 4}
                        width={bw}
                        height="24"
                        rx="2"
                        fill={bar.color}
                      />
                      <text
                        x={labelInside ? bx - 7 : bx + 7}
                        y={bar.y + 19.5}
                        textAnchor={labelInside ? 'end' : 'start'}
                        fill={labelInside ? '#FFFFFF' : '#14181F'}
                        fontSize="9.4"
                        fontWeight="600"
                        fontFamily="JetBrains Mono, monospace"
                      >
                        {formatPlainCells(bar.val)}
                      </text>
                    </g>
                  );
                })}

                <text
                  x={rPadL + rPlotW / 2}
                  y={hR - 6}
                  textAnchor="middle"
                  fill="#5F6877"
                  fontSize="9"
                  fontFamily="IBM Plex Sans, sans-serif"
                >
                  Cells needed (log scale)
                </text>
              </svg>
            </div>
          </div>
        </div>
  );

  if (embedded) return plate;

  return (
    <section id="residence-cliff" className="band-section band-tinted">
      <div className="container">
        <div className="section-head-row">
          <div className="section-head-copy">
            <h2 className="section-title section-title-with-tip">
              High-repeat speed cliff{' '}
              <InfoTooltip
                ariaLabel="Why autopsy sampling explodes past 150 repeats"
                title="Why 150+ repeats break single-length autopsies"
                content="Once a brain cell's CAG repeat passes about 150 copies, growth speeds up so fast that a cell stays at any single length for only days. The timing gap between age 45 and age 60 shrinks to just 5.7 hours, so measuring one repeat length from static autopsies takes ~1.61 billion cells per age versus 180 cells with live cell tracking."
              />
            </h2>
          </div>
        </div>
        {plate}
      </div>
    </section>
  );
}
