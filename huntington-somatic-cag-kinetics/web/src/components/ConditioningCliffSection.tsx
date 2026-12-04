import { useMemo, useState } from 'react';
import { getHandsakerModel } from '../engine/models.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

function formatPlainCells(val: number): string {
  if (!Number.isFinite(val)) return '∞';
  if (val >= 1e9) return `${(val / 1e9).toFixed(2)} billion`;
  if (val >= 1e6) return `${(val / 1e6).toFixed(1)} million`;
  if (val >= 1e3) return Math.round(val).toLocaleString('en-US');
  return String(Math.round(val));
}

function formatMultiplier(ratio: number): string {
  if (!Number.isFinite(ratio)) return '∞';
  if (ratio >= 2e6) return `~${Math.round(ratio / 1e6)} million×`;
  if (ratio >= 1e6) return `~${(ratio / 1e6).toFixed(1)} million×`;
  if (ratio >= 1e4) return `~${Math.round(ratio / 1e3)}k×`;
  if (ratio >= 1e3) return `~${(ratio / 1e3).toFixed(1)}k×`;
  return `${ratio.toFixed(1)}×`;
}

function formatDuration(years: number): string {
  if (years >= 1) return `${years.toFixed(1)} yr`;
  const days = years * 365.25;
  if (days >= 2) return `${days.toFixed(1)} days`;
  const hours = days * 24;
  return `${hours.toFixed(1)} hours`;
}

const QUICK_CAGS = [43, 80, 120, 150, 160, 170] as const;

export function ConditioningCliffSection() {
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

  // Right SVG: Plain Visual Comparison Bar (log10 cells/age from 10^1 to 10^11)
  const wR = 540;
  const hR = 250;
  const rPadL = 148;
  const rPadR = 20;
  const rPadT = 26;
  const rPadB = 40;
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
      label: 'Tracking live cells',
      sub: 'Watching cell speed over time',
      val: pt.mPathGam,
      color: '#16735B',
      y: rPadT + 14,
    },
    {
      label: 'Live cell death rate',
      sub: 'Watching cells die over time',
      val: pt.mPathMu,
      color: '#2457C5',
      y: rPadT + 68,
    },
    {
      label: 'Autopsy snapshots',
      sub: 'Single-length count at 2 ages',
      val: pt.mLocalGam,
      color: '#C84B31',
      y: rPadT + 122,
    },
  ];

  const practicalX1 = xLogN(1e4);
  const practicalX2 = xLogN(1e5);

  return (
    <section id="residence-cliff" className="band-section band-tinted">
      <div className="container">
        <div className="section-head-row">
          <div className="section-head-copy">
            <h2 className="section-title">Why late-stage repeats vanish too fast to measure</h2>
            <p className="section-intro">
              Once a DNA repeat grows past 150 copies, brain cells rush past each length in just
              days. That tiny age signal makes single-repeat autopsy counts millions of times harder
              — so smooth curves are required above ~150 repeats.
            </p>
          </div>
          <span className="sim-pill mono">
            Simulated brain-cell model · no patient data
          </span>
        </div>

        <div className="workbench-plate">
          {/* Plain DNA Repeat Length Scrubber */}
          <div className="control-bar">
            <div className="dial-group">
              <div className="dial-header">
                <span className="dial-label-wrap">
                  <label htmlFor="cag-scrubber" className="control-label">
                    DNA repeat length: <span className="mono">{selectedCag} repeats</span>
                  </label>
                  <InfoTooltip
                    ariaLabel="Technical details for the 150-repeat speed cliff"
                    title="Calibrated Brain-Cell Model (Theorems 4 & 5)"
                    content={`Calibrated to the Handsaker-2025 striatal MSN model (k₀ = 42, ages 45 & 60 yr, 76.9% and 26.2% surviving cells). At k = ${selectedCag} CAG: λ = ${pt.lam.toFixed(2)} yr⁻¹, μ = ${pt.mu.toFixed(3)} yr⁻¹, relative condition number κ_rel = ${pt.relCond.toFixed(1)}, and timing gap Δm_k collapses as O(γ_k⁻²).`}
                  />
                </span>
                <span className="dial-readout mono">
                  {formatMultiplier(pt.inflationRatio)} harder via autopsy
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
              <div className="slider-endpoints">
                <span>43 repeats (slow early stage)</span>
                <span>170 repeats (fast late stage)</span>
              </div>
            </div>

            <div className="quick-cag-pills" role="group" aria-label="Jump to repeat lengths">
              {QUICK_CAGS.map((k) => (
                <button
                  key={k}
                  type="button"
                  className={`cag-pill mono${selectedCag === k ? ' active' : ''}${k === 150 ? ' cliff-pill' : ''}`}
                  onClick={() => setSelectedCag(k)}
                >
                  {k === 150 ? '150 · Cliff' : `${k}`}
                </button>
              ))}
            </div>
          </div>

          {/* Live 4-Cell Plain-English Readout Bar */}
          <div className="kpi-ledger">
            <div className="kpi-cell">
              <span className="kpi-label">Average stay at {selectedCag} repeats</span>
              <span className="kpi-val mono">{formatDuration(pt.tauYr)}</span>
              <span className="kpi-sub">Before growing or dying</span>
            </div>
            <div className="kpi-cell kpi-cell-highlight">
              <span className="kpi-label">Timing gap (Age 45 vs. 60)</span>
              <span className="kpi-val mono">{formatDuration(pt.dmYr)}</span>
              <span className="kpi-sub">Age signal left in autopsy</span>
            </div>
            <div className="kpi-cell">
              <span className="kpi-label">Tracking live cells</span>
              <span className="kpi-val mono kpi-pine">
                {formatPlainCells(pt.mPathGam)} cells/age
              </span>
              <span className="kpi-sub">Needed for 10% accuracy</span>
            </div>
            <div className="kpi-cell">
              <span className="kpi-label">Autopsy snapshots</span>
              <span className="kpi-val mono kpi-verm">
                {formatPlainCells(pt.mLocalGam)} cells/age
              </span>
              <span className="kpi-sub">
                {formatMultiplier(pt.inflationRatio)} harder than live tracking
              </span>
            </div>
          </div>

          {/* Dual Live Charts */}
          <div className="dual-chart-grid">
            {/* LEFT: Speed Cliff */}
            <div className="chart-panel">
              <div className="chart-panel-head">
                <h3 className="panel-title">1. Cells flash through long repeats</h3>
                <span className="delta-badge mono shifted">
                  {formatDuration(pt.dmYr)} gap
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
                  fontFamily="IBM Plex Sans, sans-serif"
                >
                  150+ repeats →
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
                  DNA repeat length (log time scale)
                </text>
              </svg>

              <div className="chart-legend">
                <span className="legend-item">
                  <span className="swatch swatch-verm-solid" /> Timing gap (Age 45 vs. 60)
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-pine-solid" /> Average stay time
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-muted-dash" /> Steady-speed baseline
                </span>
              </div>
            </div>

            {/* RIGHT: Visual Cell-Count Comparison Bar */}
            <div className="chart-panel">
              <div className="chart-panel-head">
                <h3 className="panel-title">
                  2. Cells needed per age at {selectedCag} repeats
                </h3>
                <InfoTooltip
                  align="right"
                  ariaLabel="Math details on why autopsy counts blow up (Theorem 5)"
                  title="Information Loss Law (Theorem 5 · Loewner DPI)"
                  content="By the Loewner Data Processing Inequality (I_snap ⪯ I_path), static autopsy snapshots can never carry more statistical information than tracking live cell paths. At 150 repeats, a single-length autopsy needs 1.61 billion cells/age vs. 180 cells/age for live tracking (~9 million× harder; ~17 million× at 170 repeats)."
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
                  Typical lab (10k–100k)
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
                        y={bar.y + 13}
                        textAnchor="end"
                        fill="#14181F"
                        fontSize="10.2"
                        fontWeight="600"
                        fontFamily="IBM Plex Sans, sans-serif"
                      >
                        {bar.label}
                      </text>
                      <text
                        x={rPadL - 10}
                        y={bar.y + 26}
                        textAnchor="end"
                        fill="#5F6877"
                        fontSize="8.5"
                        fontFamily="IBM Plex Sans, sans-serif"
                      >
                        {bar.sub}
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
                  Cells needed per donor age (log scale)
                </text>
              </svg>

              <div className="chart-legend">
                <span className="legend-note">
                  <strong>Why smooth models are required:</strong> Above ~150 repeats, studies must
                  group nearby lengths or fit smooth curves (~9 million× harder at 150, up to ~17
                  million× at 170).
                </span>
              </div>
            </div>
          </div>
        </div>
      </div>
    </section>
  );
}
