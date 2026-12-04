import { useMemo, useState } from 'react';
import { getHandsakerModel } from '../engine/models.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

function formatSci(val: number): string {
  if (!Number.isFinite(val)) return '∞';
  if (val < 100) return val.toFixed(1);
  const exp = Math.floor(Math.log10(val));
  const mant = val / Math.pow(10, exp);
  const supMap: Record<string, string> = {
    '0': '⁰',
    '1': '¹',
    '2': '²',
    '3': '³',
    '4': '⁴',
    '5': '⁵',
    '6': '⁶',
    '7': '⁷',
    '8': '⁸',
    '9': '⁹',
    '-': '⁻',
  };
  const sup = String(exp)
    .split('')
    .map((ch) => supMap[ch] ?? ch)
    .join('');
  return `${mant.toFixed(2)} × 10${sup}`;
}

function formatDuration(years: number): string {
  if (years >= 1) return `${years.toFixed(2)} yr`;
  const days = years * 365.25;
  if (days >= 2) return `${days.toFixed(1)} days`;
  const hours = days * 24;
  return `${hours.toFixed(1)} hours`;
}

const QUICK_CAGS = [43, 80, 120, 150, 160, 170] as const;

export function ConditioningCliffSection() {
  const [selectedCag, setSelectedCag] = useState<number>(150);
  const model = useMemo(() => getHandsakerModel(), []);

  // Plot range 43..170 CAG (exact calibrated k0 = 42 MSN model)
  const plotPoints = useMemo(() => model.points.slice(1, 170 - 42 + 1), [model]);
  const pt = model.points[selectedCag - model.k0] ?? model.points[150 - 42];

  // Left SVG: Residence-Time Cliff (log10 years vs CAG 43..170)
  const wL = 540;
  const hL = 256;
  const padL = 54;
  const padR = 16;
  const padT = 22;
  const padB = 42;
  const pW = wL - padL - padR;
  const pH = hL - padT - padB;

  const minCag = 43;
  const maxCag = 170;
  const logMin = -4; // 10^-4 yr (~0.9 hr)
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

  const dmPath = useMemo(
    () => buildPath((i) => plotPoints[i].dmYr),
    [plotPoints]
  );
  const tauPath = useMemo(
    () => buildPath((i) => plotPoints[i].tauYr),
    [plotPoints]
  );
  const constPath = useMemo(
    () => buildPath((i) => plotPoints[i].dmConstYr),
    [plotPoints]
  );

  // Right SVG: Loewner DPI Log10 Neuron Count Comparison (10^1 .. 10^11)
  const wR = 540;
  const hR = 256;
  const rPadL = 148;
  const rPadR = 20;
  const rPadT = 26;
  const rPadB = 42;
  const rPlotW = wR - rPadL - rPadR;
  const rPlotH = hR - rPadT - rPadB;

  const logNMin = 1; // 10^1
  const logNMax = 11; // 10^11
  const xLogN = (n: number) => {
    const lv = Math.max(logNMin, Math.min(logNMax, Math.log10(Math.max(n, 10))));
    return rPadL + ((lv - logNMin) / (logNMax - logNMin)) * rPlotW;
  };

  const bars = [
    {
      label: 'Longitudinal Path (γ)',
      sub: 'Live single-cell tracking',
      val: pt.mPathGam,
      color: '#16735B',
      y: rPadT + 14,
    },
    {
      label: 'Longitudinal Death (μ)',
      sub: 'Path bound for death rate',
      val: pt.mPathMu,
      color: '#2457C5',
      y: rPadT + 68,
    },
    {
      label: 'Autopsy Snapshot (γ)',
      sub: 'Single-repeat autopsy fit',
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
            <p className="eyebrow mono">THEOREMS 4 &amp; 5 · STATISTICAL SAMPLE WALL</p>
            <div className="heading-with-tip">
              <h2 className="section-title">
                The 5.7-hour cliff and the 10-million-fold sample wall
              </h2>
              <InfoTooltip
                ariaLabel="Why does sample complexity blow up by 10 million times at 150 CAG?"
                title="Loewner Data Processing Inequality (I_snap ⪯ I_path)"
                content="Once repeats accelerate near 150 CAG, neurons flash through each length in ~23 days. A 15-year gap between donors shifts that stay by just 5.7 hours (O(γ_k⁻²)). That tiny signal inflates single-repeat autopsy variance by ~9×10⁶–1.7×10⁷× over longitudinal path tracking."
              />
            </div>
            <p className="section-intro">
              Two donor ages solve the math, but biology builds a speed wall. Above 150 repeats,
              cells race past each repeat length so fast that single-repeat autopsy counts need
              billions of neurons unless you pool nearby lengths or fit smooth curves.
            </p>
          </div>
          <span className="sim-pill mono">
            Calibrated Handsaker-2025 MSN model (k₀ = 42 · ages 45 &amp; 60 yr · simulated)
          </span>
        </div>

        <div className="workbench-plate">
          {/* Interactive CAG Repeat Scrubber */}
          <div className="control-bar">
            <div className="dial-group">
              <div className="dial-header">
                <span className="dial-label-wrap">
                  <label htmlFor="cag-scrubber" className="control-label">
                    Inspect CAG Repeat Length (<span className="mono">43 → 170 CAG</span>)
                  </label>
                  <InfoTooltip
                    ariaLabel="About the calibrated striatal MSN curve"
                    title="Handsaker-2025 Calibration"
                    content="Calibrated to a 55-year mean transit from 42 to 150 CAG with threshold cell death turning on near 150 CAG. Surviving fractions match realistic tissue loss: 76.9% at 45 yr and 26.2% at 60 yr."
                  />
                </span>
                <span className="dial-readout mono">
                  k = {selectedCag} CAG · λ = {pt.lam.toFixed(2)} yr⁻¹ · μ = {pt.mu.toFixed(3)} yr⁻¹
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

            <div className="quick-cag-pills" role="group" aria-label="Jump to key CAG lengths">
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

          {/* Live 4-Cell Tabular Readout Bar */}
          <div className="kpi-ledger">
            <div className="kpi-cell">
              <span className="kpi-label">
                Mean stay τ<sub>k</sub> = 1/(λ+μ)
              </span>
              <span className="kpi-val mono">{formatDuration(pt.tauYr)}</span>
              <span className="kpi-sub">Time spent at {selectedCag} CAG</span>
            </div>
            <div className="kpi-cell kpi-cell-highlight">
              <span className="kpi-label">
                Timing gap Δm<sub>k</sub> (45→60y)
              </span>
              <span className="kpi-val mono">{formatDuration(pt.dmYr)}</span>
              <span className="kpi-sub">Collapses as O(γ<sub>k</sub>⁻²)</span>
            </div>
            <div className="kpi-cell">
              <span className="kpi-label">Longitudinal path bound</span>
              <span className="kpi-val mono kpi-pine">{formatSci(pt.mPathGam)}</span>
              <span className="kpi-sub">Neurons/age for 10% error</span>
            </div>
            <div className="kpi-cell">
              <span className="kpi-label">Autopsy snapshot cost</span>
              <span className="kpi-val mono kpi-verm">{formatSci(pt.mLocalGam)}</span>
              <span className="kpi-sub">
                {formatSci(pt.inflationRatio)}× vs. path bound
              </span>
            </div>
          </div>

          {/* Dual Live Charts */}
          <div className="dual-chart-grid">
            {/* LEFT: O(gamma^-2) Residence-Time Cliff */}
            <div className="chart-panel">
              <div className="chart-panel-head">
                <div>
                  <span className="panel-kicker mono">
                    01 · RESIDENCE-TIME CLIFF (THEOREM 4)
                  </span>
                  <h3 className="panel-title">Timing sensitivity plunges as O(γ_k⁻²)</h3>
                </div>
                <span className="delta-badge mono shifted">
                  κ_rel = {pt.relCond.toFixed(1)}
                </span>
              </div>

              <svg
                viewBox={`0 0 ${wL} ${hL}`}
                className="chart-svg"
                role="img"
                aria-label="Log-scale chart showing the residence-time sensitivity gap collapsing from 2.4 years at 43 CAG down to 5.7 hours at 150 CAG"
              >
                {/* Toxicity threshold zone >= 150 CAG */}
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
                  150 CAG threshold →
                </text>

                {/* Log Y ticks: 10 yr, 1 yr, 36 days (0.1), 3.6 days (0.01), 8.8 hr (0.001), 53 min (1e-4) */}
                {[
                  { yr: 10, label: '10 yr' },
                  { yr: 1, label: '1 yr' },
                  { yr: 0.1, label: '36 d' },
                  { yr: 0.01, label: '3.6 d' },
                  { yr: 0.001, label: '8.8 hr' },
                  { yr: 0.0001, label: '0.9 hr' },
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

                {/* Constant-rate benchmark */}
                <path
                  d={constPath}
                  fill="none"
                  stroke="#9AA3B0"
                  strokeWidth="1.4"
                  strokeDasharray="4 3"
                />
                {/* Mean holding time tau_k */}
                <path
                  d={tauPath}
                  fill="none"
                  stroke="#16735B"
                  strokeWidth="1.7"
                  opacity="0.85"
                />
                {/* Exact timing gap Delta m_k */}
                <path
                  d={dmPath}
                  fill="none"
                  stroke="#C84B31"
                  strokeWidth="2.5"
                />

                {/* Active Scrubber Hairline & Marker */}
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

                {/* X ticks */}
                {[43, 60, 80, 100, 120, 150, 170].map((c) => (
                  <text
                    key={c}
                    x={xCag(c)}
                    y={hL - 21}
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
                  y={hL - 7}
                  textAnchor="middle"
                  fill="#5F6877"
                  fontSize="9"
                  fontFamily="IBM Plex Sans, sans-serif"
                >
                  CAG repeat length (k) · log₁₀ time scale
                </text>
              </svg>

              <div className="chart-legend">
                <span className="legend-item">
                  <span className="swatch swatch-verm-solid" /> Timing gap Δm_k
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-pine-solid" /> Mean stay τ_k = 1/(λ+μ)
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-muted-dash" /> Flat-rate benchmark
                </span>
              </div>
            </div>

            {/* RIGHT: Loewner DPI Information Collapse Log Bars */}
            <div className="chart-panel">
              <div className="chart-panel-head">
                <div>
                  <span className="panel-kicker mono">
                    02 · LOEWNER DPI: I_snap ⪯ I_path (THEOREM 5)
                  </span>
                  <h3 className="panel-title">
                    Neurons needed per age at {selectedCag} CAG (10% error)
                  </h3>
                </div>
                <span className="delta-badge mono shifted">
                  {formatSci(pt.inflationRatio)}× gap
                </span>
              </div>

              <svg
                viewBox={`0 0 ${wR} ${hR}`}
                className="chart-svg"
                role="img"
                aria-label={`Horizontal log-scale bar chart at ${selectedCag} CAG comparing longitudinal path bound against local autopsy snapshot sample complexity`}
              >
                {/* Modern snRNA-seq practical band (10^4 to 10^5 neurons/age) */}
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
                  fontSize="8.3"
                  fontWeight="600"
                  fontFamily="JetBrains Mono, monospace"
                >
                  snRNA-seq (10⁴–10⁵)
                </text>

                {/* Vertical log10 ticks */}
                {[
                  { exp: 1, sup: '10¹' },
                  { exp: 3, sup: '10³' },
                  { exp: 5, sup: '10⁵' },
                  { exp: 7, sup: '10⁷' },
                  { exp: 9, sup: '10⁹' },
                  { exp: 11, sup: '10¹¹' },
                ].map(({ exp, sup }) => {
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
                        y={hR - 21}
                        textAnchor="middle"
                        fill="#47505E"
                        fontSize="9.2"
                        fontFamily="JetBrains Mono, monospace"
                      >
                        {sup}
                      </text>
                    </g>
                  );
                })}

                {/* Horizontal Bars */}
                {bars.map((bar) => {
                  const bx = xLogN(bar.val);
                  const bw = Math.max(6, bx - rPadL);
                  const labelInside = bx > wR - 95;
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
                        fontSize="8.6"
                        fontFamily="IBM Plex Sans, sans-serif"
                      >
                        {bar.sub}
                      </text>
                      {/* Track */}
                      <rect
                        x={rPadL}
                        y={bar.y + 4}
                        width={rPlotW}
                        height="24"
                        rx="2"
                        fill="#F4F1EA"
                        stroke="#E2DFD7"
                      />
                      {/* Active bar */}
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
                        fontSize="9.6"
                        fontWeight="600"
                        fontFamily="JetBrains Mono, monospace"
                      >
                        {formatSci(bar.val)}
                      </text>
                    </g>
                  );
                })}

                <text
                  x={rPadL + rPlotW / 2}
                  y={hR - 7}
                  textAnchor="middle"
                  fill="#5F6877"
                  fontSize="9"
                  fontFamily="IBM Plex Sans, sans-serif"
                >
                  Required neurons per donor age (log₁₀ scale)
                </text>
              </svg>

              <div className="chart-legend">
                <span className="legend-item">
                  <strong>Takeaway:</strong> Pool 10–20 CAG bins or fit smooth curves above 150 CAG.
                </span>
              </div>
            </div>
          </div>
        </div>
      </div>
    </section>
  );
}
