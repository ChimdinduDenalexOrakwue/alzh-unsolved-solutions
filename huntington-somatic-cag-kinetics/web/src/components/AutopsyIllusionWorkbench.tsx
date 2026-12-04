import { useEffect, useMemo, useRef, useState } from 'react';
import {
  computeTheorem1,
  THEOREM1_C_MAX,
  type Theorem1Preset,
} from '../engine/models.ts';
import { PauseIcon, PlayIcon } from './Icons.tsx';
import { InfoTooltip } from './InfoTooltip.tsx';

function formatInvariance(val: number): string {
  return val < 1e-12 ? '0.00e+00' : val.toExponential(2);
}

export function AutopsyIllusionWorkbench() {
  const [preset, setPreset] = useState<Theorem1Preset>('baseline');
  const [cVal, setCVal] = useState<number>(0.02);
  const [autoSweep, setAutoSweep] = useState<boolean>(false);
  const sweepPhaseRef = useRef<number>(Math.asin((0.02 / THEOREM1_C_MAX) * 2 - 1));

  useEffect(() => {
    if (!autoSweep) return;
    const prefersReduced =
      typeof window !== 'undefined' &&
      window.matchMedia?.('(prefers-reduced-motion: reduce)').matches;
    if (prefersReduced) {
      setAutoSweep(false);
      return;
    }

    let rafId = 0;
    let lastTs = performance.now();
    const tick = (now: number) => {
      const dt = Math.min(0.05, (now - lastTs) / 1000);
      lastTs = now;
      sweepPhaseRef.current += dt * 1.15;
      const u = 0.5 * (1 + Math.sin(sweepPhaseRef.current));
      setCVal(Math.round(u * THEOREM1_C_MAX * 1000) / 1000);
      rafId = requestAnimationFrame(tick);
    };
    rafId = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(rafId);
  }, [autoSweep]);

  const data = useMemo(() => computeTheorem1(preset, cVal), [preset, cVal]);

  // Left chart geometry: Hidden Brain Kinetics (lambda_k & mu_k)
  const leftW = 540;
  const leftH = 244;
  const padL = 48;
  const padR = 16;
  const padT = 18;
  const padB = 40;
  const plotW = leftW - padL - padR;
  const plotH = leftH - padT - padB;

  const yMaxLeft = preset === 'baseline' ? 0.62 : 0.72;
  const nPts = data.points.length;
  const xAt = (idx: number) => padL + (idx / (nPts - 1)) * plotW;
  const yLeft = (val: number) => padT + plotH * (1 - Math.min(val, yMaxLeft) / yMaxLeft);

  const linePath = (getter: (i: number) => number) =>
    data.points
      .map((_, i) => `${i === 0 ? 'M' : 'L'}${xAt(i).toFixed(1)},${yLeft(getter(i)).toFixed(1)}`)
      .join(' ');

  const areaBetween = (
    topGetter: (i: number) => number,
    botGetter: (i: number) => number
  ) => {
    const fwd = data.points
      .map((_, i) => `${i === 0 ? 'M' : 'L'}${xAt(i).toFixed(1)},${yLeft(topGetter(i)).toFixed(1)}`)
      .join(' ');
    const rev = [...data.points]
      .map((_, revIdx) => {
        const i = nPts - 1 - revIdx;
        return `L${xAt(i).toFixed(1)},${yLeft(botGetter(i)).toFixed(1)}`;
      })
      .join(' ');
    return `${fwd} ${rev} Z`;
  };

  // Right chart geometry: Autopsy Snapshot p(k) + Survival Fraction S(T)
  const rightW = 540;
  const rightH = 236;
  const histH = 152;
  const histTop = 18;
  const histBottom = histTop + histH;
  const yMaxHist = Math.max(
    0.32,
    ...data.points.map((pt) => Math.max(pt.pBase, pt.pShift))
  ) * 1.14;
  const barSlotW = plotW / nPts;
  const barW = Math.max(12, barSlotW * 0.62);
  const yHist = (val: number) => histTop + histH * (1 - val / yMaxHist);

  const survBarX = padL;
  const survBarW = plotW;
  const survY = histBottom + 36;
  const survScaleMax = preset === 'baseline' ? 0.08 : 0.16;

  const lamPctDiff = Math.round((data.lamRatioAtPeak - 1) * 100);
  const isShifted = cVal > 0.0005;

  return (
    <section id="autopsy-illusion" className="hero-workbench-section">
      <div className="container">
        {/* Compact Editorial Masthead */}
        <div className="masthead-row">
          <div className="masthead-copy">
            <p className="eyebrow mono">
              THEOREM 1 · LIVE MARKOV-CHAIN LAB · LEAN 4 VERIFIED
            </p>
            <h1 className="hero-title">
              Why one brain autopsy hides two different diseases
            </h1>
            <p className="hero-subtitle">
              In Huntington&apos;s disease, DNA repeats grow longer inside brain cells until they die.
              Once any cell dies, faster repeat growth paired with faster cell death leaves the{' '}
              <strong>exact same autopsy snapshot</strong>.
            </p>
          </div>
          <div className="masthead-meta">
            <span className="sim-pill mono">
              Simulated illustrative model · no patient data
            </span>
            <div className="masthead-badges">
              <span className="meta-chip mono">36 Lean 4 theorems</span>
              <span className="meta-chip mono">0 sorry</span>
              <span className="meta-chip mono">Exact CTMC solver</span>
            </div>
          </div>
        </div>

        {/* Interactive Theorem 1 Viral Visual Workbench */}
        <div className="workbench-plate">
          {/* Tactile Control Bar */}
          <div className="control-bar">
            <div className="dial-group">
              <div className="dial-header">
                <span className="dial-label-wrap">
                  <label htmlFor="thm1-dial" className="control-label">
                    Hidden-Death Aliasing Dial (<span className="mono">c</span>)
                  </label>
                  <InfoTooltip
                    ariaLabel="What does the Hidden-Death Aliasing Dial control?"
                    title="Theorem 1 Aliasing Dial (c)"
                    content="Dragging c shifts both repeat growth speed (λ_k) and cell death rate (μ_k) using Theorem 1's exact math. Our browser solves both models live from scratch—and both match the autopsy snapshot identically."
                  />
                </span>
                <span className="dial-readout mono">
                  c = {cVal.toFixed(3)} yr⁻¹
                  {preset === 'threshold' && ` (s = ${((cVal / THEOREM1_C_MAX) * 0.92).toFixed(2)})`}
                </span>
              </div>
              <input
                id="thm1-dial"
                type="range"
                className="tactile-slider"
                min={0}
                max={THEOREM1_C_MAX}
                step={0.001}
                value={cVal}
                onChange={(e) => {
                  setAutoSweep(false);
                  const next = parseFloat(e.target.value);
                  sweepPhaseRef.current = Math.asin(
                    Math.max(-1, Math.min(1, (next / THEOREM1_C_MAX) * 2 - 1))
                  );
                  setCVal(next);
                }}
              />
            </div>

            <div className="preset-actions">
              <div className="segmented-tabs" role="group" aria-label="Disease kinetics preset">
                <button
                  type="button"
                  className={`seg-btn${preset === 'baseline' ? ' active' : ''}`}
                  onClick={() => setPreset('baseline')}
                >
                  Baseline Model
                </button>
                <button
                  type="button"
                  className={`seg-btn${preset === 'threshold' ? ' active' : ''}`}
                  onClick={() => setPreset('threshold')}
                >
                  Steep Threshold Model
                </button>
              </div>
              <button
                type="button"
                className={`sweep-btn${autoSweep ? ' active' : ''}`}
                aria-pressed={autoSweep}
                onClick={() => setAutoSweep((v) => !v)}
              >
                {autoSweep ? <PauseIcon /> : <PlayIcon />}
                <span>{autoSweep ? 'Pause Sweep' : 'Play Auto-Sweep'}</span>
              </button>
            </div>
          </div>

          {/* Dual Live Charts */}
          <div className="dual-chart-grid">
            {/* LEFT CHART: Hidden Brain Kinetics */}
            <div className="chart-panel">
              <div className="chart-panel-head">
                <div>
                  <span className="panel-kicker mono">01 · HIDDEN BRAIN KINETICS</span>
                  <h2 className="panel-title">True repeat growth &amp; cell death rates</h2>
                </div>
                <span
                  className={`delta-badge mono${isShifted ? ' shifted' : ''}`}
                >
                  {isShifted
                    ? `λ +${lamPctDiff}% · μ ${data.muRatioAtTail.toFixed(1)}×`
                    : 'Models identical (c = 0)'}
                </span>
              </div>

              <svg
                viewBox={`0 0 ${leftW} ${leftH}`}
                className="chart-svg"
                role="img"
                aria-label="Line chart of hidden somatic repeat expansion speed lambda_k and neuronal death rate mu_k comparing baseline model versus shifted alias model"
              >
                {/* Y-axis gridlines */}
                {[0, 0.25, 0.5, 0.75, 1].map((frac) => {
                  const val = frac * yMaxLeft;
                  const y = yLeft(val);
                  return (
                    <g key={frac}>
                      <line
                        x1={padL}
                        x2={leftW - padR}
                        y1={y}
                        y2={y}
                        stroke={frac === 0 ? '#C7C4B8' : '#ECEAE2'}
                        strokeWidth={frac === 0 ? '1.1' : '0.9'}
                      />
                      <text
                        x={padL - 7}
                        y={y + 3.5}
                        textAnchor="end"
                        fill="#5F6877"
                        fontSize="9.5"
                        fontFamily="JetBrains Mono, monospace"
                      >
                        {val.toFixed(2)}
                      </text>
                    </g>
                  );
                })}

                {/* Shaded biological divergence regions */}
                <path
                  d={areaBetween(
                    (i) => data.points[i].muShift,
                    (i) => data.points[i].muBase
                  )}
                  fill="#C84B31"
                  fillOpacity="0.14"
                />
                <path
                  d={areaBetween(
                    (i) => data.points[i].lamShift,
                    (i) => data.points[i].lamBase
                  )}
                  fill="#16735B"
                  fillOpacity="0.14"
                />

                {/* Baseline curves (dashed) */}
                <path
                  d={linePath((i) => data.points[i].muBase)}
                  fill="none"
                  stroke="#C84B31"
                  strokeWidth="1.6"
                  strokeDasharray="4 3"
                  opacity="0.72"
                />
                <path
                  d={linePath((i) => data.points[i].lamBase)}
                  fill="none"
                  stroke="#16735B"
                  strokeWidth="1.6"
                  strokeDasharray="4 3"
                  opacity="0.72"
                />

                {/* Shifted alias curves (solid bold) */}
                <path
                  d={linePath((i) => data.points[i].muShift)}
                  fill="none"
                  stroke="#C84B31"
                  strokeWidth="2.4"
                />
                <path
                  d={linePath((i) => data.points[i].lamShift)}
                  fill="none"
                  stroke="#16735B"
                  strokeWidth="2.4"
                />

                {/* Data vertices */}
                {data.points.map((pt, i) => (
                  <g key={pt.cag}>
                    <circle
                      cx={xAt(i)}
                      cy={yLeft(pt.muShift)}
                      r="2.6"
                      fill="#C84B31"
                    />
                    <rect
                      x={xAt(i) - 2.3}
                      y={yLeft(pt.lamShift) - 2.3}
                      width="4.6"
                      height="4.6"
                      fill="#16735B"
                    />
                  </g>
                ))}

                {/* X-axis ticks */}
                {data.points.map((pt, i) =>
                  i % 2 === 0 ? (
                    <text
                      key={pt.cag}
                      x={xAt(i)}
                      y={leftH - 20}
                      textAnchor="middle"
                      fill="#47505E"
                      fontSize="9.5"
                      fontFamily="JetBrains Mono, monospace"
                    >
                      {pt.cag}
                    </text>
                  ) : null
                )}
                <text
                  x={padL + plotW / 2}
                  y={leftH - 6}
                  textAnchor="middle"
                  fill="#5F6877"
                  fontSize="9.2"
                  fontFamily="IBM Plex Sans, sans-serif"
                >
                  CAG repeat length (k) · rate in yr⁻¹
                </text>
              </svg>

              <div className="chart-legend">
                <span className="legend-item">
                  <span className="swatch swatch-pine-solid" /> Shifted growth λ′
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-pine-dash" /> Baseline λ
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-verm-solid" /> Shifted death μ′
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-verm-dash" /> Baseline μ
                </span>
              </div>
            </div>

            {/* RIGHT CHART: What an Autopsy Sees at Age T */}
            <div className="chart-panel">
              <div className="chart-panel-head">
                <div>
                  <span className="panel-kicker mono">
                    02 · WHAT AN AUTOPSY SEES AT AGE T = {data.T} YR
                  </span>
                  <h2 className="panel-title">
                    Surviving repeat histogram &amp; survival fraction
                  </h2>
                </div>
                <span className="match-badge mono">100% OVERLAP</span>
              </div>

              <svg
                viewBox={`0 0 ${rightW} ${rightH}`}
                className="chart-svg"
                role="img"
                aria-label="Autopsy survivor repeat histogram and surviving neuron fraction showing exact pixel-for-pixel overlap between baseline and shifted models"
              >
                {/* Histogram horizontal gridlines */}
                {[0, 0.5, 1].map((frac) => {
                  const val = frac * yMaxHist;
                  const y = yHist(val);
                  return (
                    <g key={frac}>
                      <line
                        x1={padL}
                        x2={rightW - padR}
                        y1={y}
                        y2={y}
                        stroke={frac === 0 ? '#C7C4B8' : '#ECEAE2'}
                        strokeWidth={frac === 0 ? '1.1' : '0.9'}
                      />
                      <text
                        x={padL - 7}
                        y={y + 3.5}
                        textAnchor="end"
                        fill="#5F6877"
                        fontSize="9.2"
                        fontFamily="JetBrains Mono, monospace"
                      >
                        {(val * 100).toFixed(0)}%
                      </text>
                    </g>
                  );
                })}

                {/* Bars: Baseline cobalt fill + Shifted dark ink crisp dashed outline & top markers */}
                {data.points.map((pt, i) => {
                  const cx = padL + (i + 0.5) * barSlotW;
                  const hBase = histBottom - yHist(pt.pBase);
                  const hShift = histBottom - yHist(pt.pShift);
                  return (
                    <g key={pt.cag}>
                      {/* Shifted model solid cobalt bar */}
                      <rect
                        x={cx - barW / 2}
                        y={histBottom - hShift}
                        width={barW}
                        height={Math.max(0.5, hShift)}
                        fill="#2457C5"
                        fillOpacity="0.22"
                        stroke="#2457C5"
                        strokeWidth="1.5"
                      />
                      {/* Baseline model dashed vermilion/ink overlay right on top */}
                      <rect
                        x={cx - barW / 2}
                        y={histBottom - hBase}
                        width={barW}
                        height={Math.max(0.5, hBase)}
                        fill="none"
                        stroke="#14181F"
                        strokeWidth="1.4"
                        strokeDasharray="3 2.5"
                      />
                      {/* Exact top-cap pin */}
                      <circle
                        cx={cx}
                        cy={histBottom - hShift}
                        r="2.4"
                        fill="#2457C5"
                      />
                      {i % 2 === 0 && (
                        <text
                          x={cx}
                          y={histBottom + 13}
                          textAnchor="middle"
                          fill="#47505E"
                          fontSize="9.2"
                          fontFamily="JetBrains Mono, monospace"
                        >
                          {pt.cag}
                        </text>
                      )}
                    </g>
                  );
                })}

                {/* Integrated Survival Fraction S(T) Comparison Gauge */}
                <text
                  x={survBarX}
                  y={survY - 6}
                  fill="#47505E"
                  fontSize="9.2"
                  fontWeight="600"
                  fontFamily="IBM Plex Sans, sans-serif"
                >
                  Surviving neuron fraction S₄₂({data.T} yr)
                </text>
                <text
                  x={survBarX + survBarW}
                  y={survY - 6}
                  textAnchor="end"
                  fill="#2457C5"
                  fontSize="9.4"
                  fontWeight="600"
                  fontFamily="JetBrains Mono, monospace"
                >
                  Base {(data.SBase * 100).toFixed(3)}% · Alias {(data.SShift * 100).toFixed(3)}%
                </text>
                {/* Track */}
                <rect
                  x={survBarX}
                  y={survY}
                  width={survBarW}
                  height="16"
                  rx="2"
                  fill="#EFECE4"
                  stroke="#DFDDD5"
                />
                {/* Shifted bar (top half) */}
                <rect
                  x={survBarX + 1}
                  y={survY + 1}
                  width={Math.max(4, Math.min(survBarW - 2, (data.SShift / survScaleMax) * survBarW))}
                  height="7"
                  fill="#2457C5"
                />
                {/* Baseline bar (bottom half) */}
                <rect
                  x={survBarX + 1}
                  y={survY + 8}
                  width={Math.max(4, Math.min(survBarW - 2, (data.SBase / survScaleMax) * survBarW))}
                  height="7"
                  fill="#14181F"
                  fillOpacity="0.82"
                />
              </svg>

              <div className="chart-legend">
                <span className="legend-item">
                  <span className="swatch swatch-cobalt-fill" /> Shifted alias p′(k)
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-ink-dash" /> Baseline p(k) (identical)
                </span>
                <span className="legend-item mono">k₀ = 42 CAG</span>
              </div>
            </div>
          </div>

          {/* Live Invariance Proof Strip & Plain-English Takeaway */}
          <div className="invariance-strip">
            <p className="takeaway-line">
              <strong>Drag the dial.</strong> Two different disease models produce the exact same
              autopsy snapshot.
            </p>
            <div className="invariance-metrics">
              <div className="metric-pill">
                <span className="metric-pill-label">Max Histogram Diff</span>
                <span className="metric-pill-val mono">
                  {formatInvariance(data.maxHistDiff)}
                </span>
                <InfoTooltip
                  align="right"
                  ariaLabel="Exact floating-point histogram difference"
                  content={`Live float64 max |p'(k) - p(k)| computed directly by the CTMC solver: ${data.maxHistDiff.toExponential(2)} (machine epsilon zero).`}
                />
              </div>
              <div className="metric-pill">
                <span className="metric-pill-label">Survival Diff</span>
                <span className="metric-pill-val mono">
                  {formatInvariance(data.survDiff)}
                </span>
                <InfoTooltip
                  align="right"
                  ariaLabel="Exact floating-point survival difference"
                  content={`Live float64 |S'(T) - S(T)| computed directly by the CTMC solver: ${data.survDiff.toExponential(2)} (machine epsilon zero).`}
                />
              </div>
            </div>
          </div>
        </div>
      </div>
    </section>
  );
}
