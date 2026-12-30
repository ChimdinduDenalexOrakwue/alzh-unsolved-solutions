import { useEffect, useMemo, useRef, useState } from 'react';
import {
  computeTheorem1,
  THEOREM1_C_MAX,
  type Theorem1Preset,
} from '../engine/models.ts';
import { PauseIcon, PlayIcon } from './Icons.tsx';
import { InfoTooltip } from './InfoTooltip.tsx';
import { VideoExplainer } from './VideoExplainer.tsx';

function formatExactSci(val: number): string {
  return val < 1e-12 ? '0.00e+00' : val.toExponential(2);
}

function formatPlainPct(val: number): string {
  return val < 1e-6 ? '0.00%' : `${(val * 100).toFixed(2)}%`;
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

  // Left chart geometry: What is really happening in the brain
  const leftW = 540;
  const leftH = 240;
  const padL = 48;
  const padR = 16;
  const padT = 18;
  const padB = 38;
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

  // Right chart geometry: What the autopsy shows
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

  const handleReset = () => {
    setAutoSweep(false);
    setPreset('baseline');
    setCVal(0);
    sweepPhaseRef.current = -Math.PI / 2;
  };

  const handleToggleThreshold = () => {
    setAutoSweep(false);
    const nextPreset: Theorem1Preset = preset === 'threshold' ? 'baseline' : 'threshold';
    setPreset(nextPreset);
    if (cVal < 0.005) {
      setCVal(0.02);
      sweepPhaseRef.current = Math.asin((0.02 / THEOREM1_C_MAX) * 2 - 1);
    }
  };

  return (
    <section id="autopsy-illusion" className="hero-workbench-section">
      <div className="container">
        {/* Masthead */}
        <div className="masthead-row">
          <div className="masthead-copy">
            <h1 className="hero-title">
              One autopsy can hide two{' '}
              <span style={{ whiteSpace: 'nowrap' }}>
                diseases{' '}
                <InfoTooltip
                  ariaLabel="Why one autopsy snapshot cannot separate growth speed from cell death"
                  title="Why one autopsy snapshot isn't enough"
                  content="In Huntington's disease, a three-letter DNA repeat (CAG) slowly grows longer inside brain cells until they die. Because human brain tissue is only examined once after death, fast repeat growth paired with fast cell death can leave the exact same autopsy snapshot as slow growth paired with slow death. Every chart here runs a live simulated math model with no patient data."
                />
              </span>
            </h1>
          </div>
          <div className="masthead-meta">
            <span className="sim-pill mono">Simulated model</span>
          </div>
        </div>

        {/* Visual Explainer Video */}
        <VideoExplainer
          slug="huntington_kinetics"
          title="What a Single DNA Snapshot Can—and Cannot—Prove"
          duration="2:38"
          version="a7e5d804"
          variant="inline"
        />

        {/* Interactive Autopsy Illusion Workbench */}
        <div className="workbench-plate">
          {/* Control Bar */}
          <div className="control-bar">
            <div className="dial-group">
              <div className="dial-header">
                <span className="dial-label-wrap">
                  <label htmlFor="thm1-dial" className="control-label">
                    Speed shift
                  </label>
                  <InfoTooltip
                    ariaLabel="How the speed shift slider changes both growth and death rates"
                    title="Math Behind This Slider (Theorem 1)"
                    content={`Shifts both DNA repeat growth speed (λ) and brain-cell death rate (μ) together using our Theorem 1 formula (shift c = ${cVal.toFixed(3)} per year${preset === 'threshold' ? `, steep cliff ${((cVal / THEOREM1_C_MAX) * 0.92).toFixed(2)}` : ''}). Your browser solves both disease models from scratch in real time—yet both leave the exact same autopsy snapshot.`}
                  />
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
              <div className="slider-endpoints">
                <span>Slow</span>
                <span>Fast</span>
              </div>
            </div>

            <div className="preset-actions">
              <button
                type="button"
                className="secondary-btn"
                onClick={handleReset}
              >
                Reset
              </button>
              <button
                type="button"
                className={`secondary-btn${preset === 'threshold' ? ' active-solid' : ''}`}
                aria-pressed={preset === 'threshold'}
                title="Switch to a model where cells die sharply once repeats cross a threshold"
                onClick={handleToggleThreshold}
              >
                Threshold
              </button>
              <button
                type="button"
                className={`sweep-btn${autoSweep ? ' active' : ''}`}
                aria-pressed={autoSweep}
                onClick={() => setAutoSweep((v) => !v)}
              >
                {autoSweep ? <PauseIcon /> : <PlayIcon />}
                <span>{autoSweep ? 'Pause' : 'Play'}</span>
              </button>
            </div>
          </div>

          {/* Dual Live Charts */}
          <div className="dual-chart-grid">
            {/* LEFT CHART: True rates */}
            <div className="chart-panel">
              <div className="chart-panel-head">
                <h2 className="panel-title">
                  Hidden rates{' '}
                  <InfoTooltip
                    ariaLabel="About repeat growth and cell death curves"
                    title="Growth (λ) & Death (μ) per year"
                    content="Green shows how fast DNA repeats grow by one copy per year (λ). Red shows how fast brain cells die each year (μ). Dashed lines mark the slower baseline disease, while solid lines show the faster hidden twin."
                  />
                </h2>
                <span className={`delta-badge mono${isShifted ? ' shifted' : ''}`}>
                  {isShifted
                    ? `λ +${lamPctDiff}% · μ ${data.muRatioAtTail.toFixed(1)}×`
                    : 'Baseline'}
                </span>
              </div>

              <svg
                viewBox={`0 0 ${leftW} ${leftH}`}
                className="chart-svg"
                role="img"
                aria-label="Chart of repeat growth speed and cell death rate inside the brain comparing the baseline model against the shifted hidden model"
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

                {/* Shifted curves (solid bold) */}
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
                    <circle cx={xAt(i)} cy={yLeft(pt.muShift)} r="2.6" fill="#C84B31" />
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
                  Repeats
                </text>
              </svg>

              <div className="chart-legend">
                <span className="legend-item">
                  <span className="swatch swatch-pine-solid" /> Growth (λ)
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-verm-solid" /> Death (μ)
                </span>
                <span className="legend-item legend-muted">
                  <span className="swatch swatch-muted-dash" /> Baseline
                </span>
              </div>
            </div>

            {/* RIGHT CHART: Autopsy snapshot */}
            <div className="chart-panel">
              <div className="chart-panel-head">
                <h2 className="panel-title">Autopsy (Age {data.T})</h2>
                <span className="match-badge">Identical</span>
              </div>

              <svg
                viewBox={`0 0 ${rightW} ${rightH}`}
                className="chart-svg"
                role="img"
                aria-label="Autopsy bar chart of surviving brain cells by DNA length and total surviving neuron percentage showing both diseases overlap identically"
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

                {/* Bars */}
                {data.points.map((pt, i) => {
                  const cx = padL + (i + 0.5) * barSlotW;
                  const hBase = histBottom - yHist(pt.pBase);
                  const hShift = histBottom - yHist(pt.pShift);
                  return (
                    <g key={pt.cag}>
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
                      <circle cx={cx} cy={histBottom - hShift} r="2.4" fill="#2457C5" />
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

                {/* Surviving Neurons Gauge */}
                <text
                  x={survBarX}
                  y={survY - 6}
                  fill="#47505E"
                  fontSize="9.4"
                  fontWeight="600"
                  fontFamily="IBM Plex Sans, sans-serif"
                >
                  Alive {(data.SBase * 100).toFixed(2)}% = {(data.SShift * 100).toFixed(2)}%
                </text>
                <rect
                  x={survBarX}
                  y={survY}
                  width={survBarW}
                  height="16"
                  rx="2"
                  fill="#EFECE4"
                  stroke="#DFDDD5"
                />
                <rect
                  x={survBarX + 1}
                  y={survY + 1}
                  width={Math.max(
                    4,
                    Math.min(survBarW - 2, (data.SShift / survScaleMax) * survBarW)
                  )}
                  height="7"
                  fill="#2457C5"
                />
                <rect
                  x={survBarX + 1}
                  y={survY + 8}
                  width={Math.max(
                    4,
                    Math.min(survBarW - 2, (data.SBase / survScaleMax) * survBarW)
                  )}
                  height="7"
                  fill="#14181F"
                  fillOpacity="0.82"
                />
              </svg>

              <div className="chart-legend">
                <span className="legend-item">
                  <span className="swatch swatch-cobalt-fill" /> Faster twin
                </span>
                <span className="legend-item">
                  <span className="swatch swatch-ink-dash" /> Baseline
                </span>
              </div>
            </div>
          </div>

          {/* Live Invariance Metrics Strip */}
          <div className="invariance-strip invariance-strip-compact">
            <div className="invariance-metrics">
              <div className="metric-pill">
                <span className="metric-pill-label mono">Bar diff</span>
                <span className="metric-pill-val mono">{formatPlainPct(data.maxHistDiff)}</span>
                <InfoTooltip
                  align="right"
                  ariaLabel="Exact numerical difference between the two autopsy bar charts"
                  title="Exact Autopsy Bar Check"
                  content={`Largest difference between the two diseases across every bar in the autopsy chart: ${formatExactSci(data.maxHistDiff)} (raw ${data.maxHistDiff.toExponential(2)}), solved live for cells starting at 42 repeats and measured at age ${data.T}.`}
                />
              </div>
              <div className="metric-pill">
                <span className="metric-pill-label mono">Alive diff</span>
                <span className="metric-pill-val mono">{formatPlainPct(data.survDiff)}</span>
                <InfoTooltip
                  align="right"
                  ariaLabel="Exact numerical difference in surviving brain cells"
                  title="Exact Cell Survival Check"
                  content={`Difference in the share of surviving brain cells at age ${data.T}: ${formatExactSci(data.survDiff)} (raw ${data.survDiff.toExponential(2)}). Both diseases leave exactly ${(data.SBase * 100).toFixed(2)}% of brain cells alive.`}
                />
              </div>
            </div>
          </div>
        </div>
      </div>
    </section>
  );
}
