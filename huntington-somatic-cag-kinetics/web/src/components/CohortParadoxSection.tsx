import { useMemo, useState } from 'react';
import {
  computeCohortParadox,
  computeTwoAgeShatter,
} from '../engine/models.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

type CohortMode = 'paradox' | 'shatter';

function formatExactSci(v: number): string {
  return v < 1e-12 ? '0.00e+00' : v.toExponential(2);
}

function formatPlainPct(v: number): string {
  return v < 1e-6 ? '0.00%' : `${(v * 100).toFixed(2)}%`;
}

export function CohortParadoxSection() {
  const [mode, setMode] = useState<CohortMode>('paradox');
  const [swapStrength, setSwapStrength] = useState<number>(1.0);
  const [selectedSliceIdx, setSelectedSliceIdx] = useState<number>(4); // 44 repeats @ Age 40
  const [secondAge, setSecondAge] = useState<number>(8);

  const paradox = useMemo(
    () => computeCohortParadox(swapStrength),
    [swapStrength]
  );

  const effectiveSwapForShatter = swapStrength < 0.1 ? 1.0 : swapStrength;
  const shatterBase = useMemo(
    () =>
      effectiveSwapForShatter === swapStrength
        ? paradox
        : computeCohortParadox(effectiveSwapForShatter),
    [effectiveSwapForShatter, swapStrength, paradox]
  );

  const shatter = useMemo(
    () => computeTwoAgeShatter(shatterBase, secondAge),
    [shatterBase, secondAge]
  );

  const activeSlice = paradox.slices[selectedSliceIdx] ?? paradox.slices[4];

  // Left rate chart SVG geometry (40..46 repeats)
  const wRate = 520;
  const hRate = 228;
  const pL = 44;
  const pR = 14;
  const pT = 22;
  const pB = 38;
  const plotW = wRate - pL - pR;
  const plotH = hRate - pT - pB;

  const focusRates = paradox.rates.slice(0, 7); // 40..46 repeats
  const yMaxRate =
    Math.max(0.4, ...focusRates.map((r) => Math.max(r.lamA, r.lamB, r.muA, r.muB))) * 1.15;
  const yRate = (val: number) => pT + plotH * (1 - val / yMaxRate);
  const rateSlotW = plotW / focusRates.length;

  // Histogram SVG geometry
  const wHist = 520;
  const hHist = 198;
  const hPlotW = wHist - pL - pR;
  const hPlotH = hHist - pT - pB;
  const yMaxSlice = Math.min(
    1.0,
    Math.max(0.45, ...activeSlice.pA, ...activeSlice.pB) * 1.12
  );
  const ySlice = (val: number) => pT + hPlotH * (1 - val / yMaxSlice);
  const sliceSlotW = hPlotW / activeSlice.cags.length;

  // Tab 2 dual histogram geometry
  const wDual = 490;
  const hDual = 204;
  const dPlotW = wDual - pL - pR;
  const dPlotH = hDual - pT - pB;
  const yMaxT1 = Math.min(1.0, Math.max(0.45, ...shatter.pA_T1, ...shatter.pB_T1) * 1.12);
  const yMaxT2 = Math.min(1.0, Math.max(0.45, ...shatter.pA_T2, ...shatter.pB_T2) * 1.12);
  const dualSlotW = dPlotW / shatter.cags.length;

  const lamRatio44 =
    paradox.rates[4].lamA > 0 ? paradox.rates[4].lamB / paradox.rates[4].lamA : 1;
  const muRatio45 =
    paradox.rates[5].muA > 0 ? paradox.rates[5].muB / paradox.rates[5].muA : 1;

  return (
    <section id="cohort-paradox" className="band-section">
      <div className="container">
        <div className="section-head-row">
          <div className="section-head-copy">
            <h2 className="section-title">
              Why mixing 5 autopsy groups still fails — and how two ages fix it
            </h2>
          </div>
          <span className="sim-pill mono">Simulated 5-group example · no patient data</span>
        </div>

        {/* Visual 2-Mode Toggle */}
        <div className="mode-toggle-bar">
          <div className="segmented-tabs mode-tabs" role="tablist" aria-label="Choose view">
            <button
              type="button"
              role="tab"
              aria-selected={mode === 'paradox'}
              className={`seg-btn${mode === 'paradox' ? ' active' : ''}`}
              onClick={() => setMode('paradox')}
            >
              The 5-Group Paradox (Problem)
            </button>
            <button
              type="button"
              role="tab"
              aria-selected={mode === 'shatter'}
              className={`seg-btn${mode === 'shatter' ? ' active' : ''}`}
              onClick={() => {
                if (swapStrength < 0.1) setSwapStrength(1.0);
                setMode('shatter');
              }}
            >
              Add a Second Age (Our Fix)
            </button>
          </div>
        </div>

        {/* Crisp 1-Sentence Plain Explanation for the Active Mode */}
        {mode === 'paradox' ? (
          <p className="mode-lead">
            People born with longer DNA repeats tend to die younger. Even combining 5 autopsy
            groups at different ages still hides which cells grow fast and which die fast.
          </p>
        ) : (
          <p className="mode-lead">
            Compare the <strong>same</strong> starting repeat length at{' '}
            <strong>two different positive ages</strong> — the hidden models split right away. Two
            ages give all growth speeds and relative death differences. Add{' '}
            <strong>one surviving-cell count</strong> at a positive age (and at least that starting
            repeat length) to lock in exact total death rates too.
          </p>
        )}

        {mode === 'paradox' ? (
          <div className="workbench-plate">
            {/* Plain Slider Bar */}
            <div className="control-bar">
              <div className="dial-group">
                <div className="dial-header">
                  <span className="dial-label-wrap">
                    <label htmlFor="cohort-dial" className="control-label">
                      Slide to swap the hidden disease rates
                    </label>
                    <InfoTooltip
                      ariaLabel="Math details for the 5-group hidden swap"
                      title="Theorem 3(b1): 5-Group Hidden Swap"
                      content={`At 100%, Model B swaps exit rates γ₄₅ ↔ γ₄₆ (2Λ ↔ 4Λ, with Λ = ${paradox.lambdaScale.toFixed(4)} yr⁻¹ and ρ = ${paradox.rho.toFixed(4)}) and tunes upstream rates so all 5 autopsy groups match to < 1e-14.`}
                    />
                  </span>
                  <span className="dial-readout mono">{Math.round(swapStrength * 100)}% swap</span>
                </div>
                <input
                  id="cohort-dial"
                  type="range"
                  className="tactile-slider"
                  min={0}
                  max={1}
                  step={0.02}
                  value={swapStrength}
                  onChange={(e) => setSwapStrength(parseFloat(e.target.value))}
                />
                <div className="slider-endpoints">
                  <span>Same disease</span>
                  <span>Full hidden swap</span>
                </div>
              </div>

              <div className="preset-actions">
                <button
                  type="button"
                  className="secondary-btn compact-btn"
                  onClick={() => setSwapStrength(0)}
                >
                  Reset (0%)
                </button>
                <button
                  type="button"
                  className="secondary-btn compact-btn"
                  onClick={() => setSwapStrength(1)}
                >
                  Full Swap (100%)
                </button>
              </div>
            </div>

            <div className="dual-chart-grid">
              {/* LEFT: Diverging Hidden Rates */}
              <div className="chart-panel">
                <div className="chart-panel-head">
                  <h3 className="panel-title">1. Hidden growth &amp; death rates diverge</h3>
                  <span className={`delta-badge mono${swapStrength > 0.02 ? ' shifted' : ''}`}>
                    {swapStrength > 0.02
                      ? `Growth ${lamRatio44.toFixed(1)}× · Death ${muRatio45.toFixed(1)}×`
                      : 'No swap active'}
                  </span>
                </div>

                <svg
                  viewBox={`0 0 ${wRate} ${hRate}`}
                  className="chart-svg"
                  role="img"
                  aria-label="Bar chart comparing Model A and Model B hidden growth and death rates across repeat lengths 40 to 46"
                >
                  <rect
                    x={pL + 4 * rateSlotW}
                    y={pT}
                    width={3 * rateSlotW}
                    height={plotH}
                    fill="#FAF0ED"
                    stroke="#E9CFC7"
                    strokeWidth="0.9"
                  />
                  <text
                    x={pL + 5.5 * rateSlotW}
                    y={pT + 12}
                    textAnchor="middle"
                    fill="#A63923"
                    fontSize="8.5"
                    fontWeight="600"
                    fontFamily="IBM Plex Sans, sans-serif"
                  >
                    Hidden swap zone (44–46)
                  </text>

                  {[0, 0.5, 1].map((frac) => {
                    const val = frac * yMaxRate;
                    const y = yRate(val);
                    return (
                      <g key={frac}>
                        <line
                          x1={pL}
                          x2={wRate - pR}
                          y1={y}
                          y2={y}
                          stroke={frac === 0 ? '#C7C4B8' : '#ECEAE2'}
                          strokeWidth="0.9"
                        />
                        <text
                          x={pL - 6}
                          y={y + 3}
                          textAnchor="end"
                          fill="#5F6877"
                          fontSize="9"
                          fontFamily="JetBrains Mono, monospace"
                        >
                          {val.toFixed(2)}
                        </text>
                      </g>
                    );
                  })}

                  {focusRates.map((r, i) => {
                    const gx = pL + i * rateSlotW;
                    const bw = Math.min(11, rateSlotW * 0.18);
                    const center = gx + rateSlotW / 2;
                    return (
                      <g key={r.cag}>
                        <rect
                          x={center - 2 * bw - 2}
                          y={yRate(r.muA)}
                          width={bw}
                          height={pT + plotH - yRate(r.muA)}
                          fill="#2457C5"
                          fillOpacity="0.82"
                        />
                        <rect
                          x={center - bw - 1}
                          y={yRate(r.muB)}
                          width={bw}
                          height={pT + plotH - yRate(r.muB)}
                          fill="#C84B31"
                        />
                        <rect
                          x={center + 1}
                          y={yRate(r.lamA)}
                          width={bw}
                          height={pT + plotH - yRate(r.lamA)}
                          fill="#16735B"
                          fillOpacity="0.45"
                          stroke="#16735B"
                          strokeWidth="1"
                        />
                        <rect
                          x={center + bw + 2}
                          y={yRate(r.lamB)}
                          width={bw}
                          height={pT + plotH - yRate(r.lamB)}
                          fill="#16735B"
                        />
                        <text
                          x={center}
                          y={hRate - 18}
                          textAnchor="middle"
                          fill={r.inSwapWindow ? '#A63923' : '#47505E'}
                          fontSize="9.5"
                          fontWeight={r.inSwapWindow ? '600' : '400'}
                          fontFamily="JetBrains Mono, monospace"
                        >
                          {r.cag}
                        </text>
                      </g>
                    );
                  })}
                  <text
                    x={pL + plotW / 2}
                    y={hRate - 5}
                    textAnchor="middle"
                    fill="#5F6877"
                    fontSize="9"
                    fontFamily="IBM Plex Sans, sans-serif"
                  >
                    DNA repeat length (rate per year)
                  </text>
                </svg>

                <div className="chart-legend">
                  <span className="legend-item">
                    <span className="swatch swatch-cobalt-solid" /> Disease A death
                  </span>
                  <span className="legend-item">
                    <span className="swatch swatch-verm-solid" /> Disease B death
                  </span>
                  <span className="legend-item">
                    <span className="swatch swatch-pine-light" /> Disease A growth
                  </span>
                  <span className="legend-item">
                    <span className="swatch swatch-pine-solid" /> Disease B growth
                  </span>
                </div>
              </div>

              {/* RIGHT: All 5 Groups Stay 100% Identical */}
              <div className="chart-panel">
                <div className="chart-panel-head">
                  <h3 className="panel-title">
                    2. All 5 autopsy groups stay identical
                  </h3>
                  <span className="match-badge">5/5 Identical</span>
                </div>

                {/* Visual 5-Card Strip */}
                <div
                  className="cohort-slice-grid"
                  role="tablist"
                  aria-label="Five simulated autopsy groups"
                >
                  {paradox.slices.map((sl, idx) => (
                    <button
                      key={sl.allele}
                      type="button"
                      role="tab"
                      aria-selected={idx === selectedSliceIdx}
                      className={`cohort-slice-btn${idx === selectedSliceIdx ? ' active' : ''}`}
                      onClick={() => setSelectedSliceIdx(idx)}
                    >
                      <span className="slice-allele">
                        {sl.allele} repeats · Age {sl.age}
                      </span>
                      <span className="slice-surv mono">
                        Alive {(sl.SA * 100).toFixed(1)}%
                      </span>
                      <span className="slice-diff">100% Match</span>
                    </button>
                  ))}
                </div>

                <svg
                  viewBox={`0 0 ${wHist} ${hHist}`}
                  className="chart-svg"
                  role="img"
                  aria-label={`Autopsy bar chart for starting length ${activeSlice.allele} repeats at age ${activeSlice.age} showing exact overlap between Disease A and Disease B`}
                >
                  {[0, 0.5, 1].map((frac) => {
                    const val = frac * yMaxSlice;
                    const y = ySlice(val);
                    return (
                      <g key={frac}>
                        <line
                          x1={pL}
                          x2={wHist - pR}
                          y1={y}
                          y2={y}
                          stroke={frac === 0 ? '#C7C4B8' : '#ECEAE2'}
                          strokeWidth="0.9"
                        />
                        <text
                          x={pL - 6}
                          y={y + 3}
                          textAnchor="end"
                          fill="#5F6877"
                          fontSize="9"
                          fontFamily="JetBrains Mono, monospace"
                        >
                          {(val * 100).toFixed(0)}%
                        </text>
                      </g>
                    );
                  })}

                  {activeSlice.cags.map((cag, i) => {
                    const cx = pL + (i + 0.5) * sliceSlotW;
                    const bw = Math.min(28, sliceSlotW * 0.62);
                    const hA = pT + hPlotH - ySlice(activeSlice.pA[i]);
                    const hB = pT + hPlotH - ySlice(activeSlice.pB[i]);
                    return (
                      <g key={cag}>
                        <rect
                          x={cx - bw / 2}
                          y={pT + hPlotH - hA}
                          width={bw}
                          height={Math.max(0.5, hA)}
                          fill="#2457C5"
                          fillOpacity="0.22"
                          stroke="#2457C5"
                          strokeWidth="1.5"
                        />
                        <rect
                          x={cx - bw / 2}
                          y={pT + hPlotH - hB}
                          width={bw}
                          height={Math.max(0.5, hB)}
                          fill="none"
                          stroke="#C84B31"
                          strokeWidth="1.5"
                          strokeDasharray="3.5 2.5"
                        />
                        <text
                          x={cx}
                          y={hHist - 18}
                          textAnchor="middle"
                          fill="#47505E"
                          fontSize="9.2"
                          fontFamily="JetBrains Mono, monospace"
                        >
                          {cag}
                        </text>
                      </g>
                    );
                  })}
                  <text
                    x={pL + hPlotW / 2}
                    y={hHist - 5}
                    textAnchor="middle"
                    fill="#5F6877"
                    fontSize="9"
                    fontFamily="IBM Plex Sans, sans-serif"
                  >
                    Surviving cells in {activeSlice.allele}-repeat group (Age {activeSlice.age})
                  </text>
                </svg>

                <div className="chart-legend">
                  <span className="legend-item">
                    <span className="swatch swatch-cobalt-fill" /> Disease A autopsy
                  </span>
                  <span className="legend-item">
                    <span className="swatch swatch-verm-dash" /> Disease B autopsy (100% match)
                  </span>
                </div>
              </div>
            </div>

            <div className="invariance-strip">
              <p className="takeaway-line">
                <strong>All 5 groups stay locked together.</strong> Open{' '}
                <button
                  type="button"
                  className="inline-switch-link"
                  onClick={() => {
                    if (swapStrength < 0.1) setSwapStrength(1.0);
                    setMode('shatter');
                  }}
                >
                  Add a Second Age →
                </button>{' '}
                to watch them split apart.
              </p>
              <div className="invariance-metrics">
                <div className="metric-pill">
                  <span className="metric-pill-label">Max histogram diff:</span>
                  <span className="metric-pill-val mono">
                    {formatPlainPct(paradox.overallMaxHistDiff)}
                  </span>
                  <InfoTooltip
                    align="right"
                    ariaLabel="Exact numerical 5-group histogram difference"
                    title="Exact 5-Group Match"
                    content={`Max |p_B − p_A| across all 5 simulated groups: ${formatExactSci(paradox.overallMaxHistDiff)} (raw: ${paradox.overallMaxHistDiff.toExponential(2)}).`}
                  />
                </div>
                <div className="metric-pill">
                  <span className="metric-pill-label">Max survival diff:</span>
                  <span className="metric-pill-val mono">
                    {formatPlainPct(paradox.overallMaxSurvDiff)}
                  </span>
                  <InfoTooltip
                    align="right"
                    ariaLabel="Exact numerical 5-group survival difference"
                    title="Exact Survival Match"
                    content={`Max |S_B − S_A| across all 5 simulated groups: ${formatExactSci(paradox.overallMaxSurvDiff)} (raw: ${paradox.overallMaxSurvDiff.toExponential(2)}).`}
                  />
                </div>
              </div>
            </div>
          </div>
        ) : (
          /* TAB 2: Add a Second Age (Theorem 2 Two-Step Exact Recovery) */
          <div className="workbench-plate">
            <div className="control-bar">
              <div className="dial-group">
                <div className="dial-header">
                  <span className="dial-label-wrap">
                    <label htmlFor="second-age-slider" className="control-label">
                      Pick a second age for the 44-repeat group
                    </label>
                    <InfoTooltip
                      ariaLabel="How two ages recover growth speeds and death rates (Theorem 2)"
                      title="Theorem 2: Exact Two-Step Recovery"
                      content="Step 1 — Two autopsy repeat histograms alone (p_(k₀,T₁) and p_(k₀,T₂) at ages 0 < T₁ < T₂, zero survival counts) uniquely recover every repeat growth speed (λ_k) and every relative death-rate difference (μ_k − μ_(k₀)), up to one shared constant baseline death shift c. Step 2 — Adding one surviving-cell fraction at a positive age and a starting repeat length of at least k₀ (such as S_(k₀)(T₁), or any single S_(k₁)(T₃) with k₁ ≥ k₀ and T₃ > 0) pins c = 0, locking in exact absolute death rates (μ_k) and algebraically recovering the second survival fraction (at age 0, survival is always 1 under every model)."
                    />
                  </span>
                  <span className="dial-readout mono">
                    Age {secondAge} vs. Age 40
                  </span>
                </div>
                <input
                  id="second-age-slider"
                  type="range"
                  className="tactile-slider"
                  min={6}
                  max={72}
                  step={1}
                  value={secondAge}
                  onChange={(e) => setSecondAge(parseInt(e.target.value, 10))}
                />
                <div className="slider-endpoints">
                  <span>Younger (Age 6)</span>
                  <span>Older (Age 72)</span>
                </div>
              </div>

              <div className="preset-actions">
                <button
                  type="button"
                  className={`secondary-btn compact-btn${secondAge === 8 ? ' active-outline' : ''}`}
                  onClick={() => setSecondAge(8)}
                >
                  Age 8
                </button>
                <button
                  type="button"
                  className={`secondary-btn compact-btn${secondAge === 15 ? ' active-outline' : ''}`}
                  onClick={() => setSecondAge(15)}
                >
                  Age 15
                </button>
                <button
                  type="button"
                  className={`secondary-btn compact-btn${secondAge === 65 ? ' active-outline' : ''}`}
                  onClick={() => setSecondAge(65)}
                >
                  Age 65
                </button>
              </div>
            </div>

            <div className="dual-chart-grid">
              {/* Left: Original Age 40 */}
              <div className="chart-panel">
                <div className="chart-panel-head">
                  <h3 className="panel-title">1. Original autopsy (Age 40)</h3>
                  <span className="match-badge">100% Match</span>
                </div>

                <svg
                  viewBox={`0 0 ${wDual} ${hDual}`}
                  className="chart-svg"
                  role="img"
                  aria-label="Autopsy chart for 44-repeat group at age 40 where Disease A and Disease B still overlap identically"
                >
                  {[0, 0.5, 1].map((frac) => {
                    const val = frac * yMaxT1;
                    const y = pT + dPlotH * (1 - val / yMaxT1);
                    return (
                      <g key={frac}>
                        <line
                          x1={pL}
                          x2={wDual - pR}
                          y1={y}
                          y2={y}
                          stroke={frac === 0 ? '#C7C4B8' : '#ECEAE2'}
                          strokeWidth="0.9"
                        />
                        <text
                          x={pL - 6}
                          y={y + 3}
                          textAnchor="end"
                          fill="#5F6877"
                          fontSize="9"
                          fontFamily="JetBrains Mono, monospace"
                        >
                          {(val * 100).toFixed(0)}%
                        </text>
                      </g>
                    );
                  })}
                  {shatter.cags.map((cag, i) => {
                    const cx = pL + (i + 0.5) * dualSlotW;
                    const bw = Math.min(28, dualSlotW * 0.56);
                    const yA = pT + dPlotH * (1 - shatter.pA_T1[i] / yMaxT1);
                    const yB = pT + dPlotH * (1 - shatter.pB_T1[i] / yMaxT1);
                    return (
                      <g key={cag}>
                        <rect
                          x={cx - bw / 2}
                          y={yA}
                          width={bw}
                          height={Math.max(0.5, pT + dPlotH - yA)}
                          fill="#2457C5"
                          fillOpacity="0.22"
                          stroke="#2457C5"
                          strokeWidth="1.5"
                        />
                        <rect
                          x={cx - bw / 2}
                          y={yB}
                          width={bw}
                          height={Math.max(0.5, pT + dPlotH - yB)}
                          fill="none"
                          stroke="#C84B31"
                          strokeWidth="1.5"
                          strokeDasharray="3.5 2.5"
                        />
                        <text
                          x={cx}
                          y={hDual - 13}
                          textAnchor="middle"
                          fill="#47505E"
                          fontSize="9.5"
                          fontFamily="JetBrains Mono, monospace"
                        >
                          {cag}
                        </text>
                      </g>
                    );
                  })}
                </svg>

                <div className="chart-legend">
                  <span className="legend-item">
                    Surviving cells: {(shatter.SA_T1 * 100).toFixed(1)}% vs.{' '}
                    {(shatter.SB_T1 * 100).toFixed(1)}%
                  </span>
                </div>
              </div>

              {/* Right: Added Second Age (Visibly Split Apart!) */}
              <div className="chart-panel chart-panel-accent">
                <div className="chart-panel-head">
                  <h3 className="panel-title">
                    {secondAge === 40
                      ? '2. Same age — move slider away from 40'
                      : `2. Added second age (Age ${secondAge}) — models split!`}
                  </h3>
                  <span
                    className={`delta-badge mono${shatter.maxDiffT2 > 0.002 ? ' shifted' : ''}`}
                  >
                    {secondAge === 40
                      ? '0.00% gap'
                      : `Gap at ${shatter.peakSplitCag} repeats (${shatter.peakSplitRatio.toFixed(1)}×)`}
                  </span>
                </div>

                <svg
                  viewBox={`0 0 ${wDual} ${hDual}`}
                  className="chart-svg"
                  role="img"
                  aria-label={`Autopsy chart for 44-repeat group at age ${secondAge} showing Disease A and Disease B visibly separating`}
                >
                  {[0, 0.5, 1].map((frac) => {
                    const val = frac * yMaxT2;
                    const y = pT + dPlotH * (1 - val / yMaxT2);
                    return (
                      <g key={frac}>
                        <line
                          x1={pL}
                          x2={wDual - pR}
                          y1={y}
                          y2={y}
                          stroke={frac === 0 ? '#C7C4B8' : '#ECEAE2'}
                          strokeWidth="0.9"
                        />
                        <text
                          x={pL - 6}
                          y={y + 3}
                          textAnchor="end"
                          fill="#5F6877"
                          fontSize="9"
                          fontFamily="JetBrains Mono, monospace"
                        >
                          {(val * 100).toFixed(0)}%
                        </text>
                      </g>
                    );
                  })}

                  {shatter.cags.map((cag, i) => {
                    const cx = pL + (i + 0.5) * dualSlotW;
                    const bw = Math.min(18, dualSlotW * 0.34);
                    const yA = pT + dPlotH * (1 - shatter.pA_T2[i] / yMaxT2);
                    const yB = pT + dPlotH * (1 - shatter.pB_T2[i] / yMaxT2);
                    const isPeak = cag === shatter.peakSplitCag && secondAge !== 40;
                    return (
                      <g key={cag}>
                        {isPeak && (
                          <rect
                            x={cx - bw - 5}
                            y={pT}
                            width={2 * bw + 10}
                            height={dPlotH}
                            fill="#FAF0ED"
                            stroke="#E9CFC7"
                            strokeWidth="0.9"
                          />
                        )}
                        <rect
                          x={cx - bw - 1}
                          y={yA}
                          width={bw}
                          height={Math.max(0.5, pT + dPlotH - yA)}
                          fill="#2457C5"
                        />
                        <rect
                          x={cx + 1}
                          y={yB}
                          width={bw}
                          height={Math.max(0.5, pT + dPlotH - yB)}
                          fill="#C84B31"
                        />
                        <text
                          x={cx}
                          y={hDual - 13}
                          textAnchor="middle"
                          fill={isPeak ? '#A63923' : '#47505E'}
                          fontSize="9.5"
                          fontWeight={isPeak ? '700' : '400'}
                          fontFamily="JetBrains Mono, monospace"
                        >
                          {cag}
                        </text>
                      </g>
                    );
                  })}
                </svg>

                <div className="chart-legend">
                  <span className="legend-item">
                    <span className="swatch swatch-cobalt-solid" /> Disease A (
                    {(shatter.SA_T2 * 100).toFixed(1)}% alive)
                  </span>
                  <span className="legend-item">
                    <span className="swatch swatch-verm-solid" /> Disease B (
                    {(shatter.SB_T2 * 100).toFixed(1)}% alive)
                  </span>
                </div>
              </div>
            </div>

            {/* Theorem 2 Exact Two-Step Recovery Receipt */}
            <div className="invariance-strip shatter-strip">
              <p className="takeaway-line">
                {secondAge === 40 ? (
                  <>
                    <strong>Pick a different age.</strong> Two autopsies at age 40 give no new time
                    signal.
                  </>
                ) : (
                  <>
                    <strong>Two ages break the tie.</strong> Two histograms alone lock in all growth
                    speeds and relative death differences. Adding one surviving-cell count at a
                    positive age (and at least that starting repeat length) pins down exact total
                    death rates too.
                  </>
                )}
              </p>
              <div className="invariance-metrics">
                <div className="metric-pill">
                  <span className="metric-pill-label">Biggest split:</span>
                  <span className="metric-pill-val mono">
                    {(shatter.maxDiffT2 * 100).toFixed(1)}%
                  </span>
                </div>
                <div className="metric-pill">
                  <span className="metric-pill-label">Solver error (2 ages + 1 survival):</span>
                  <span className="metric-pill-val mono">
                    {secondAge === 40 ? 'N/A' : shatter.recoveredMaxRateErr.toExponential(1)}
                  </span>
                  <InfoTooltip
                    align="right"
                    ariaLabel="What inputs does the live Theorem 2 solver use?"
                    title="Live Theorem 2 Solver (2 Histograms + 1 Survival Count)"
                    content={
                      secondAge === 40
                        ? 'Theorem 2 requires two distinct positive ages (0 < T₁ < T₂) for the same starting repeat length k₀. Because both observations are currently set to Age 40 (T₁ = T₂ = 40 yr), the two snapshots are identical and Theorem 2 recovery does not apply (solver error: N/A). Move the slider to any age other than 40 to run live recovery.'
                        : `Inputs: both repeat histograms for the same starting repeat length k₀ = 44 at distinct positive ages ${Math.min(40, secondAge)} & ${Math.max(40, secondAge)} yr plus one surviving-cell fraction S₄₄(T₁) at positive age T₁ = ${Math.min(40, secondAge)} yr (k₁ = 44 ≥ k₀ = 44). Two histograms for the same starting length k₀ = 44 at distinct positive ages 0 < T₁ < T₂ alone uniquely pin all growth speeds λ_k and relative death differences μ_k − μ₄₄; adding one survival fraction S_(k₁)(T₃) at a positive age (T₃ > 0) and starting repeat length at least k₀ (k₁ ≥ k₀) removes the baseline death shift c, recovering all exact absolute death rates μ_k (max error ${shatter.recoveredMaxRateErr.toExponential(1)}) and the second survival count (rel err ${shatter.recoveredS2Err.toExponential(1)}).`
                    }
                  />
                </div>
              </div>
            </div>
          </div>
        )}
      </div>
    </section>
  );
}
