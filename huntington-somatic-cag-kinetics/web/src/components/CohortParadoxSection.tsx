import { useMemo, useState } from 'react';
import {
  computeCohortParadox,
  computeTwoAgeShatter,
} from '../engine/models.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

type CohortMode = 'paradox' | 'shatter';

function formatZero(v: number): string {
  return v < 1e-12 ? '0.00e+00' : v.toExponential(2);
}

export function CohortParadoxSection() {
  const [mode, setMode] = useState<CohortMode>('paradox');
  const [swapStrength, setSwapStrength] = useState<number>(1.0);
  const [selectedSliceIdx, setSelectedSliceIdx] = useState<number>(4); // 44 CAG @ 40 yr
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

  // Left rate chart SVG geometry (40..48 CAG)
  const wRate = 520;
  const hRate = 232;
  const pL = 44;
  const pR = 14;
  const pT = 22;
  const pB = 40;
  const plotW = wRate - pL - pR;
  const plotH = hRate - pT - pB;

  const focusRates = paradox.rates.slice(0, 7); // 40..46 CAG (shows coupled prefix + swap window!)
  const yMaxRate = Math.max(
    0.4,
    ...focusRates.map((r) => Math.max(r.lamA, r.lamB, r.muA, r.muB))
  ) * 1.15;
  const yRate = (val: number) => pT + plotH * (1 - val / yMaxRate);
  const rateSlotW = plotW / focusRates.length;

  // Histogram SVG geometry
  const wHist = 520;
  const hHist = 204;
  const hPlotW = wHist - pL - pR;
  const hPlotH = hHist - pT - pB;
  const yMaxSlice = Math.min(
    1.0,
    Math.max(0.45, ...activeSlice.pA, ...activeSlice.pB) * 1.12
  );
  const ySlice = (val: number) => pT + hPlotH * (1 - val / yMaxSlice);
  const sliceSlotW = hPlotW / activeSlice.cags.length;

  // Mode B dual histogram geometry
  const wDual = 490;
  const hDual = 206;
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
            <p className="eyebrow mono">THEOREMS 2 &amp; 3 · MULTI-ALLELE AUTOPSY DESIGN</p>
            <div className="heading-with-tip">
              <h2 className="section-title">
                The Huntington&apos;s Cohort Paradox — shattered by two ages
              </h2>
              <InfoTooltip
                ariaLabel="Why do decreasing clinical autopsy ages fail uniqueness?"
                title="Why Clinical Cohorts Stay Non-Identifiable"
                content="Donors born with longer CAG repeats usually die younger (40 to 44 CAG at ages 60 down to 40 yr). Opposite allele and age shifts let Model A and Model B swap exit rates at 45–46 CAG and still match all five autopsy histograms and survival counts."
              />
            </div>
            <p className="section-intro">
              People born with longer CAG tracts tend to die younger. Combining five autopsy groups
              looks rich, yet Theorem 3 proves a hidden swap matches all five groups identically.
              Adding just one second age for the same allele breaks the tie at once.
            </p>
          </div>
          <span className="sim-pill mono">
            Simulated illustrative 5-allele cohort — example alleles &amp; ages, no patient data
          </span>
        </div>

        {/* Mode Toggle */}
        <div className="mode-toggle-bar">
          <div className="segmented-tabs mode-tabs" role="tablist" aria-label="Cohort paradox mode">
            <button
              type="button"
              role="tab"
              aria-selected={mode === 'paradox'}
              className={`seg-btn${mode === 'paradox' ? ' active' : ''}`}
              onClick={() => setMode('paradox')}
            >
              Mode A · Autopsy Cohort (Paradox Active · Thm 3)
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
              Mode B · Add Second Age at 44 CAG (Illusion Shattered · Thm 2)
            </button>
          </div>
        </div>

        {mode === 'paradox' ? (
          <div className="workbench-plate">
            {/* Cohort Aliasing Dial */}
            <div className="control-bar">
              <div className="dial-group">
                <div className="dial-header">
                  <span className="dial-label-wrap">
                    <label htmlFor="cohort-dial" className="control-label">
                      Cohort Aliasing Dial (Swap Strength)
                    </label>
                    <InfoTooltip
                      ariaLabel="How does the cohort swap strength work?"
                      title="Theorem 3(b1) Exact Coupling"
                      content="At 100% swap strength, Model B swaps exit rates γ₄₅ ↔ γ₄₆ (2Λ ↔ 4Λ, with Λ = ln(32)/40) and rescales λ₄₄ and λ₄₅. Every upstream rate adjusts by backward bisection so all five autopsy snapshots match to < 1e-14."
                    />
                  </span>
                  <span className="dial-readout mono">
                    {Math.round(swapStrength * 100)}% · ρ = {paradox.rho.toFixed(4)} · Λ ={' '}
                    {paradox.lambdaScale.toFixed(4)} yr⁻¹
                  </span>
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
              </div>

              <div className="preset-actions">
                <button
                  type="button"
                  className="secondary-btn compact-btn"
                  onClick={() => setSwapStrength(0)}
                >
                  0% (Equal)
                </button>
                <button
                  type="button"
                  className="secondary-btn compact-btn"
                  onClick={() => setSwapStrength(1)}
                >
                  100% (Full Paradox)
                </button>
              </div>
            </div>

            <div className="dual-chart-grid">
              {/* LEFT: Diverging Hidden Kinetics Across 40..46 CAG */}
              <div className="chart-panel">
                <div className="chart-panel-head">
                  <div>
                    <span className="panel-kicker mono">
                      01 · HIDDEN MECHANISMS DIVERGE AT 44–46 CAG
                    </span>
                    <h3 className="panel-title">Model A vs. Model B death &amp; growth rates</h3>
                  </div>
                  <span
                    className={`delta-badge mono${swapStrength > 0.02 ? ' shifted' : ''}`}
                  >
                    {swapStrength > 0.02
                      ? `λ₄₄ ${lamRatio44.toFixed(2)}× · μ₄₅ ${muRatio45.toFixed(2)}×`
                      : 'No swap active'}
                  </span>
                </div>

                <svg
                  viewBox={`0 0 ${wRate} ${hRate}`}
                  className="chart-svg"
                  role="img"
                  aria-label="Bar comparison of hidden death and expansion rates for Model A and Model B across 40 to 46 CAG showing divergence inside the 44 to 46 swap window"
                >
                  {/* Swap window highlight band (44..46 CAG) */}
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
                    fontSize="8.4"
                    fontWeight="600"
                    fontFamily="JetBrains Mono, monospace"
                  >
                    SWAP WINDOW (44–46)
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
                        {/* Model A death (cobalt-muted/ink) */}
                        <rect
                          x={center - 2 * bw - 2}
                          y={yRate(r.muA)}
                          width={bw}
                          height={pT + plotH - yRate(r.muA)}
                          fill="#2457C5"
                          fillOpacity="0.82"
                        />
                        {/* Model B death (vermilion) */}
                        <rect
                          x={center - bw - 1}
                          y={yRate(r.muB)}
                          width={bw}
                          height={pT + plotH - yRate(r.muB)}
                          fill="#C84B31"
                        />
                        {/* Model A growth (pine light) */}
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
                        {/* Model B growth (pine solid) */}
                        <rect
                          x={center + bw + 2}
                          y={yRate(r.lamB)}
                          width={bw}
                          height={pT + plotH - yRate(r.lamB)}
                          fill="#16735B"
                        />
                        <text
                          x={center}
                          y={hRate - 20}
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
                    y={hRate - 6}
                    textAnchor="middle"
                    fill="#5F6877"
                    fontSize="9"
                    fontFamily="IBM Plex Sans, sans-serif"
                  >
                    CAG repeat length · rates in yr⁻¹ (identical tail for k ≥ 47)
                  </text>
                </svg>

                <div className="chart-legend">
                  <span className="legend-item">
                    <span className="swatch swatch-cobalt-solid" /> Model A death μ
                  </span>
                  <span className="legend-item">
                    <span className="swatch swatch-verm-solid" /> Model B death μ′
                  </span>
                  <span className="legend-item">
                    <span className="swatch swatch-pine-light" /> Model A growth λ
                  </span>
                  <span className="legend-item">
                    <span className="swatch swatch-pine-solid" /> Model B growth λ′
                  </span>
                </div>
              </div>

              {/* RIGHT: All 5 Cohort Slices + Identical Survivor Histograms & Survival */}
              <div className="chart-panel">
                <div className="chart-panel-head">
                  <div>
                    <span className="panel-kicker mono">
                      02 · ALL 5 POST-MORTEM COHORTS MATCH IDENTICALLY
                    </span>
                    <h3 className="panel-title">
                      Click any slice: {activeSlice.allele} CAG at age {activeSlice.age} yr
                    </h3>
                  </div>
                  <span className="match-badge mono">5/5 IDENTICAL</span>
                </div>

                {/* 5-Allele Decreasing-Age Selector Strip with Live Survival S(T) */}
                <div className="cohort-slice-grid" role="tablist" aria-label="Five illustrative cohort slices">
                  {paradox.slices.map((sl, idx) => (
                    <button
                      key={sl.allele}
                      type="button"
                      role="tab"
                      aria-selected={idx === selectedSliceIdx}
                      className={`cohort-slice-btn${idx === selectedSliceIdx ? ' active' : ''}`}
                      onClick={() => setSelectedSliceIdx(idx)}
                    >
                      <span className="slice-allele mono">
                        {sl.allele} CAG · {sl.age}y
                      </span>
                      <span className="slice-surv mono">
                        S = {(sl.SA * 100).toFixed(2)}%
                      </span>
                      <span className="slice-diff mono">Δ = {formatZero(sl.survDiff)}</span>
                    </button>
                  ))}
                </div>

                <svg
                  viewBox={`0 0 ${wHist} ${hHist}`}
                  className="chart-svg"
                  role="img"
                  aria-label={`Post-mortem survivor histogram for inherited allele ${activeSlice.allele} CAG at age ${activeSlice.age} years showing exact overlap between Model A and Model B`}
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
                          y={hHist - 20}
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
                    y={hHist - 6}
                    textAnchor="middle"
                    fill="#5F6877"
                    fontSize="9"
                    fontFamily="IBM Plex Sans, sans-serif"
                  >
                    Measured CAG repeat length among surviving cells p({activeSlice.allele}, {activeSlice.age} yr)
                  </text>
                </svg>

                <div className="chart-legend">
                  <span className="legend-item">
                    <span className="swatch swatch-cobalt-fill" /> Model A histogram
                  </span>
                  <span className="legend-item">
                    <span className="swatch swatch-verm-dash" /> Model B histogram (exact match)
                  </span>
                </div>
              </div>
            </div>

            <div className="invariance-strip">
              <p className="takeaway-line">
                <strong>All 5 autopsy slices stay locked together.</strong> Switch to{' '}
                <button
                  type="button"
                  className="inline-switch-link"
                  onClick={() => {
                    if (swapStrength < 0.1) setSwapStrength(1.0);
                    setMode('shatter');
                  }}
                >
                  Mode B (Add Second Age) →
                </button>{' '}
                to watch them split apart.
              </p>
              <div className="invariance-metrics">
                <div className="metric-pill">
                  <span className="metric-pill-label">Max 5-Cohort Hist Diff</span>
                  <span className="metric-pill-val mono">
                    {formatZero(paradox.overallMaxHistDiff)}
                  </span>
                </div>
                <div className="metric-pill">
                  <span className="metric-pill-label">Max 5-Cohort Surv Diff</span>
                  <span className="metric-pill-val mono">
                    {formatZero(paradox.overallMaxSurvDiff)}
                  </span>
                </div>
              </div>
            </div>
          </div>
        ) : (
          /* MODE B: Theorem 2 — Adding One Second Age Shatters the Illusion! */
          <div className="workbench-plate">
            <div className="control-bar">
              <div className="dial-group">
                <div className="dial-header">
                  <span className="dial-label-wrap">
                    <label htmlFor="second-age-slider" className="control-label">
                      Added Second Donor Age at 44 CAG (<span className="mono">T₂</span>)
                    </label>
                    <InfoTooltip
                      ariaLabel="How does adding a second donor age at 44 CAG break the paradox?"
                      title="Theorem 2: Two Ages Break Every Alias"
                      content="Model A and Model B agree at age 40 yr, but their swapped exit rates evolve differently over time. Observing any second age T₂ ≠ 40 yr separates the histograms and lets exact 1D bisection recover every rate uniquely."
                    />
                  </span>
                  <span className="dial-readout mono">
                    T₂ = {secondAge} yr (vs. existing T₁ = 40 yr)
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
              </div>

              <div className="preset-actions">
                <button
                  type="button"
                  className={`secondary-btn compact-btn${secondAge === 8 ? ' active-outline' : ''}`}
                  onClick={() => setSecondAge(8)}
                >
                  Early (8 yr)
                </button>
                <button
                  type="button"
                  className={`secondary-btn compact-btn${secondAge === 15 ? ' active-outline' : ''}`}
                  onClick={() => setSecondAge(15)}
                >
                  Pre-manifest (15 yr)
                </button>
                <button
                  type="button"
                  className={`secondary-btn compact-btn${secondAge === 65 ? ' active-outline' : ''}`}
                  onClick={() => setSecondAge(65)}
                >
                  Older (65 yr)
                </button>
              </div>
            </div>

            <div className="dual-chart-grid">
              {/* Left: Original Age T1 = 40 yr (Still Identical) */}
              <div className="chart-panel">
                <div className="chart-panel-head">
                  <div>
                    <span className="panel-kicker mono">EXISTING SLICE · 44 CAG AT AGE 40 YR</span>
                    <h3 className="panel-title">Still indistinguishable at age 40 yr</h3>
                  </div>
                  <span className="match-badge mono">
                    Δ = {formatZero(shatter.maxDiffT1)}
                  </span>
                </div>

                <svg
                  viewBox={`0 0 ${wDual} ${hDual}`}
                  className="chart-svg"
                  role="img"
                  aria-label="Histogram at 44 CAG age 40 years where Model A and Model B overlap identically"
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
                  <span className="legend-item mono">
                    S₄₄(40 yr): A = {(shatter.SA_T1 * 100).toFixed(2)}% · B ={' '}
                    {(shatter.SB_T1 * 100).toFixed(2)}%
                  </span>
                </div>
              </div>

              {/* Right: Added Second Age T2 (Visibly Split Apart!) */}
              <div className="chart-panel chart-panel-accent">
                <div className="chart-panel-head">
                  <div>
                    <span className="panel-kicker mono">
                      ADDED SECOND AGE · 44 CAG AT AGE {secondAge} YR
                    </span>
                    <h3 className="panel-title">
                      {secondAge === 40
                        ? 'Same age — move slider away from 40 yr!'
                        : 'Models visibly split apart!'}
                    </h3>
                  </div>
                  <span
                    className={`delta-badge mono${shatter.maxDiffT2 > 0.002 ? ' shifted' : ''}`}
                  >
                    {secondAge === 40
                      ? 'Δ = 0.00e+00'
                      : `Split at ${shatter.peakSplitCag} CAG (${shatter.peakSplitRatio.toFixed(2)}×)`}
                  </span>
                </div>

                <svg
                  viewBox={`0 0 ${wDual} ${hDual}`}
                  className="chart-svg"
                  role="img"
                  aria-label={`Histogram at 44 CAG age ${secondAge} years showing Model A and Model B visibly separating`}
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
                        {/* Side-by-side Model A (cobalt) vs Model B (vermilion) */}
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
                    <span className="swatch swatch-cobalt-solid" /> Model A (S ={' '}
                    {(shatter.SA_T2 * 100).toFixed(1)}%)
                  </span>
                  <span className="legend-item">
                    <span className="swatch swatch-verm-solid" /> Model B (S ={' '}
                    {(shatter.SB_T2 * 100).toFixed(1)}%)
                  </span>
                </div>
              </div>
            </div>

            {/* Live Theorem 2 Bisection Recovery Receipt */}
            <div className="invariance-strip shatter-strip">
              <p className="takeaway-line">
                {secondAge === 40 ? (
                  <>
                    <strong>Choose T₂ ≠ 40 yr.</strong> Two snapshots at the same age give no new
                    time signal.
                  </>
                ) : (
                  <>
                    <strong>Illusion shattered.</strong> Live 1D bisection (Theorem 2) recovers the
                    true rates and missing survival count uniquely from two ages at 44 CAG.
                  </>
                )}
              </p>
              <div className="invariance-metrics">
                <div className="metric-pill">
                  <span className="metric-pill-label">Max Hist Split at T₂</span>
                  <span className="metric-pill-val mono">
                    {(shatter.maxDiffT2 * 100).toFixed(2)} pp
                  </span>
                </div>
                <div className="metric-pill">
                  <span className="metric-pill-label">1D-Bisection Rate Err</span>
                  <span className="metric-pill-val mono">
                    {secondAge === 40 ? 'N/A' : shatter.recoveredMaxRateErr.toExponential(1)}
                  </span>
                </div>
              </div>
            </div>
          </div>
        )}
      </div>
    </section>
  );
}
