import { useMemo, useState } from 'react';
import rawData from '../data/bbbData.json';
import type { BbbWebData, ParityPoint } from '../data/types.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

const DATA = rawData as unknown as BbbWebData;

type ParityModelView = 'v3' | 'v2' | 'bio';
type ColorMode = 'regime' | 'ionization' | 'fold';
type RightPanelTab = 'noise-floor' | 'ablations' | 'tobit-shrinkage';

const REGIME_COLORS: Record<string, string> = {
  'Extreme Efflux (<-1.5)': '#C84B31',
  'Moderate Efflux (-1.5..-0.5)': '#B57B2A',
  'Passive Equilibrium (-0.5..+0.2)': '#16735B',
  'Active CNS Uptake (>+0.2)': '#2457C5',
};

const REGIME_SHORT: Record<string, string> = {
  'Extreme Efflux (<-1.5)': 'Blocked',
  'Moderate Efflux (-1.5..-0.5)': 'Moderate',
  'Passive Equilibrium (-0.5..+0.2)': 'Balanced',
  'Active CNS Uptake (>+0.2)': 'Uptake',
};

const ION_COLORS: Record<string, string> = {
  Neutral: '#16735B',
  'Strong Base (cationic)': '#2457C5',
  'Weak Base': '#6C84B5',
  'Strong Acid (anionic)': '#C84B31',
  Zwitterion: '#8D3B72',
};

const ION_SHORT: Record<string, string> = {
  Neutral: 'Neutral',
  'Strong Base (cationic)': 'Strong base',
  'Weak Base': 'Weak base',
  'Strong Acid (anionic)': 'Strong acid',
  Zwitterion: 'Both charges',
};

const FOLD_COLORS = ['#16735B', '#2457C5', '#C84B31', '#B57B2A', '#6D4C91'];

function plainModelLabel(id: string, fallback: string): string {
  const map: Record<string, string> = {
    dmpnn_2d: '2D graph network',
    rdkit_2d: '2D decision trees',
    v1_cons: '2D 5-model blend',
    leicns_eq_v2: '18-param physics formula',
    leicns_eq_v3: '21-param floor-adjusted formula',
    v2_grand6: '6-model physics baseline',
    v3_nested_headline: 'Full nested physics model',
    v3_grand6_fixed: 'Calibrated 6-model blend',
    v3_multiparadigm: 'Floor-adjusted multi-model',
    v3_core4: 'Floor-adjusted core blend',
  };
  if (id.endsWith('_ADME_ONLY')) return '3-model ADME-only baseline';
  return (
    map[id] ??
    fallback
      .replace(/\bV[123]\b/gi, '')
      .replace(/Tobit/gi, 'Floor-adjusted')
      .replace(/\s+/g, ' ')
      .trim()
  );
}

function plainStepLabel(stepId: string, fallback: string): string {
  const map: Record<string, string> = {
    'Step 0': 'Baseline physics + trees',
    'Step 1': '+ 3D molecular shapes',
    'Step 2': '+ Trained acidity (pKa)',
    'Step 3': '+ 7 barrier pump models',
    'Step 4': '+ Low-end floor model',
    'Step 5': 'Full nested blend',
  };
  return map[stepId] ?? fallback.replace(/\bV[123]\b/gi, '').trim();
}

export function BenchmarkExplorerSection() {
  const hasV3 = DATA.meta.dataStatus === 'v3_verified' && DATA.headline.v3 !== null;
  const [modelView, setModelView] = useState<ParityModelView>(hasV3 ? 'v3' : 'v2');
  const [colorMode, setColorMode] = useState<ColorMode>('regime');
  const [highlightFloor, setHighlightFloor] = useState<boolean>(true);
  const [rightTab, setRightTab] = useState<RightPanelTab>('noise-floor');
  const [showNoiseTable, setShowNoiseTable] = useState<boolean>(true);
  const [selectedPt, setSelectedPt] = useState<ParityPoint>(
    () =>
      DATA.parityPoints.find((p) => p.name === 'Verapamil') ??
      DATA.parityPoints.find((p) => p.isCensored) ??
      DATA.parityPoints[0]
  );

  const activePoints = DATA.parityPoints;
  const nf = DATA.noiseFloor;

  const getPred = (p: ParityPoint): number => {
    if (modelView === 'v3' && p.predV3 !== null) return p.predV3;
    if (modelView === 'bio') return p.predBio;
    return p.predV2;
  };

  const getColor = (p: ParityPoint): string => {
    if (highlightFloor && p.isCensored) return '#A63923';
    if (colorMode === 'regime') return REGIME_COLORS[p.regime] ?? '#47505E';
    if (colorMode === 'ionization') return ION_COLORS[p.ionClass] ?? '#47505E';
    return FOLD_COLORS[p.fold % FOLD_COLORS.length];
  };

  const activeHeadline = useMemo(() => {
    if (modelView === 'v3' && DATA.headline.v3) {
      return {
        r2: DATA.headline.v3.r2,
        rmse: DATA.headline.v3.rmse,
        rho: DATA.headline.v3.spearman_rho ?? DATA.headline.v2.spearmanRho,
        within3x: DATA.headline.v3.within_3fold_pct ?? DATA.headline.v2.within3x,
      };
    }
    if (modelView === 'bio') {
      return {
        r2: DATA.headline.biophysicalEq.r2,
        rmse: DATA.headline.biophysicalEq.rmse,
        rho: DATA.headline.biophysicalEq.spearmanRho,
        within3x: DATA.headline.biophysicalEq.within3x,
      };
    }
    return {
      r2: DATA.headline.v2.r2,
      rmse: DATA.headline.v2.rmse,
      rho: DATA.headline.v2.spearmanRho,
      within3x: DATA.headline.v2.within3x,
    };
  }, [modelView]);

  // SVG Parity geometry (540 x 360)
  const W = 540;
  const H = 360;
  const padL = 52;
  const padR = 18;
  const padT = 18;
  const padB = 42;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const minVal = -3.0;
  const maxVal = 1.8;

  const toX = (v: number) => padL + ((Math.max(minVal, Math.min(maxVal, v)) - minVal) / (maxVal - minVal)) * plotW;
  const toY = (v: number) => padT + ((maxVal - Math.max(minVal, Math.min(maxVal, v))) / (maxVal - minVal)) * plotH;

  const log3 = Math.log10(3);
  const ticks = [-3, -2, -1, 0, 1];

  const legendItems =
    colorMode === 'regime'
      ? Object.entries(REGIME_COLORS).map(([k, c]) => [REGIME_SHORT[k] ?? k, c] as [string, string])
      : colorMode === 'ionization'
        ? Object.entries(ION_COLORS).map(([k, c]) => [ION_SHORT[k] ?? k, c] as [string, string])
        : FOLD_COLORS.map((c, i) => [`Fold ${i}`, c] as [string, string]);

  const activeR2 = hasV3 && DATA.headline.v3 ? DATA.headline.v3.r2 : DATA.headline.v2.r2;
  const explainedPct = Math.max(0, Math.min(100, activeR2 * 100));
  const noisePct = nf.labNoiseSharePct;
  const gapPct = Math.max(0, 100 - explainedPct - noisePct);

  const selPred = getPred(selectedPt);
  const selErr = selPred - selectedPt.yTrue;
  const selFoldErr = 10 ** Math.abs(selErr);

  return (
    <section id="benchmarks" className="band-section">
      <div className="container">
        <div className="section-header-row">
          <div className="section-heading-stack">
            <h2 className="section-title">
              Prediction accuracy{' '}
              <InfoTooltip
                ariaLabel="How new chemical family cross-validation works"
                content={`Every dot is a drug tested on a chemical family the model never saw during training (maximum fingerprint similarity ${DATA.meta.maxPrimaryCrossFoldTanimoto.toFixed(3)} ≤ 0.40 across all ${DATA.meta.nWtRat} drugs). All targets are genuine free brain-to-blood ratios—no total-brain or yes/no proxy labels. Click any dot to inspect its measured versus predicted value.`}
              />
            </h2>
          </div>
        </div>

        <div className="bench-grid">
          {/* Left Plate: Interactive Parity Plot */}
          <div className="plate">
            <div className="controls-strip">
              <div className="control-cluster">
                <div className="mini-tab-row" role="tablist" aria-label="Select model">
                  {hasV3 && (
                    <button
                      type="button"
                      role="tab"
                      aria-selected={modelView === 'v3'}
                      className={`mini-tab${modelView === 'v3' ? ' active' : ''}`}
                      onClick={() => setModelView('v3')}
                    >
                      Full Model
                    </button>
                  )}
                  <button
                    type="button"
                    role="tab"
                    aria-selected={modelView === 'v2'}
                    className={`mini-tab${modelView === 'v2' ? ' active' : ''}`}
                    onClick={() => setModelView('v2')}
                  >
                    Baseline
                  </button>
                  <button
                    type="button"
                    role="tab"
                    aria-selected={modelView === 'bio'}
                    className={`mini-tab${modelView === 'bio' ? ' active' : ''}`}
                    onClick={() => setModelView('bio')}
                  >
                    {DATA.headline.biophysicalEq.nParams}-Param Eq.
                  </button>
                </div>
              </div>

              <div className="control-cluster">
                <div className="mini-tab-row" role="tablist" aria-label="Color scatter points by">
                  {(['regime', 'ionization', 'fold'] as const).map((m) => (
                    <button
                      key={m}
                      type="button"
                      role="tab"
                      aria-selected={colorMode === m}
                      className={`mini-tab${colorMode === m ? ' active' : ''}`}
                      onClick={() => setColorMode(m)}
                    >
                      {m === 'regime' ? 'Access' : m === 'ionization' ? 'Charge' : 'Fold'}
                    </button>
                  ))}
                </div>
              </div>

              <label className="inline-check">
                <input
                  type="checkbox"
                  checked={highlightFloor}
                  onChange={(e) => setHighlightFloor(e.target.checked)}
                />
                <span>Floor ({nf.nFloorRows})</span>
                <InfoTooltip
                  align="right"
                  ariaLabel="What the 9 low-end floor drugs are"
                  content={`Nine drugs from a single public study (ChEMBL ${nf.floorOriginDoc}) all report the exact same low value of 0.0018 (−2.74 log units), hinting at a lab measurement floor. Because the raw records use '=' rather than '<', we evaluate floor-adjusted modeling separately so nothing is assumed.`}
                />
              </label>
            </div>

            <div className="parity-stats-row mono">
              <span>
                <strong>R²</strong> {activeHeadline.r2.toFixed(3)}
              </span>
              <span>
                <strong>RMSE</strong> {activeHeadline.rmse.toFixed(3)}
              </span>
              <span>
                <strong>ρ</strong> {activeHeadline.rho.toFixed(3)}
              </span>
              <span>
                <strong>3×</strong> {activeHeadline.within3x.toFixed(1)}%
              </span>
            </div>

            <div className="svg-chart-wrap">
              <svg
                className="responsive-svg"
                viewBox={`0 0 ${W} ${H}`}
                role="img"
                aria-label="Measured versus predicted brain-to-blood ratio scatter plot for 663 rat drugs"
              >
                <rect x={padL} y={padT} width={plotW} height={plotH} fill="#FBF9F5" stroke="#DFDDD5" />

                {ticks.map((t) => (
                  <g key={t}>
                    <line x1={toX(t)} y1={padT} x2={toX(t)} y2={padT + plotH} stroke="#EAE7DF" strokeWidth="1" />
                    <line x1={padL} y1={toY(t)} x2={padL + plotW} y2={toY(t)} stroke="#EAE7DF" strokeWidth="1" />
                    <text
                      x={toX(t)}
                      y={padT + plotH + 15}
                      textAnchor="middle"
                      fill="#646E7D"
                      fontSize="10"
                      fontFamily="JetBrains Mono, monospace"
                    >
                      {t > 0 ? `+${t}` : t}
                    </text>
                    <text
                      x={padL - 8}
                      y={toY(t) + 3.5}
                      textAnchor="end"
                      fill="#646E7D"
                      fontSize="10"
                      fontFamily="JetBrains Mono, monospace"
                    >
                      {t > 0 ? `+${t}` : t}
                    </text>
                  </g>
                ))}

                <line
                  x1={toX(-2.7447)}
                  y1={padT}
                  x2={toX(-2.7447)}
                  y2={padT + plotH}
                  stroke="#C84B31"
                  strokeWidth="1"
                  strokeDasharray="3 3"
                  opacity="0.7"
                />
                <text
                  x={toX(-2.7447) + 4}
                  y={padT + 13}
                  fill="#A63923"
                  fontSize="9"
                  fontFamily="JetBrains Mono, monospace"
                >
                  Floor −2.7447
                </text>

                <polygon
                  points={`${toX(minVal)},${toY(minVal + log3)} ${toX(maxVal - log3)},${toY(maxVal)} ${toX(maxVal)},${toY(maxVal)} ${toX(maxVal)},${toY(maxVal - log3)} ${toX(minVal + log3)},${toY(minVal)} ${toX(minVal)},${toY(minVal)}`}
                  fill="#16735B"
                  opacity="0.06"
                />
                <line
                  x1={toX(minVal)}
                  y1={toY(minVal + log3)}
                  x2={toX(maxVal - log3)}
                  y2={toY(maxVal)}
                  stroke="#16735B"
                  strokeWidth="1"
                  strokeDasharray="4 4"
                  opacity="0.55"
                />
                <line
                  x1={toX(minVal + log3)}
                  y1={toY(minVal)}
                  x2={toX(maxVal)}
                  y2={toY(maxVal - log3)}
                  stroke="#16735B"
                  strokeWidth="1"
                  strokeDasharray="4 4"
                  opacity="0.55"
                />
                <line
                  x1={toX(minVal)}
                  y1={toY(minVal)}
                  x2={toX(maxVal)}
                  y2={toY(maxVal)}
                  stroke="#14181F"
                  strokeWidth="1.25"
                  opacity="0.7"
                />

                {activePoints.map((pt) => {
                  const cx = toX(pt.yTrue);
                  const cy = toY(getPred(pt));
                  const isSel = pt.ik14 === selectedPt.ik14;
                  const fill = getColor(pt);
                  if (highlightFloor && pt.isCensored) {
                    return (
                      <rect
                        key={pt.ik14}
                        x={cx - (isSel ? 5 : 3.5)}
                        y={cy - (isSel ? 5 : 3.5)}
                        width={isSel ? 10 : 7}
                        height={isSel ? 10 : 7}
                        fill={fill}
                        stroke="#14181F"
                        strokeWidth={isSel ? 1.8 : 0.9}
                        opacity="0.92"
                        style={{ cursor: 'pointer' }}
                        onClick={() => setSelectedPt(pt)}
                      >
                        <title>{`${pt.name} (0.0018 floor): measured ${pt.yTrue}, predicted ${getPred(pt)}`}</title>
                      </rect>
                    );
                  }
                  return (
                    <circle
                      key={pt.ik14}
                      cx={cx}
                      cy={cy}
                      r={isSel ? 5.2 : 2.7}
                      fill={fill}
                      stroke={isSel ? '#14181F' : 'none'}
                      strokeWidth={isSel ? 1.8 : 0}
                      opacity={isSel ? 1 : 0.72}
                      style={{ cursor: 'pointer' }}
                      onClick={() => setSelectedPt(pt)}
                    >
                      <title>{`${pt.name}: measured ${pt.yTrue}, predicted ${getPred(pt)}`}</title>
                    </circle>
                  );
                })}

                <text
                  x={padL + plotW / 2}
                  y={H - 6}
                  textAnchor="middle"
                  fill="#47505E"
                  fontSize="10.5"
                  fontFamily="IBM Plex Sans, sans-serif"
                >
                  Measured (log₁₀)
                </text>
                <text
                  x={14}
                  y={padT + plotH / 2}
                  textAnchor="middle"
                  fill="#47505E"
                  fontSize="10.5"
                  fontFamily="IBM Plex Sans, sans-serif"
                  transform={`rotate(-90 14 ${padT + plotH / 2})`}
                >
                  Predicted (log₁₀)
                </text>
              </svg>
            </div>

            <div className="legend-row">
              {legendItems.map(([label, color]) => (
                <span key={label} className="legend-item">
                  <span className="legend-dot" style={{ background: color }} />
                  <span>{label}</span>
                </span>
              ))}
            </div>

            <div className="inspector-strip">
              <div className="inspector-top">
                <div className="plate-title-with-tip">
                  <span className="inspector-name">{selectedPt.name}</span>
                  {selectedPt.isCensored && <span className="tag-badge tag-vermilion">Floor</span>}
                  <InfoTooltip
                    align="left"
                    ariaLabel={`Chemical details for ${selectedPt.name}`}
                    content={`Core chemical ID: ${selectedPt.ik14}. Test fold ${selectedPt.fold}, charge type: ${ION_SHORT[selectedPt.ionClass] ?? selectedPt.ionClass}, measured ${selectedPt.nMeas} time(s) in rats (molecular weight ${selectedPt.mw ?? '—'}, fat affinity cLogP ${selectedPt.clogp ?? '—'}).`}
                  />
                </div>
                <span className="mono" style={{ fontSize: 12 }}>
                  Measured <strong>{(10 ** selectedPt.yTrue).toFixed(3)}</strong> · Pred{' '}
                  <strong>{(10 ** selPred).toFixed(3)}</strong> ·{' '}
                  <strong className={selFoldErr <= 3 ? 'pine-val' : 'risk-val'}>{selFoldErr.toFixed(2)}×</strong>
                </span>
              </div>
            </div>
          </div>

          {/* Right Plate: Lab Noise / Models / Low-End Floor */}
          <div className="plate">
            <div className="plate-head-row">
              <div className="mini-tab-row" role="tablist" aria-label="Select analysis view">
                <button
                  type="button"
                  role="tab"
                  aria-selected={rightTab === 'noise-floor'}
                  className={`mini-tab${rightTab === 'noise-floor' ? ' active' : ''}`}
                  onClick={() => setRightTab('noise-floor')}
                >
                  Lab noise
                </button>
                <button
                  type="button"
                  role="tab"
                  aria-selected={rightTab === 'ablations'}
                  className={`mini-tab${rightTab === 'ablations' ? ' active' : ''}`}
                  onClick={() => setRightTab('ablations')}
                >
                  Models
                </button>
                <button
                  type="button"
                  role="tab"
                  aria-selected={rightTab === 'tobit-shrinkage'}
                  className={`mini-tab${rightTab === 'tobit-shrinkage' ? ' active' : ''}`}
                  onClick={() => setRightTab('tobit-shrinkage')}
                >
                  Low-end floor
                </button>
              </div>
            </div>

            {rightTab === 'noise-floor' && (
              <div className="panel-stack">
                <div className="proof-callout">
                  <div className="plate-title-with-tip">
                    <span className="proof-title mono">TARGET VS. LAB NOISE</span>
                    <InfoTooltip
                      align="right"
                      ariaLabel="How error targets connect to R squared and lab noise"
                      content={`On these ${nf.nWtRat} drugs (data spread SD = ${nf.stdY.toFixed(3)}), error and R² are tied by one exact formula: reaching error ≤ 0.42 mathematically requires R² ≥ ${nf.r2RequiredForRmse042.toFixed(3)}. Meanwhile, repeat rat measurements across separate labs (${nf.primaryDedupNCompounds} drugs after removing copied records) vary by ±${nf.primaryDedupSigma.toFixed(3)} log units, capping maximum R² near ${nf.r2AssayCeilingWeighted.toFixed(2)}.`}
                    />
                  </div>
                  <div className="proof-grid">
                    <div className="proof-stat">
                      <span className="proof-k">Error ≤ 0.42</span>
                      <span className="proof-v mono risk-val">R²≥{nf.r2RequiredForRmse042.toFixed(3)}</span>
                    </div>
                    <div className="proof-stat">
                      <span className="proof-k">R² ≥ 0.52</span>
                      <span className="proof-v mono pine-val">Err≤{nf.rmseRequiredForR2052.toFixed(3)}</span>
                    </div>
                    <div className="proof-stat">
                      <span className="proof-k">Lab noise cap</span>
                      <span className="proof-v mono cobalt-val">R²≤{nf.r2AssayCeilingWeighted.toFixed(3)}</span>
                    </div>
                  </div>
                </div>

                <div className="var-decomp-box">
                  <div className="var-decomp-head">
                    <span className="plate-title">Error breakdown</span>
                    <button
                      type="button"
                      className="table-expand-btn"
                      aria-expanded={showNoiseTable}
                      onClick={() => setShowNoiseTable((v) => !v)}
                    >
                      {showNoiseTable ? 'Hide table ↑' : '4 checks ↓'}
                    </button>
                  </div>
                  <div className="stacked-bar" aria-label="Variance breakdown bar">
                    <div
                      className="stacked-seg seg-pine"
                      style={{ width: `${explainedPct.toFixed(1)}%` }}
                      title={`Model explained variance: ${explainedPct.toFixed(1)}%`}
                    >
                      {explainedPct.toFixed(1)}%
                    </div>
                    <div
                      className="stacked-seg seg-neutral"
                      style={{ width: `${gapPct.toFixed(1)}%` }}
                      title={`Unexplained biology and novel-drug gap: ${gapPct.toFixed(1)}%`}
                    >
                      {gapPct.toFixed(1)}%
                    </div>
                    <div
                      className="stacked-seg seg-vermilion"
                      style={{ width: `${noisePct.toFixed(1)}%` }}
                      title={`Empirical deduplicated rat lab-to-lab replicate noise: ${noisePct.toFixed(1)}%`}
                    >
                      {noisePct.toFixed(1)}%
                    </div>
                  </div>
                  <div className="legend-row">
                    <span className="legend-item">
                      <span className="legend-dot" style={{ background: '#16735B' }} />
                      Explained
                    </span>
                    <span className="legend-item">
                      <span className="legend-dot" style={{ background: '#C7C4B8' }} />
                      Remaining gap
                    </span>
                    <span className="legend-item">
                      <span className="legend-dot" style={{ background: '#C84B31' }} />
                      Lab noise
                    </span>
                  </div>
                </div>

                {showNoiseTable && (
                  <div className="table-scroll">
                    <table className="data-table">
                      <thead>
                        <tr>
                          <th>
                            <span className="plate-title-with-tip">
                              <span>Repeat-lab check</span>
                              <InfoTooltip
                                align="left"
                                ariaLabel="How rat lab-to-lab measurement noise is estimated"
                                content={`Four independent checks of how much rat measurements vary when different labs test the exact same drug (after removing duplicate transcriptions): across sources (${nf.primaryDedupNCompounds} drugs), across papers (${nf.dedupCrossDocNCompounds} drugs), the 2021 Sato study (${nf.dedupSatoNonCopyN} pairs), and ChEMBL vs. published papers (${nf.dedupChemblLitNonCopyN} pairs).`}
                              />
                            </span>
                          </th>
                          <th className="num">Lab spread</th>
                          <th className="num">Max R²</th>
                        </tr>
                      </thead>
                      <tbody>
                        <tr>
                          <td>Across sources</td>
                          <td className="num mono">{nf.primaryDedupSigma.toFixed(4)}</td>
                          <td className="num mono">{nf.r2AssayCeilingWeighted.toFixed(4)}</td>
                        </tr>
                        <tr>
                          <td>Across papers</td>
                          <td className="num mono">{nf.dedupCrossDocSigma.toFixed(4)}</td>
                          <td className="num mono">{nf.dedupCrossDocR2Max.toFixed(4)}</td>
                        </tr>
                        <tr>
                          <td>Sato rat study</td>
                          <td className="num mono">{nf.dedupSatoSigmaIid.toFixed(4)}</td>
                          <td className="num mono">{nf.dedupSatoR2MaxIid.toFixed(4)}</td>
                        </tr>
                        <tr>
                          <td>Database vs. papers</td>
                          <td className="num mono">{nf.dedupChemblLitSigmaIid.toFixed(4)}</td>
                          <td className="num mono">{nf.dedupChemblLitR2MaxIid.toFixed(4)}</td>
                        </tr>
                      </tbody>
                    </table>
                  </div>
                )}
              </div>
            )}

            {rightTab === 'ablations' && (
              <div className="panel-stack">
                <div className="table-scroll">
                  <table className="data-table">
                    <thead>
                      <tr>
                        <th>Model (N={nf.nWtRat})</th>
                        <th className="num">R²</th>
                        <th className="num">RMSE</th>
                        <th className="num">3× %</th>
                      </tr>
                    </thead>
                    <tbody>
                      {DATA.modelBenchmarks.map((m) => (
                        <tr key={m.id} className={m.family === 'V3' || m.id === 'v2_grand6' ? 'highlight-row' : ''}>
                          <td>
                            <span className="table-primary">
                              {plainModelLabel(m.id, m.label)}
                            </span>
                          </td>
                          <td className="num mono bold-ink">{m.r2.toFixed(4)}</td>
                          <td className="num mono">{m.rmse.toFixed(4)}</td>
                          <td className="num mono">{m.within3x !== null ? `${m.within3x.toFixed(1)}%` : '—'}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>

                <div>
                  <div className="plate-title" style={{ marginBottom: 8 }}>
                    Step-by-step physics gains
                  </div>
                  <div className="bar-list">
                    {DATA.v3StepAblations.length > 0
                      ? DATA.v3StepAblations.map((ab) => {
                          const pct = Math.min(100, Math.max(0, (ab.r2 / 0.6) * 100));
                          return (
                            <div key={ab.stepId} className="bar-row">
                              <div className="bar-row-head">
                                <span className="bar-label">
                                  {plainStepLabel(ab.stepId, ab.label)}
                                </span>
                                <span className="mono bar-val">
                                  R² {ab.r2.toFixed(3)} · floor {ab.floorRmse.toFixed(2)}
                                </span>
                              </div>
                              <div className="bar-track">
                                <div className="bar-fill fill-pine" style={{ width: `${pct.toFixed(1)}%` }} />
                              </div>
                            </div>
                          );
                        })
                      : DATA.modalityAblations.map((ab) => {
                          const pct = Math.min(100, Math.max(0, (ab.r2 / 0.6) * 100));
                          return (
                            <div key={ab.key} className="bar-row">
                              <div className="bar-row-head">
                                <span className="bar-label">{plainModelLabel(ab.key, ab.label)}</span>
                                <span className="mono bar-val">R² {ab.r2.toFixed(4)}</span>
                              </div>
                              <div className="bar-track">
                                <div className="bar-fill fill-pine" style={{ width: `${pct.toFixed(1)}%` }} />
                              </div>
                            </div>
                          );
                        })}
                  </div>
                </div>

                <div className="fold-strip">
                  {DATA.perFold.map((f) => {
                    const m = f.v3 ?? f.v2;
                    return (
                      <div key={f.fold} className="fold-cell">
                        <span className="mono muted-num">Fold {f.fold} ({f.n})</span>
                        <span className={`mono bold ${m.r2 >= 0.52 ? 'pine-val' : ''}`}>R² {m.r2.toFixed(3)}</span>
                        <span className="mono muted-num">{m.rmse.toFixed(3)}</span>
                      </div>
                    );
                  })}
                </div>
              </div>
            )}

            {rightTab === 'tobit-shrinkage' && (
              <div className="panel-stack">
                <div className="proof-callout">
                  <div className="plate-title-with-tip">
                    <span className="proof-title mono">LOW-END FLOOR ADJUSTMENT ({nf.nFloorRows} DRUGS)</span>
                    <InfoTooltip
                      align="right"
                      ariaLabel="How low-end floor adjustment reduces extreme prediction error"
                      content={`All ${nf.nFloorRows} drugs pinned at 0.0018 come from a single study (${nf.floorOriginDoc}) where the exact detection floor was not flagged in metadata. Accounting for that possible floor trims error on those 9 drugs from ${nf.floorV2Rmse.toFixed(3)} to ${(nf.floorV3Rmse ?? nf.floorV2Rmse).toFixed(3)} and brings the overall spread of predictions (${(nf.v3PredStd ?? nf.v2PredStd).toFixed(3)}) closer to the real lab spread (${nf.stdY.toFixed(3)}).`}
                    />
                  </div>
                  <div className="proof-grid">
                    <div className="proof-stat">
                      <span className="proof-k">Floor error</span>
                      <span className="proof-v mono pine-val">
                        {nf.floorV2Rmse.toFixed(3)} → {(nf.floorV3Rmse ?? nf.floorV2Rmse).toFixed(3)}
                      </span>
                    </div>
                    <div className="proof-stat">
                      <span className="proof-k">Pred. spread</span>
                      <span className="proof-v mono cobalt-val">
                        {nf.v2PredStd.toFixed(3)} → {(nf.v3PredStd ?? nf.l2OptimalPredStdV2).toFixed(3)}
                      </span>
                    </div>
                    <div className="proof-stat">
                      <span className="proof-k">Real spread</span>
                      <span className="proof-v mono">{nf.stdY.toFixed(3)}</span>
                    </div>
                  </div>
                </div>

                {nf.regimeV2vsV3 && (
                  <div className="table-scroll">
                    <table className="data-table">
                      <thead>
                        <tr>
                          <th>Brain access</th>
                          <th className="num">Drugs</th>
                          <th className="num">Earlier err</th>
                          <th className="num">Updated err</th>
                          <th className="num">Within 3×</th>
                        </tr>
                      </thead>
                      <tbody>
                        {Object.entries(nf.regimeV2vsV3).map(([label, row]) => (
                          <tr key={label}>
                            <td>{REGIME_SHORT[label] ?? label}</td>
                            <td className="num mono">{row.n}</td>
                            <td className="num mono">{row.v2.rmse.toFixed(4)}</td>
                            <td className={`num mono bold-ink ${row.delta_rmse < 0 ? 'pine-val' : ''}`}>
                              {row.v3.rmse.toFixed(4)}
                            </td>
                            <td className="num mono">{row.v3.within_3fold_pct.toFixed(1)}%</td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                )}
              </div>
            )}
          </div>
        </div>

        {/* Uncertainty-Weighted Physics Blending on Unfamiliar Polar Drugs */}
        <div className="plate" style={{ marginTop: '14px' }}>
          <div className="controls-strip" style={{ marginBottom: '10px' }}>
            <div className="plate-title-with-tip">
              <h3 className="plate-title">Unfamiliar Polar Drugs: Uncertainty-Weighted Physics Blending</h3>
              <InfoTooltip
                align="right"
                ariaLabel="About inverse-variance physics blending on the Martins polar holdout"
                content="On unfamiliar polar molecules held out from training (Martins Polar split), a fixed mix of physics and machine learning drifts when ensemble disagreement spikes. Weighting membrane physics and ML per drug by inverse variance (w ∝ σ⁻²) shifts trust back toward physics and cuts prediction error by 17.78% versus fixed-weight blending—part of a +15.72% average reduction across five cross-domain holdouts."
              />
            </div>
            <span className="mono muted-num">w ∝ σ⁻² · Martins Polar</span>
          </div>

          <div className="bar-list">
            <div className="bar-row">
              <div className="bar-row-head">
                <span className="bar-label">Uncertainty-weighted physics + ML</span>
                <span className="mono bar-val pine-val">−17.78% error vs. fixed blend</span>
              </div>
              <div className="bar-track">
                <div className="bar-fill fill-pine" style={{ width: '82.2%' }} />
              </div>
            </div>
            <div className="bar-row">
              <div className="bar-row-head">
                <span className="bar-label">Fixed-weight blend baseline</span>
                <span className="mono bar-val">100% baseline error</span>
              </div>
              <div className="bar-track">
                <div className="bar-fill" style={{ width: '100%', background: '#B8B5AA' }} />
              </div>
            </div>
          </div>
        </div>
      </div>
    </section>
  );
}
