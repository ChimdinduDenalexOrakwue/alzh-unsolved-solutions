import { useEffect, useMemo, useState } from 'react';
import { simulateLeiCns, type LeiCnsInput } from '../data/leicnsMath.ts';
import type { LeiCnsPreset } from '../data/types.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

export const LEICNS_PRESETS: LeiCnsPreset[] = [
  {
    id: 'diazepam',
    label: 'Diazepam',
    subtitle: 'Crosses freely; spinal fluid matches brain tissue',
    kpuuBrain: 1.07,
    psBbbMlH: 220,
    fuPlasma: 0.02,
    fuBrain: 0.02,
    kpuuCellPh: 1.0,
    bcsfbEffluxRatio: 0.15,
    targetKiNm: 5,
    cmaxTotalPlasmaNm: 500,
  },
  {
    id: 'verapamil',
    label: 'Verapamil',
    subtitle: 'Pumped out by P-gp; spinal fluid reads ~2.7× higher than brain tissue',
    kpuuBrain: 0.053,
    psBbbMlH: 150,
    fuPlasma: 0.10,
    fuBrain: 0.03,
    kpuuCellPh: 1.5,
    bcsfbEffluxRatio: 0.15,
    targetKiNm: 10,
    cmaxTotalPlasmaNm: 500,
  },
  {
    id: 'loperamide',
    label: 'Loperamide',
    subtitle: 'Strongly pumped out by P-gp (brain ratio 0.007)',
    kpuuBrain: 0.007,
    psBbbMlH: 130,
    fuPlasma: 0.05,
    fuBrain: 0.015,
    kpuuCellPh: 1.4,
    bcsfbEffluxRatio: 0.15,
    targetKiNm: 3,
    cmaxTotalPlasmaNm: 300,
  },
  {
    id: 'donepezil',
    label: 'Donepezil',
    subtitle: "Approved Alzheimer's medicine actively carried into the brain",
    kpuuBrain: 1.65,
    psBbbMlH: 160,
    fuPlasma: 0.05,
    fuBrain: 0.04,
    kpuuCellPh: 1.8,
    bcsfbEffluxRatio: 0.15,
    targetKiNm: 8,
    cmaxTotalPlasmaNm: 250,
  },
  {
    id: 'atorvastatin',
    label: 'Atorvastatin',
    subtitle: "Failed Phase 3 Alzheimer's trial; blocked by P-gp, BCRP, and OAT3 pumps",
    kpuuBrain: 0.011,
    psBbbMlH: 60,
    fuPlasma: 0.02,
    fuBrain: 0.02,
    kpuuCellPh: 0.55,
    bcsfbEffluxRatio: 0.15,
    targetKiNm: 4,
    cmaxTotalPlasmaNm: 400,
  },
];

interface LeiCnsPkSectionProps {
  externalPreset: LeiCnsPreset | null;
}

export function LeiCnsPkSection({ externalPreset }: LeiCnsPkSectionProps) {
  const [activePresetId, setActivePresetId] = useState<string>('verapamil');
  const [customLabel, setCustomLabel] = useState<string | null>(null);
  const [species, setSpecies] = useState<'human' | 'rat'>('human');
  const [dosingMode, setDosingMode] = useState<'oral' | 'infusion'>('oral');
  const [logScale, setLogScale] = useState<boolean>(false);

  const [log10Kpuu, setLog10Kpuu] = useState<number>(Math.log10(0.053));
  const [psBbb, setPsBbb] = useState<number>(150);
  const [fuPlasma, setFuPlasma] = useState<number>(0.10);
  const [fuBrain, setFuBrain] = useState<number>(0.03);
  const [kpuuCellPh, setKpuuCellPh] = useState<number>(1.5);
  const [bcsfbEffRatio, setBcsfbEffRatio] = useState<number>(0.15);
  const [targetKiNm, setTargetKiNm] = useState<number>(10);
  const [cmaxNm, setCmaxNm] = useState<number>(500);

  const applyPreset = (p: LeiCnsPreset, isExternal = false) => {
    setActivePresetId(p.id);
    setCustomLabel(isExternal ? p.label : null);
    setLog10Kpuu(Math.log10(Math.max(0.003, Math.min(5.0, p.kpuuBrain))));
    setPsBbb(p.psBbbMlH);
    setFuPlasma(p.fuPlasma);
    setFuBrain(p.fuBrain);
    setKpuuCellPh(p.kpuuCellPh);
    setBcsfbEffRatio(p.bcsfbEffluxRatio);
    setTargetKiNm(p.targetKiNm);
    setCmaxNm(p.cmaxTotalPlasmaNm);
  };

  useEffect(() => {
    if (externalPreset) {
      applyPreset(externalPreset, true);
    }
  }, [externalPreset]);

  const kpuuBrain = 10 ** log10Kpuu;

  const simInput: LeiCnsInput = useMemo(
    () => ({
      species,
      kpuuBrain,
      psBbbMlH: species === 'rat' ? psBbb / 800 : psBbb,
      fuPlasma,
      fuBrain,
      kpuuCellPh,
      bcsfbEffluxRatio: bcsfbEffRatio,
      dosingMode,
      cmaxTotalPlasmaNm: cmaxNm,
      targetKiNm,
      durationH: 24,
    }),
    [species, kpuuBrain, psBbb, fuPlasma, fuBrain, kpuuCellPh, bcsfbEffRatio, dosingMode, cmaxNm, targetKiNm]
  );

  const sim = useMemo(() => simulateLeiCns(simInput), [simInput]);

  // SVG 1: Concentration-Time Profile (560 x 240)
  const W = 560;
  const H = 240;
  const padL = 54;
  const padR = 16;
  const padT = 16;
  const padB = 34;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  const maxConc = Math.max(1, ...sim.cuPlasma, ...sim.cuEcf, ...sim.cuIcf, ...sim.cuCsf);

  const toX = (t: number) => padL + (t / 24) * plotW;
  const toYConc = (c: number) => {
    if (logScale) {
      const lo = -2;
      const hi = Math.max(1, Math.ceil(Math.log10(maxConc * 1.15)));
      const lc = Math.log10(Math.max(10 ** lo, c));
      return padT + ((hi - lc) / (hi - lo)) * plotH;
    }
    return padT + ((maxConc * 1.12 - Math.max(0, c)) / (maxConc * 1.12)) * plotH;
  };

  const makePath = (vals: number[], yMap: (v: number) => number) =>
    `M ${sim.times.map((t, i) => `${toX(t).toFixed(1)},${yMap(vals[i]).toFixed(1)}`).join(' L ')}`;

  // SVG 2: Receptor Occupancy (560 x 170)
  const H2 = 170;
  const plotH2 = H2 - padT - padB;
  const toYRo = (pct: number) => padT + ((100 - Math.max(0, Math.min(100, pct))) / 100) * plotH2;

  const transportDirection =
    sim.clUptakeMlH > 0.01
      ? 'Carried in'
      : sim.clEffluxMlH > 0.01
        ? 'Pumped out'
        : 'Balanced';

  return (
    <section id="leicns-pk" className="band-section band-tinted">
      <div className="container">
        <div className="section-header-row">
          <div className="section-heading-stack">
            <h2 className="section-title">
              Brain level simulator{' '}
              <InfoTooltip
                ariaLabel="How the 5-compartment brain transport simulator works"
                content="A 5-compartment math model (LeiCNS-PK3.0) tracking how free medicine moves over 24 hours between blood, brain fluid, brain cells, and spinal fluid. Because the spinal-fluid boundary lacks the main P-gp exit pumps found on brain capillaries, spinal taps can overestimate true brain drug levels on pumped-out medicines."
              />
            </h2>
          </div>
        </div>

        {/* Drug Presets Bar */}
        <div className="preset-bar" role="group" aria-label="Drug presets">
          {LEICNS_PRESETS.map((p) => (
            <button
              key={p.id}
              type="button"
              title={p.subtitle}
              className={`preset-btn${activePresetId === p.id ? ' active' : ''}`}
              onClick={() => applyPreset(p, false)}
            >
              <span className="preset-name">{p.label}</span>
              <span className="preset-sub mono">{p.kpuuBrain}</span>
            </button>
          ))}
        </div>

        {customLabel && (
          <div className="custom-loaded-banner mono">
            Loaded: <strong>{customLabel}</strong>
          </div>
        )}

        <div className="leicns-grid">
          {/* Left Controls Plate */}
          <div className="plate">
            <div className="controls-strip" style={{ marginBottom: 14 }}>
              <div className="mini-tab-row" role="group" aria-label="Select species">
                {(['human', 'rat'] as const).map((sp) => (
                  <button
                    key={sp}
                    type="button"
                    className={`mini-tab${species === sp ? ' active' : ''}`}
                    onClick={() => setSpecies(sp)}
                  >
                    {sp === 'human' ? 'Human' : 'Rat'}
                  </button>
                ))}
              </div>
              <div className="mini-tab-row" role="group" aria-label="Select dosing mode">
                {(['oral', 'infusion'] as const).map((dm) => (
                  <button
                    key={dm}
                    type="button"
                    className={`mini-tab${dosingMode === dm ? ' active' : ''}`}
                    onClick={() => setDosingMode(dm)}
                  >
                    {dm === 'oral' ? 'Oral 24h' : 'IV Steady'}
                  </button>
                ))}
              </div>
            </div>

            <div className="slider-stack">
              <div className="slider-item">
                <div className="slider-head">
                  <label htmlFor="slider-kpuu">Brain ratio</label>
                  <span className="mono bold-ink">{kpuuBrain.toFixed(3)}</span>
                </div>
                <input
                  id="slider-kpuu"
                  type="range"
                  min={-2.5}
                  max={0.6}
                  step={0.02}
                  value={log10Kpuu}
                  onChange={(e) => {
                    setActivePresetId('custom');
                    setLog10Kpuu(Number(e.target.value));
                  }}
                />
                <div className="slider-hint mono">{transportDirection}</div>
              </div>

              <div className="slider-item">
                <div className="slider-head">
                  <span className="plate-title-with-tip">
                    <label htmlFor="slider-ps">Crossing speed</label>
                    <InfoTooltip
                      align="left"
                      ariaLabel="What crossing speed means"
                      content="How fast free medicine passively crosses the blood-brain barrier wall (in mL per hour). Faster crossing means brain levels track blood levels more quickly."
                    />
                  </span>
                  <span className="mono">{psBbb.toFixed(0)}</span>
                </div>
                <input
                  id="slider-ps"
                  type="range"
                  min={15}
                  max={350}
                  step={5}
                  value={psBbb}
                  onChange={(e) => {
                    setActivePresetId('custom');
                    setPsBbb(Number(e.target.value));
                  }}
                />
              </div>

              <div className="slider-two-col">
                <div className="slider-item">
                  <div className="slider-head">
                    <label htmlFor="slider-fup">Free blood</label>
                    <span className="mono">{fuPlasma.toFixed(2)}</span>
                  </div>
                  <input
                    id="slider-fup"
                    type="range"
                    min={0.005}
                    max={0.8}
                    step={0.005}
                    value={fuPlasma}
                    onChange={(e) => setFuPlasma(Number(e.target.value))}
                  />
                </div>
                <div className="slider-item">
                  <div className="slider-head">
                    <label htmlFor="slider-fub">Free brain</label>
                    <span className="mono">{fuBrain.toFixed(2)}</span>
                  </div>
                  <input
                    id="slider-fub"
                    type="range"
                    min={0.005}
                    max={0.8}
                    step={0.005}
                    value={fuBrain}
                    onChange={(e) => setFuBrain(Number(e.target.value))}
                  />
                </div>
              </div>

              <div className="slider-two-col">
                <div className="slider-item">
                  <div className="slider-head">
                    <label htmlFor="slider-ki">Target potency</label>
                    <span className="mono">{targetKiNm.toFixed(0)} nM</span>
                  </div>
                  <input
                    id="slider-ki"
                    type="range"
                    min={0.5}
                    max={100}
                    step={0.5}
                    value={targetKiNm}
                    onChange={(e) => setTargetKiNm(Number(e.target.value))}
                  />
                </div>
                <div className="slider-item">
                  <div className="slider-head">
                    <span className="plate-title-with-tip">
                      <label htmlFor="slider-bcsfb">Spinal pump</label>
                      <InfoTooltip
                        align="right"
                        ariaLabel="How the spinal-fluid barrier differs from the brain barrier"
                        content="How strongly the spinal-fluid barrier pumps drugs out compared with brain blood vessels. Because the spinal barrier lacks most P-gp exit pumps, spinal fluid often holds more drug than brain tissue."
                      />
                    </span>
                    <span className="mono">{(bcsfbEffRatio * 100).toFixed(0)}%</span>
                  </div>
                  <input
                    id="slider-bcsfb"
                    type="range"
                    min={0}
                    max={1}
                    step={0.05}
                    value={bcsfbEffRatio}
                    onChange={(e) => setBcsfbEffRatio(Number(e.target.value))}
                  />
                </div>
              </div>

              <div className="slider-item">
                <div className="slider-head">
                  <span className="plate-title-with-tip">
                    <label htmlFor="slider-kcell">Cell pH trap</label>
                    <InfoTooltip
                      align="left"
                      ariaLabel="How cell acidity traps basic drugs inside brain cells"
                      content="How much free drug collects inside brain cells compared with the fluid around them. Basic drugs get trapped inside slightly acidic cells (pH 7.0) and lysosomes (pH 5.0), while acids stay lower inside cells."
                    />
                  </span>
                  <span className="mono">{kpuuCellPh.toFixed(2)}×</span>
                </div>
                <input
                  id="slider-kcell"
                  type="range"
                  min={0.3}
                  max={3.5}
                  step={0.05}
                  value={kpuuCellPh}
                  onChange={(e) => setKpuuCellPh(Number(e.target.value))}
                />
              </div>
            </div>

            <div className="telemetry-grid">
              <div className="telemetry-cell">
                <span className="telemetry-k">Brain</span>
                <span className="telemetry-v mono pine-val">{sim.kpuuEcfSs.toFixed(3)}</span>
              </div>
              <div className="telemetry-cell">
                <span className="telemetry-k">Spinal</span>
                <span className="telemetry-v mono cobalt-val">{sim.kpuuCsfSs.toFixed(3)}</span>
              </div>
              <div className="telemetry-cell">
                <span className="telemetry-k plate-title-with-tip">
                  <span>Spinal/Brain</span>
                  <InfoTooltip
                    align="left"
                    ariaLabel="Why spinal fluid over-predicts brain tissue levels"
                    content={`A common clinical trial pitfall: when brain blood vessels actively pump a drug out (like verapamil or atorvastatin), a spinal tap can overestimate true brain tissue exposure by ~${sim.csfToEcfRatioSs.toFixed(1)}×—matching the ~3× gap measured in human brain studies.`}
                  />
                </span>
                <span className={`telemetry-v mono ${sim.csfToEcfRatioSs > 1.8 ? 'risk-val' : ''}`}>
                  {sim.csfToEcfRatioSs.toFixed(2)}×
                </span>
              </div>
              <div className="telemetry-cell">
                <span className="telemetry-k">Total</span>
                <span className="telemetry-v mono">{sim.kpBrainTotalSs.toFixed(2)}</span>
              </div>
            </div>
          </div>

          {/* Right Live SVG Charts Plate */}
          <div className="plate">
            <div className="plate-head-row">
              <div className="plate-title-with-tip">
                <h3 className="plate-title">Free drug levels (nM)</h3>
                <InfoTooltip
                  align="left"
                  ariaLabel="Peak free concentration and target potency reference"
                  content={`Peak free drug level in brain fluid is ${sim.peakCuEcfNm.toFixed(2)} nM. The red dashed line marks target potency (Ki = ${targetKiNm} nM), where half of target receptors are bound.`}
                />
              </div>
              <label className="inline-check">
                <input type="checkbox" checked={logScale} onChange={(e) => setLogScale(e.target.checked)} />
                <span>Log</span>
              </label>
            </div>

            <div className="svg-chart-wrap">
              <svg
                className="responsive-svg"
                viewBox={`0 0 ${W} ${H}`}
                role="img"
                aria-label="24-hour free drug concentration curves in blood, brain fluid, inside brain cells, and spinal fluid"
              >
                <rect x={padL} y={padT} width={plotW} height={plotH} fill="#FBF9F5" stroke="#DFDDD5" />
                {[0, 6, 12, 18, 24].map((hr) => (
                  <g key={hr}>
                    <line x1={toX(hr)} y1={padT} x2={toX(hr)} y2={padT + plotH} stroke="#EAE7DF" />
                    <text
                      x={toX(hr)}
                      y={padT + plotH + 15}
                      textAnchor="middle"
                      fill="#646E7D"
                      fontSize="9.5"
                      fontFamily="JetBrains Mono, monospace"
                    >
                      {hr}h
                    </text>
                  </g>
                ))}
                {[0, 0.25, 0.5, 0.75, 1].map((frac) => {
                  const y = padT + frac * plotH;
                  const val = logScale
                    ? 10 ** (Math.max(1, Math.ceil(Math.log10(maxConc * 1.15))) - frac * (Math.max(1, Math.ceil(Math.log10(maxConc * 1.15))) + 2))
                    : maxConc * 1.12 * (1 - frac);
                  return (
                    <g key={frac}>
                      <line x1={padL} y1={y} x2={padL + plotW} y2={y} stroke="#EAE7DF" />
                      <text
                        x={padL - 7}
                        y={y + 3.5}
                        textAnchor="end"
                        fill="#646E7D"
                        fontSize="9.5"
                        fontFamily="JetBrains Mono, monospace"
                      >
                        {val >= 10 ? val.toFixed(0) : val >= 1 ? val.toFixed(1) : val.toFixed(2)}
                      </text>
                    </g>
                  );
                })}

                {targetKiNm <= maxConc * 1.1 && (
                  <>
                    <line
                      x1={padL}
                      y1={toYConc(targetKiNm)}
                      x2={padL + plotW}
                      y2={toYConc(targetKiNm)}
                      stroke="#C84B31"
                      strokeDasharray="3 3"
                      strokeWidth="1"
                      opacity="0.7"
                    />
                    <text
                      x={padL + plotW - 4}
                      y={Math.max(padT + 11, toYConc(targetKiNm) - 4)}
                      textAnchor="end"
                      fill="#A63923"
                      fontSize="9"
                      fontFamily="JetBrains Mono, monospace"
                    >
                      K_i = {targetKiNm} nM
                    </text>
                  </>
                )}

                <path d={makePath(sim.cuPlasma, toYConc)} fill="none" stroke="#14181F" strokeWidth="1.6" strokeDasharray="5 3" />
                <path d={makePath(sim.cuCsf, toYConc)} fill="none" stroke="#2457C5" strokeWidth="2" />
                <path d={makePath(sim.cuIcf, toYConc)} fill="none" stroke="#B57B2A" strokeWidth="1.8" />
                <path d={makePath(sim.cuEcf, toYConc)} fill="none" stroke="#16735B" strokeWidth="2.4" />
              </svg>
            </div>

            <div className="legend-row" style={{ marginBottom: 14 }}>
              <span className="legend-item">
                <span className="legend-dot" style={{ background: '#14181F' }} />
                Blood
              </span>
              <span className="legend-item">
                <span className="legend-dot" style={{ background: '#16735B' }} />
                Brain
              </span>
              <span className="legend-item">
                <span className="legend-dot" style={{ background: '#B57B2A' }} />
                Cells
              </span>
              <span className="legend-item">
                <span className="legend-dot" style={{ background: '#2457C5' }} />
                Spinal
              </span>
            </div>

            <div className="plate-head-row">
              <div className="plate-title-with-tip">
                <h3 className="plate-title">Target binding</h3>
                <InfoTooltip
                  align="left"
                  ariaLabel="Target receptor binding in brain fluid versus spinal fluid"
                  content={`Tracks the percentage of brain target receptors bound over 24 hours. Green shows real brain tissue fluid (peaking at ${sim.peakRoEcfPct.toFixed(0)}%), while dashed blue shows what a spinal tap would suggest (${sim.peakRoCsfPct.toFixed(0)}%). Reaching the green 80% line is a common treatment goal.`}
                />
              </div>
              <span className="mono plate-meta">
                <strong className="pine-val">{sim.peakRoEcfPct.toFixed(0)}%</strong> /{' '}
                <strong className="cobalt-val">{sim.peakRoCsfPct.toFixed(0)}%</strong>
              </span>
            </div>
            <div className="svg-chart-wrap">
              <svg
                className="responsive-svg"
                viewBox={`0 0 ${W} ${H2}`}
                role="img"
                aria-label="Target binding percentage in brain fluid versus spinal fluid over 24 hours"
              >
                <rect x={padL} y={padT} width={plotW} height={plotH2} fill="#FBF9F5" stroke="#DFDDD5" />
                {[0, 50, 80, 100].map((pct) => (
                  <g key={pct}>
                    <line
                      x1={padL}
                      y1={toYRo(pct)}
                      x2={padL + plotW}
                      y2={toYRo(pct)}
                      stroke={pct === 80 ? '#16735B' : '#EAE7DF'}
                      strokeDasharray={pct === 50 || pct === 80 ? '3 3' : undefined}
                      strokeWidth={pct === 80 ? 1.25 : 1}
                      opacity={pct === 80 ? 0.7 : 1}
                    />
                    <text
                      x={padL - 7}
                      y={toYRo(pct) + 3.5}
                      textAnchor="end"
                      fill={pct === 80 ? '#16735B' : '#646E7D'}
                      fontWeight={pct === 80 ? '600' : '400'}
                      fontSize="9.5"
                      fontFamily="JetBrains Mono, monospace"
                    >
                      {pct}%
                    </text>
                  </g>
                ))}
                {[0, 6, 12, 18, 24].map((hr) => (
                  <text
                    key={hr}
                    x={toX(hr)}
                    y={padT + plotH2 + 16}
                    textAnchor="middle"
                    fill="#646E7D"
                    fontSize="9.5"
                    fontFamily="JetBrains Mono, monospace"
                  >
                    {hr}h
                  </text>
                ))}
                <path d={makePath(sim.roCsfPct, toYRo)} fill="none" stroke="#2457C5" strokeWidth="1.8" strokeDasharray="4 3" />
                <path d={makePath(sim.roEcfPct, toYRo)} fill="none" stroke="#16735B" strokeWidth="2.4" />
              </svg>
            </div>
          </div>
        </div>
      </div>
    </section>
  );
}
