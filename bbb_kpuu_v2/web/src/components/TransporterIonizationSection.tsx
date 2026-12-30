import { useMemo, useState } from 'react';
import rawData from '../data/bbbData.json';
import { hendersonHasselbalch } from '../data/leicnsMath.ts';
import type { BbbWebData, TransporterEntry } from '../data/types.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

const DATA = rawData as unknown as BbbWebData;

const PKA_PRESETS = [
  { id: 'caffeine', label: 'Caffeine', pkaAcid: 14.0, pkaBase: 0.6 },
  { id: 'donepezil', label: 'Donepezil', pkaAcid: 14.0, pkaBase: 8.9 },
  { id: 'atorvastatin', label: 'Atorvastatin', pkaAcid: 4.3, pkaBase: 0.0 },
  { id: 'gabapentin', label: 'Gabapentin', pkaAcid: 3.7, pkaBase: 10.7 },
  { id: 'midazolam', label: 'Midazolam', pkaAcid: 14.0, pkaBase: 6.2 },
];

const ION_SHORT: Record<string, string> = {
  Neutral: 'Neutral',
  'Strong Base (cationic)': 'Strong base',
  'Weak Base': 'Weak base',
  'Strong Acid (anionic)': 'Strong acid',
  Zwitterion: 'Both charges',
};

const TX_PLAIN: Record<string, { role: string; summary: string; tooltip: string }> = {
  passive: {
    role: 'Blood ↔ Brain',
    summary:
      'Neutral, low-polarity drugs slip rapidly through cell membranes, while slow polar molecules wash away with brain fluid flow.',
    tooltip:
      'Modeled using quantum water-to-solvent energies and 3D molecular shapes. Solvation energy alone correlates strongly with brain entry (r = +0.55), matching gut-wall permeability (r = +0.55).',
  },
  pgp: {
    role: 'Brain → Blood',
    summary:
      'The main blood-brain barrier exit pump, pushing out fatty, basic medicines such as verapamil, loperamide, and atorvastatin.',
    tooltip:
      'Uses 3D cryo-EM structures of human P-gp (PDB 7A69 and 6C0V) plus lab transport data. Predicted pump outflow strongly tracks lower brain entry (r = −0.58 in cell-layer tests and −0.44 in unified MDR1 tests).',
  },
  bcrp: {
    role: 'Brain → Blood',
    summary:
      'A partner exit pump working alongside P-gp that blocks flat aromatic rings and negatively charged drugs from entering brain tissue.',
    tooltip:
      'Uses the 3D cryo-EM structure of human BCRP (PDB 6ETI) and a larger panel of 2,250 unique drugs (grown from 181). Predicted BCRP outflow tracks brain exclusion closely (r = −0.53), clamping flat rings and acidic drugs.',
  },
  oat3: {
    role: 'Brain → Blood',
    summary:
      'A major negative-charge pump that clears strong acids and dual-charged drugs—such as statins and methotrexate—out of the brain.',
    tooltip:
      'Trained on 133 unique molecules tested on human OAT3, strictly isolated from test chemical families. Drives strong brain exclusion for acidic medicines and antibiotics.',
  },
  oatp1a2: {
    role: 'Bidirectional',
    summary:
      'Carrier proteins that shuttle amphiphilic acids, statins, and peptides across blood-brain barrier vessel walls.',
    tooltip:
      'Trained on 90 OATP1A2 and 267 OATP2B1 unique molecules, strictly isolated from test chemical families. Captures carrier-assisted movement across both human and rodent brain vessels.',
  },
  mrp4: {
    role: 'Brain → Blood',
    summary:
      'An energy-powered exit pump that clears negatively charged drugs and nucleotide-like molecules back into the bloodstream.',
    tooltip:
      'Trained on 646 unique molecules tested on human MRP4, strictly isolated from test chemical families. Works alongside BCRP and OAT3 to remove organic anions from brain fluid.',
  },
  oct12: {
    role: 'Blood ↔ Brain',
    summary:
      'Organic cation carriers that transport positively charged amine medicines across cell membranes.',
    tooltip:
      'Trained on 306 OCT1 and 155 OCT2 unique molecules, strictly isolated from test chemical families. Helps explain how positively charged amine drugs move across brain membranes.',
  },
  hoc: {
    role: 'Blood → Brain',
    summary:
      'An active proton-driven entry pathway that pulls basic brain medicines like donepezil to levels higher than blood.',
    tooltip:
      'Trained on 357 unique molecules across related mammalian cation transporters (reaching 0.801 scaffold ranking accuracy). Acts as a practical proxy for the active uptake system behind basic CNS medicines.',
  },
};

export function TransporterIonizationSection() {
  const [selectedTx, setSelectedTx] = useState<TransporterEntry>(DATA.transporters[1]);
  const [pkaAcid, setPkaAcid] = useState<number>(4.3);
  const [pkaBase, setPkaBase] = useState<number>(9.2);

  const ph74 = useMemo(() => hendersonHasselbalch(pkaAcid, pkaBase, 7.4), [pkaAcid, pkaBase]);

  // Titration curves across pH 2..12
  const W = 520;
  const H = 224;
  const padL = 46;
  const padR = 16;
  const padT = 22;
  const padB = 34;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const toX = (ph: number) => padL + ((ph - 2) / 10) * plotW;
  const toY = (f: number) => padT + (1 - Math.max(0, Math.min(1, f))) * plotH;

  const curves = useMemo(() => {
    const phs: number[] = [];
    for (let ph = 2; ph <= 12.001; ph += 0.1) phs.push(ph);
    const ptsN: string[] = [];
    const ptsC: string[] = [];
    const ptsA: string[] = [];
    const ptsZ: string[] = [];
    for (const ph of phs) {
      const r = hendersonHasselbalch(pkaAcid, pkaBase, ph);
      const x = toX(ph).toFixed(1);
      ptsN.push(`${x},${toY(r.fNeutral).toFixed(1)}`);
      ptsC.push(`${x},${toY(r.fCation).toFixed(1)}`);
      ptsA.push(`${x},${toY(r.fAnion).toFixed(1)}`);
      ptsZ.push(`${x},${toY(r.fZwitterion).toFixed(1)}`);
    }
    return {
      neutral: `M ${ptsN.join(' L ')}`,
      cation: `M ${ptsC.join(' L ')}`,
      anion: `M ${ptsA.join(' L ')}`,
      zwit: `M ${ptsZ.join(' L ')}`,
    };
  }, [pkaAcid, pkaBase]);

  const ionClasses = Object.entries(DATA.applicabilityDomain.by_ionization_class);

  const pkaTooltip = DATA.microPkaSummary
    ? `Instead of rough chemical rules, a dedicated acidity model (kept isolated from test drug families) predicts where each molecule gains or loses a charge: R² = ${DATA.microPkaSummary.acidR2?.toFixed(2)} on ${DATA.microPkaSummary.acidN} acids (error ${DATA.microPkaSummary.acidMae?.toFixed(2)} pKa units) and R² = ${DATA.microPkaSummary.baseR2?.toFixed(2)} on ${DATA.microPkaSummary.baseN} bases (error ${DATA.microPkaSummary.baseMae?.toFixed(2)}). Basic drugs trap inside acidic lysosomes (pH 5.0), while acids face exit pumps.`
    : 'Shows how a drug switches between neutral, positive, negative, and dual-charged forms across blood (pH 7.4), brain cells (pH 7.0), and lysosomes (pH 5.0).';

  return (
    <section id="transporters-pka" className="band-section">
      <div className="container">
        <div className="section-header-row">
          <div className="section-heading-stack">
            <h2 className="section-title">
              Pumps &amp; charge{' '}
              <InfoTooltip
                ariaLabel="How barrier pump and acidity helper models avoid data leaks"
                content="Exit pumps and drug charge strongly shape how much medicine reaches the brain. Each helper model for barrier pumps and acidity (pKa) is trained on separate chemical families so predictions generalize to unfamiliar drugs."
              />
            </h2>
          </div>

          <span className="plate-meta mono">{DATA.transporters.length} barrier pathways</span>
        </div>

        <div className="two-col-grid">
          {/* Left Plate: 8 Interactive BBB Transporters + Charge-Class Error Table */}
          <div className="plate">
            <div className="plate-head-row" style={{ marginBottom: 10 }}>
              <div className="plate-title-with-tip">
                <h3 className="plate-title">Barrier pumps &amp; pathways ({DATA.transporters.length})</h3>
                <InfoTooltip
                  align="left"
                  ariaLabel="How to explore the eight barrier pathways"
                  content="Click any pathway below to see which direction it moves drugs, how many unique drugs trained its helper model, and which medicines it affects most."
                />
              </div>
            </div>

            <div className="tx-pill-grid" role="tablist" aria-label="Select barrier pathway">
              {DATA.transporters.map((tx) => (
                <button
                  key={tx.id}
                  type="button"
                  role="tab"
                  aria-selected={selectedTx.id === tx.id}
                  className={`tx-card-btn${selectedTx.id === tx.id ? ' active' : ''}`}
                  onClick={() => setSelectedTx(tx)}
                >
                  <div className="tx-card-top">
                    <span className="tx-gene mono">{tx.gene}</span>
                    <span
                      className={`tag-badge ${
                        tx.liabilityTag === 'Active Uptake'
                          ? 'tag-cobalt'
                          : tx.liabilityTag === 'Passive'
                            ? 'tag-pine'
                            : 'tag-vermilion'
                      }`}
                    >
                      {tx.liabilityTag}
                    </span>
                  </div>
                  <div className="tx-name">{tx.name}</div>
                  <div className="tx-counts mono">
                    {(tx.v3Count ?? tx.v2Count).toLocaleString()} drugs
                  </div>
                </button>
              ))}
            </div>

            <div className="tx-detail-box">
              <div className="tx-detail-head">
                <span className="plate-title-with-tip">
                  <strong>{selectedTx.name}</strong>
                  <InfoTooltip
                    align="left"
                    ariaLabel={`Details for ${selectedTx.name}`}
                    content={TX_PLAIN[selectedTx.id]?.tooltip ?? selectedTx.regimeEffect}
                  />
                </span>
                <span className="mono muted-num">{TX_PLAIN[selectedTx.id]?.role ?? selectedTx.direction}</span>
              </div>
              <p className="tx-detail-copy">{TX_PLAIN[selectedTx.id]?.summary ?? selectedTx.regimeEffect}</p>
            </div>

            <div style={{ marginTop: 16 }}>
              <div className="plate-title" style={{ marginBottom: 8 }}>
                Error by charge class ({DATA.meta.nWtRat} drugs)
              </div>
              <div className="table-scroll">
                <table className="data-table">
                  <thead>
                    <tr>
                      <th>Charge class</th>
                      <th className="num">Drugs</th>
                      <th className="num">Earlier err</th>
                      <th className="num">Updated err</th>
                      <th className="num">Within 3×</th>
                    </tr>
                  </thead>
                  <tbody>
                    {DATA.ionizationV2vsV3
                      ? Object.entries(DATA.ionizationV2vsV3).map(([cls, m]) => (
                          <tr key={cls}>
                            <td>{ION_SHORT[cls] ?? cls}</td>
                            <td className="num mono">{m.n}</td>
                            <td className="num mono">{m.v2.rmse.toFixed(4)}</td>
                            <td className={`num mono bold-ink ${m.delta_rmse < 0 ? 'pine-val' : 'risk-val'}`}>
                              {m.v3.rmse.toFixed(4)}
                            </td>
                            <td className="num mono">{m.v3.within_3fold_pct.toFixed(1)}%</td>
                          </tr>
                        ))
                      : ionClasses.map(([cls, m]) => (
                          <tr key={cls}>
                            <td>{ION_SHORT[cls] ?? cls}</td>
                            <td className="num mono">{m.n}</td>
                            <td className={`num mono ${m.rmse >= 0.6 ? 'risk-val bold' : ''}`}>{m.rmse.toFixed(4)}</td>
                            <td className="num mono">{m.spearman_rho.toFixed(3)}</td>
                            <td className="num mono">{m.within_3fold_pct.toFixed(1)}%</td>
                          </tr>
                        ))}
                  </tbody>
                </table>
              </div>
            </div>
          </div>

          {/* Right Plate: Interactive Acidity & pH Titration Workbench + Micro-pKa Proof Card */}
          <div className="plate">
            <div className="plate-head-row">
              <div className="plate-title-with-tip">
                <h3 className="plate-title">Acidity &amp; pH trapping</h3>
                <InfoTooltip align="left" ariaLabel="Trained micro-pKa model details" content={pkaTooltip} />
              </div>
              <span className="tag-badge tag-cobalt">{ION_SHORT[ph74.ionClass] ?? ph74.ionClass}</span>
            </div>

            <div className="mini-tab-row" style={{ marginBottom: 12, flexWrap: 'wrap' }}>
              {PKA_PRESETS.map((p) => (
                <button
                  key={p.id}
                  type="button"
                  className="mini-tab"
                  onClick={() => {
                    setPkaAcid(p.pkaAcid);
                    setPkaBase(p.pkaBase);
                  }}
                >
                  {p.label}
                </button>
              ))}
            </div>

            <div className="slider-two-col" style={{ marginBottom: 12 }}>
              <div className="slider-item">
                <div className="slider-head">
                  <label htmlFor="slider-pka-acid">Acid pKa</label>
                  <span className="mono bold-ink">{pkaAcid >= 13.5 ? 'None' : pkaAcid.toFixed(1)}</span>
                </div>
                <input
                  id="slider-pka-acid"
                  type="range"
                  min={1.5}
                  max={14.0}
                  step={0.1}
                  value={pkaAcid}
                  onChange={(e) => setPkaAcid(Number(e.target.value))}
                />
              </div>
              <div className="slider-item">
                <div className="slider-head">
                  <label htmlFor="slider-pka-base">Base pKa</label>
                  <span className="mono bold-ink">{pkaBase <= 0.5 ? 'None' : pkaBase.toFixed(1)}</span>
                </div>
                <input
                  id="slider-pka-base"
                  type="range"
                  min={0.0}
                  max={13.0}
                  step={0.1}
                  value={pkaBase}
                  onChange={(e) => setPkaBase(Number(e.target.value))}
                />
              </div>
            </div>

            <div className="svg-chart-wrap">
              <svg
                className="responsive-svg"
                viewBox={`0 0 ${W} ${H}`}
                role="img"
                aria-label="Drug charge balance curve across pH 2 to 12 showing 50 percent pKa midline and lysosome, cell, and plasma pH"
              >
                <rect x={padL} y={padT} width={plotW} height={plotH} fill="#FBF9F5" stroke="#DFDDD5" />
                {[2, 4, 6, 8, 10, 12].map((ph) => (
                  <g key={ph}>
                    <line x1={toX(ph)} y1={padT} x2={toX(ph)} y2={padT + plotH} stroke="#EAE7DF" />
                    <text
                      x={toX(ph)}
                      y={padT + plotH + 15}
                      textAnchor="middle"
                      fill="#646E7D"
                      fontSize="9.5"
                      fontFamily="JetBrains Mono, monospace"
                    >
                      pH {ph}
                    </text>
                  </g>
                ))}
                {[0, 0.5, 1].map((f) => (
                  <g key={f}>
                    <line
                      x1={padL}
                      y1={toY(f)}
                      x2={padL + plotW}
                      y2={toY(f)}
                      stroke={f === 0.5 ? '#C7C4B8' : '#EAE7DF'}
                      strokeDasharray={f === 0.5 ? '3 3' : undefined}
                    />
                    <text
                      x={padL - 7}
                      y={toY(f) + 3.5}
                      textAnchor="end"
                      fill="#646E7D"
                      fontSize="9.5"
                      fontFamily="JetBrains Mono, monospace"
                    >
                      {Math.round(f * 100)}%
                    </text>
                  </g>
                ))}

                {[
                  { ph: 5.0, label: 'Lyso 5.0', color: '#B57B2A' },
                  { ph: 7.0, label: 'Cell 7.0', color: '#646E7D' },
                  { ph: 7.4, label: 'Blood 7.4', color: '#14181F' },
                ].map((m) => (
                  <g key={m.ph}>
                    <line
                      x1={toX(m.ph)}
                      y1={padT}
                      x2={toX(m.ph)}
                      y2={padT + plotH}
                      stroke={m.color}
                      strokeDasharray={m.ph === 7.4 ? undefined : '3 3'}
                      strokeWidth={m.ph === 7.4 ? 1.4 : 1}
                      opacity="0.75"
                    />
                    <text
                      x={toX(m.ph) + (m.ph === 7.4 ? 3 : -3)}
                      y={padT - 6}
                      textAnchor={m.ph === 7.4 ? 'start' : 'end'}
                      fill={m.color}
                      fontSize="8.8"
                      fontWeight={m.ph === 7.4 ? '600' : '500'}
                      fontFamily="JetBrains Mono, monospace"
                    >
                      {m.label}
                    </text>
                  </g>
                ))}

                <path d={curves.neutral} fill="none" stroke="#16735B" strokeWidth="2.2" />
                <path d={curves.cation} fill="none" stroke="#2457C5" strokeWidth="2.2" />
                <path d={curves.anion} fill="none" stroke="#C84B31" strokeWidth="2.2" />
                <path d={curves.zwit} fill="none" stroke="#8D3B72" strokeWidth="2.2" strokeDasharray="4 2" />
              </svg>
            </div>

            <div className="legend-row" style={{ marginBottom: 12 }}>
              <span className="legend-item">
                <span className="legend-dot" style={{ background: '#16735B' }} />
                Neutral {(ph74.fNeutral * 100).toFixed(0)}%
              </span>
              <span className="legend-item">
                <span className="legend-dot" style={{ background: '#2457C5' }} />
                Positive {(ph74.fCation * 100).toFixed(0)}%
              </span>
              <span className="legend-item">
                <span className="legend-dot" style={{ background: '#C84B31' }} />
                Negative {(ph74.fAnion * 100).toFixed(0)}%
              </span>
              <span className="legend-item">
                <span className="legend-dot" style={{ background: '#8D3B72' }} />
                Both {(ph74.fZwitterion * 100).toFixed(0)}%
              </span>
            </div>

            <div className="telemetry-grid">
              <div className="telemetry-cell">
                <span className="telemetry-k">Charge (7.4)</span>
                <span className="telemetry-v mono">
                  {ph74.netCharge >= 0 ? '+' : ''}
                  {ph74.netCharge.toFixed(2)}
                </span>
              </div>
              <div className="telemetry-cell">
                <span className="telemetry-k">Cell/fluid</span>
                <span className="telemetry-v mono">{ph74.kpuuIcfEcf.toFixed(2)}×</span>
              </div>
              <div className="telemetry-cell">
                <span className="telemetry-k">Lysosome</span>
                <span className="telemetry-v mono cobalt-val">{Math.min(999, ph74.kpuuLysosome).toFixed(1)}×</span>
              </div>
              <div className="telemetry-cell">
                <span className="telemetry-k">Net trap</span>
                <span className="telemetry-v mono pine-val">{ph74.kpuuCellEff.toFixed(2)}×</span>
              </div>
            </div>

            {DATA.microPkaSummary && (
              <div className="proof-callout" style={{ marginTop: 12 }}>
                <div className="proof-title mono">
                  TRAINED ACIDITY MODEL (NEW-FAMILY 5-FOLD CHECK)
                </div>
                <div className="proof-grid">
                  <div className="proof-stat">
                    <span className="proof-k">Acids ({DATA.microPkaSummary.acidN} drugs)</span>
                    <span className="proof-v mono pine-val">
                      R² {DATA.microPkaSummary.acidR2?.toFixed(3)} · Err {DATA.microPkaSummary.acidMae?.toFixed(2)}
                    </span>
                  </div>
                  <div className="proof-stat">
                    <span className="proof-k">Bases ({DATA.microPkaSummary.baseN} drugs)</span>
                    <span className="proof-v mono cobalt-val">
                      R² {DATA.microPkaSummary.baseR2?.toFixed(3)} · Err {DATA.microPkaSummary.baseMae?.toFixed(2)}
                    </span>
                  </div>
                  <div className="proof-stat">
                    <span className="proof-k">Negative-charge link</span>
                    <span className="proof-v mono risk-val">
                      r = {DATA.microPkaSummary.wtRatCorrs?.pred_f_anion_74?.toFixed(3) ?? '—'}
                    </span>
                  </div>
                </div>
              </div>
            )}
          </div>
        </div>
      </div>
    </section>
  );
}
