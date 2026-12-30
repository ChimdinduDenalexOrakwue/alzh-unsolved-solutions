import { useMemo, useState } from 'react';
import rawData from '../data/bbbData.json';
import type { BbbWebData, DrugEntry, LeiCnsPreset } from '../data/types.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

const DATA = rawData as unknown as BbbWebData;

type CohortFilter = 'all' | 'ad' | 'sato';
type RegimeFilter = 'all' | 'favorable' | 'moderate' | 'excluded';
type SortKey = 'kpuu_desc' | 'kpuu_asc' | 'mdr1_desc' | 'bcrp_desc' | 'phase_desc';

const ION_SHORT: Record<string, string> = {
  Neutral: 'Neutral',
  'Strong Base (cationic)': 'Strong base',
  'Weak Base': 'Weak base',
  'Strong Acid (anionic)': 'Strong acid',
  Zwitterion: 'Both charges',
};

const COHORT_SHORT: Record<string, string> = {
  'AD Clinical Map': "Alzheimer's",
  'AD + Sato': 'AD + Species',
  'Sato Multi-Species': 'Multi-species',
};

const PLAIN_CLINICAL_NOTES: Record<string, string> = {
  ATORVASTATIN:
    "Cholesterol drug that failed a Phase 3 Alzheimer's trial (LEADe). Strong P-gp (18×), BCRP, and OAT3 pumps hold free brain levels down near 1% of blood.",
  'EPIGALOCATECHIN GALLATE':
    "Green-tea polyphenol tested in Alzheimer's trials. Heavy BCRP pumping (~21×) plus strong water attraction keep very little free drug in brain fluid.",
  CANDESARTAN:
    "Blood-pressure drug tested for Alzheimer's and vascular dementia. Its strongly acidic groups trigger removal by four barrier exit pumps (OAT3, MRP4, BCRP, and P-gp).",
  TELMISARTAN:
    'Blood-pressure drug that is fatty enough to cross membranes, yet extreme P-gp pumping (above 26×) severely restricts free levels in brain fluid.',
  METHOTREXATE:
    'Cancer and immune medicine strongly blocked by BCRP (~25×), OAT3, and MRP4 pumps. Doctors must inject it directly into spinal fluid to treat brain tumors.',
  DONEPEZIL:
    "First-line approved Alzheimer's medicine. Its basic chemical structure crosses the blood-brain barrier easily with very little pump removal.",
  'DONEPEZIL HYDROCHLORIDE':
    "First-line approved Alzheimer's medicine. Its basic chemical structure crosses the blood-brain barrier easily with very little pump removal.",
  MEMANTINE:
    "Approved medicine for moderate-to-severe Alzheimer's disease. Compact and positively charged, it uses active brain entry to reach high free brain levels.",
  'MEMANTINE HYDROCHLORIDE':
    "Approved medicine for moderate-to-severe Alzheimer's disease. Compact and positively charged, it uses active brain entry to reach high free brain levels.",
  GALANTAMINE:
    "Approved Alzheimer's medicine that crosses passively through the blood-brain barrier with minimal exit pumping.",
  RIVASTIGMINE:
    "Approved Alzheimer's medicine with balanced fat-and-water solubility that equilibrates cleanly across the blood-brain barrier.",
  'ABT-418':
    "Experimental Alzheimer's candidate targeting brain acetylcholine receptors. Its compact basic structure yields a high predicted free brain ratio (1.27).",
  DERAMCICLANE:
    'Experimental brain-active candidate from a brand-new chemical family, predicted to reach high free brain exposure (ratio 1.32).',
  LOPERAMIDE:
    'Classic example of extreme P-gp pumping (rat brain ratio ~0.007). Even though it looks fatty enough to enter the brain, barrier pumps eject it so it acts only in the gut.',
  VERAPAMIL:
    'Classic P-gp benchmark drug (rat brain ratio ~0.053) that shows why free brain ratios matter far more than total brain-to-blood measurements.',
  DIAZEPAM:
    'Textbook reference drug for passive crossing (rat brain ratio ~1.07). It moves freely between blood and brain across rats, monkeys, and humans with almost no pumping.',
  CAFFEINE:
    'Neutral reference compound (rat brain ratio ~0.96) that spreads rapidly and evenly across blood, brain fluid, and spinal fluid.',
  ATENOLOL:
    'Water-loving beta-blocker (rat brain ratio ~0.026) that crosses cell membranes so slowly that normal brain fluid drainage keeps its brain levels low.',
  GABAPENTIN:
    'Dual-charged nerve medicine carried into the brain by an amino-acid transporter; our prediction closely matches its measured human brain ratio (0.16).',
  OLANZAPINE:
    'Shows a sharp rat-to-human species gap (accumulates in rat brain at +0.39 log units, but drops to −0.82 in humans). Our physics model avoids over-predicting from rat data.',
  SERTRALINE:
    'Shows a 15-fold gap between rat (+0.27 log units) and human (−0.92) brain uptake in the 2021 Sato study; our physics model avoids that rat-only bias.',
  CEFOTAXIME:
    'Acidic antibiotic strongly removed by OAT3 and other exit pumps, keeping free levels extremely low in human brain tissue (−2.15 log units).',
  MORPHINE:
    'Reference opioid (rat brain ratio ~0.25) that equilibrates slowly into brain tissue and faces moderate exit pumping.',
  HALOPERIDOL:
    'Reference antipsychotic (rat brain ratio ~1.10) that crosses the blood-brain barrier readily and binds strongly to brain tissue.',
};

function getPlainClinicalNote(drug: DrugEntry): string | null {
  const key = drug.name.trim().toUpperCase();
  if (PLAIN_CLINICAL_NOTES[key]) return PLAIN_CLINICAL_NOTES[key];
  if (!drug.clinicalNote) return null;
  return drug.clinicalNote.replace(/\bv[23]\s+/gi, '').replace(/\s+/g, ' ').trim();
}

function formatLiability(raw: string): string {
  if (raw === 'Favorable passive/H+-OC') return 'Good passive & carrier entry';
  if (ION_SHORT[raw]) return ION_SHORT[raw];
  const expPgp = raw.match(/^Exp P-gp ER ([\d.]+)$/);
  if (expPgp) return `Lab P-gp pump ${expPgp[1]}×`;
  const pgp = raw.match(/^P-gp ER ([\d.]+)$/);
  if (pgp) return `P-gp pump ${pgp[1]}×`;
  const bcrp = raw.match(/^BCRP ER ([\d.]+)$/);
  if (bcrp) return `BCRP pump ${bcrp[1]}×`;
  const oat = raw.match(/^(OAT3|MRP4) p=([\d.]+)$/);
  if (oat) return `${oat[1]} pump ${Math.round(Number(oat[2]) * 100)}%`;
  return raw;
}

interface AdDrugExplorerSectionProps {
  onLoadInSimulator: (preset: LeiCnsPreset) => void;
}

export function AdDrugExplorerSection({ onLoadInSimulator }: AdDrugExplorerSectionProps) {
  const [query, setQuery] = useState<string>('');
  const [cohort, setCohort] = useState<CohortFilter>('all');
  const [regime, setRegime] = useState<RegimeFilter>('all');
  const [novelOnly, setNovelOnly] = useState<boolean>(false);
  const [sortKey, setSortKey] = useState<SortKey>('kpuu_asc');
  const [selected, setSelected] = useState<DrugEntry>(
    () =>
      DATA.drugCatalog.find((d) => d.name.toUpperCase() === 'ATORVASTATIN') ??
      DATA.drugCatalog[0]
  );

  const getKpuu = (d: DrugEntry) => d.predKpuuV3 ?? d.predKpuuV2 ?? 0;
  const getLog10 = (d: DrugEntry) => d.predLog10V3 ?? d.predLog10V2;

  const filtered = useMemo(() => {
    const q = query.trim().toLowerCase();
    const list = DATA.drugCatalog.filter((d) => {
      if (cohort === 'ad' && !d.cohort.includes('AD')) return false;
      if (cohort === 'sato' && !d.cohort.includes('Sato')) return false;
      if (novelOnly && !d.isNovelScaffold) return false;
      const kp = getKpuu(d);
      if (regime === 'favorable' && kp < 0.4) return false;
      if (regime === 'moderate' && (kp < 0.15 || kp >= 0.4)) return false;
      if (regime === 'excluded' && kp >= 0.15) return false;
      if (q) {
        const hay = `${d.name} ${d.id} ${d.ik14} ${d.smiles} ${d.ionClass} ${d.liabilities.join(' ')}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });

    list.sort((a, b) => {
      if (sortKey === 'kpuu_desc') return getKpuu(b) - getKpuu(a);
      if (sortKey === 'kpuu_asc') return getKpuu(a) - getKpuu(b);
      if (sortKey === 'mdr1_desc') return (b.mdr1Er ?? -1) - (a.mdr1Er ?? -1);
      if (sortKey === 'bcrp_desc') return (b.bcrpEr ?? -1) - (a.bcrpEr ?? -1);
      return (b.maxPhase ?? -1) - (a.maxPhase ?? -1);
    });
    return list;
  }, [query, cohort, regime, novelOnly, sortKey]);

  const handleSendToSim = (d: DrugEntry) => {
    const kp = Math.max(0.005, Math.min(4.0, getKpuu(d) || 0.2));
    onLoadInSimulator({
      id: `drug-${d.ik14}`,
      label: d.name,
      subtitle: `Predicted brain ratio ${kp.toFixed(3)}`,
      kpuuBrain: kp,
      psBbbMlH: kp < 0.05 ? 75 : 140,
      fuPlasma: d.fuPlasma || 0.1,
      fuBrain: d.fuBrain || 0.05,
      kpuuCellPh: d.ionClass.includes('Base') ? 1.6 : d.ionClass.includes('Acid') ? 0.6 : 1.0,
      bcsfbEffluxRatio: 0.15,
      targetKiNm: 10,
      cmaxTotalPlasmaNm: 400,
    });
  };

  const selLog = getLog10(selected);
  const selKpuu = getKpuu(selected);
  const selClinicalNote = getPlainClinicalNote(selected);

  const detailMetaTooltip = [
    `Core ID: ${selected.ik14}`,
    `Training similarity: ${selected.maxSimWtRat}`,
    selected.pi90Lo !== null && selected.pi90Hi !== null
      ? `90% range: ${(10 ** selected.pi90Lo).toFixed(4)} to ${(10 ** selected.pi90Hi).toFixed(2)}`
      : null,
  ]
    .filter(Boolean)
    .join(' · ');

  return (
    <section id="ad-explorer" className="band-section band-tinted">
      <div className="container">
        <div className="section-header-row">
          <div className="section-heading-stack">
            <h2 className="section-title">
              Alzheimer&apos;s drug explorer{' '}
              <InfoTooltip
                ariaLabel="About the Alzheimer's and multi-species drug catalog"
                content={`Combines ${DATA.adSummary.n_alzh_drugs} clinical and experimental Alzheimer's drugs (${DATA.adSummary.n_novel_scaffolds_le_040} from brand-new chemical families) with rat, monkey, and human brain data from the 2021 Sato study (${DATA.drugCatalog.length} drugs total). ${DATA.adSummary.n_favorable_cns_ge_040} reach brain tissue well (ratio ≥ 0.40), while ${DATA.adSummary.n_high_efflux_excluded_lt_015} are strongly pumped back out (< 0.15).`}
              />
            </h2>
          </div>
        </div>

        {/* Filter Bar */}
        <div className="plate" style={{ marginBottom: 14, padding: '12px 16px' }}>
          <div className="filter-bar">
            <input
              type="search"
              className="search-input"
              placeholder="Search 285 drugs (e.g. Donepezil, Atorvastatin)..."
              aria-label="Search brain and Alzheimer's drugs"
              value={query}
              onChange={(e) => setQuery(e.target.value)}
            />
            <div className="mini-tab-row" role="tablist" aria-label="Filter by group">
              {[
                ['all', `All (${DATA.drugCatalog.length})`],
                ['ad', "Alzheimer's"],
                ['sato', 'Multi-species'],
              ].map(([id, label]) => (
                <button
                  key={id}
                  type="button"
                  role="tab"
                  aria-selected={cohort === id}
                  className={`mini-tab${cohort === id ? ' active' : ''}`}
                  onClick={() => setCohort(id as CohortFilter)}
                >
                  {label}
                </button>
              ))}
            </div>
            <select
              className="select-ctrl"
              aria-label="Filter by brain access"
              value={regime}
              onChange={(e) => setRegime(e.target.value as RegimeFilter)}
            >
              <option value="all">All access</option>
              <option value="favorable">Reaches brain</option>
              <option value="moderate">Moderate</option>
              <option value="excluded">Blocked</option>
            </select>
            <select
              className="select-ctrl"
              aria-label="Sort drugs"
              value={sortKey}
              onChange={(e) => setSortKey(e.target.value as SortKey)}
            >
              <option value="kpuu_asc">Lowest ratio</option>
              <option value="kpuu_desc">Highest ratio</option>
              <option value="mdr1_desc">P-gp pump</option>
              <option value="bcrp_desc">BCRP pump</option>
              <option value="phase_desc">Trial phase</option>
            </select>
            <label className="inline-check">
              <input
                type="checkbox"
                checked={novelOnly}
                onChange={(e) => setNovelOnly(e.target.checked)}
              />
              <span>New families</span>
              <InfoTooltip
                align="right"
                ariaLabel="What the new chemical families filter means"
                content="Shows only drugs from chemically new families whose fingerprint similarity is 0.40 or less compared with every drug used to train the model."
              />
            </label>
          </div>
        </div>

        <div className="explorer-grid">
          {/* Left Scrollable Drug Table */}
          <div className="plate" style={{ padding: 0, overflow: 'hidden' }}>
            <div className="drug-table-scroll">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>Drug</th>
                    <th>Group</th>
                    <th className="num">Pred. ratio</th>
                    <th className="num">Rat lab</th>
                    <th className="num">P-gp / BCRP</th>
                    <th>Status</th>
                  </tr>
                </thead>
                <tbody>
                  {filtered.slice(0, 120).map((d) => {
                    const kp = getKpuu(d);
                    const isSel = d.ik14 === selected.ik14;
                    return (
                      <tr
                        key={d.ik14}
                        className={`clickable-row${isSel ? ' selected-row' : ''}`}
                        onClick={() => setSelected(d)}
                      >
                        <td>
                          <div className="table-primary">{d.name}</div>
                          <div className="table-sub mono">
                            {d.id} · sim {d.maxSimWtRat.toFixed(2)}
                          </div>
                        </td>
                        <td>
                          <span className="plate-meta">{COHORT_SHORT[d.cohort] ?? d.cohort}</span>
                        </td>
                        <td className="num mono bold-ink">{kp.toFixed(3)}</td>
                        <td className="num mono">
                          {d.expRatLog10 !== null ? (10 ** d.expRatLog10).toFixed(3) : '—'}
                        </td>
                        <td className="num mono">
                          {d.mdr1Er !== null ? d.mdr1Er.toFixed(1) : '—'} /{' '}
                          {d.bcrpEr !== null ? d.bcrpEr.toFixed(1) : '—'}
                        </td>
                        <td>
                          <span
                            className={`tag-badge ${
                              kp >= 0.4 ? 'tag-pine' : kp < 0.15 ? 'tag-vermilion' : 'tag-neutral'
                            }`}
                          >
                            {kp >= 0.4 ? 'Reaches' : kp < 0.15 ? 'Blocked' : 'Moderate'}
                          </span>
                        </td>
                      </tr>
                    );
                  })}
                  {filtered.length === 0 && (
                    <tr>
                      <td colSpan={6} style={{ textAlign: 'center', padding: 24, color: '#646E7D' }}>
                        No drugs match.
                      </td>
                    </tr>
                  )}
                </tbody>
              </table>
            </div>
            <div className="table-footer-meta mono">
              Showing {Math.min(120, filtered.length)} of {filtered.length} matching drugs (click row to inspect)
            </div>
          </div>

          {/* Right Drug Detail Panel */}
          <div className="plate">
            <div className="plate-head-row">
              <div>
                <div className="plate-title-with-tip">
                  <h3 className="detail-drug-name">{selected.name}</h3>
                  <InfoTooltip
                    align="left"
                    ariaLabel={`Structure ID, clinical note, and prediction range for ${selected.name}`}
                    content={
                      selClinicalNote
                        ? `${selClinicalNote} ${detailMetaTooltip}`
                        : detailMetaTooltip
                    }
                  />
                </div>
                <div className="mono plate-meta">
                  {selected.id} · {COHORT_SHORT[selected.cohort] ?? selected.cohort}
                  {selected.maxPhase !== null ? ` · Phase ${selected.maxPhase}` : ''}
                </div>
              </div>
              {selected.isNovelScaffold ? (
                <span className="tag-badge tag-pine">New family (sim {selected.maxSimWtRat})</span>
              ) : (
                <span className="tag-badge tag-neutral">Similar family (sim {selected.maxSimWtRat})</span>
              )}
            </div>

            <div className="telemetry-grid" style={{ marginTop: 12, marginBottom: 14 }}>
              <div className="telemetry-cell">
                <span className="telemetry-k">Predicted ratio</span>
                <span
                  className={`telemetry-v mono ${
                    selKpuu >= 0.4 ? 'pine-val' : selKpuu < 0.15 ? 'risk-val' : ''
                  }`}
                >
                  {selKpuu.toFixed(3)}
                </span>
              </div>
              <div className="telemetry-cell">
                <span className="telemetry-k">Log₁₀ (earlier → updated)</span>
                <span className="telemetry-v mono">
                  {selected.predLog10V2 !== null ? selected.predLog10V2.toFixed(2) : '—'} →{' '}
                  {selLog !== null ? selLog.toFixed(2) : '—'}
                </span>
              </div>
              <div className="telemetry-cell">
                <span className="telemetry-k">P-gp / BCRP pump</span>
                <span className="telemetry-v mono">
                  {selected.mdr1Er !== null ? `${selected.mdr1Er.toFixed(1)}×` : '—'} /{' '}
                  {selected.bcrpEr !== null ? `${selected.bcrpEr.toFixed(1)}×` : '—'}
                </span>
              </div>
              <div className="telemetry-cell">
                <span className="telemetry-k">
                  {selected.oat3Prob !== null ? 'OAT3 / MRP4 / uptake' : 'Free brain / blood'}
                </span>
                <span className="telemetry-v mono">
                  {selected.oat3Prob !== null
                    ? `${selected.oat3Prob.toFixed(2)} / ${(selected.mrp4Prob ?? 0).toFixed(2)} / ${(selected.hocProb ?? 0).toFixed(2)}`
                    : `${selected.fuBrain.toFixed(3)} / ${selected.fuPlasma.toFixed(3)}`}
                </span>
              </div>
            </div>

            {selected.pi90Lo !== null && selected.pi90Hi !== null && (
              <div className="pi-band-box mono">
                90% prediction range: [{selected.pi90Lo.toFixed(2)}, {selected.pi90Hi.toFixed(2)}] log₁₀ (
                {(10 ** selected.pi90Lo).toFixed(4)} to {(10 ** selected.pi90Hi).toFixed(2)} ratio)
              </div>
            )}

            {(selected.expRatLog10 !== null ||
              selected.expMonkeyLog10 !== null ||
              selected.expHumanLog10 !== null ||
              selected.expHumanCsfLog10 !== null) && (
              <div className="species-box">
                <div className="control-label mono" style={{ marginBottom: 6 }}>
                  MEASURED ACROSS SPECIES (log₁₀ brain ratio)
                </div>
                <div className="species-grid mono">
                  <div>
                    <span>Rat brain</span>
                    <strong>{selected.expRatLog10 !== null ? selected.expRatLog10.toFixed(2) : '—'}</strong>
                  </div>
                  <div>
                    <span>Monkey brain</span>
                    <strong>{selected.expMonkeyLog10 !== null ? selected.expMonkeyLog10.toFixed(2) : '—'}</strong>
                  </div>
                  <div>
                    <span>Human brain</span>
                    <strong>{selected.expHumanLog10 !== null ? selected.expHumanLog10.toFixed(2) : '—'}</strong>
                  </div>
                  <div>
                    <span>Human spinal</span>
                    <strong>{selected.expHumanCsfLog10 !== null ? selected.expHumanCsfLog10.toFixed(2) : '—'}</strong>
                  </div>
                </div>
              </div>
            )}

            <div className="liabilities-row">
              <span className="tag-badge tag-cobalt">{ION_SHORT[selected.ionClass] ?? selected.ionClass}</span>
              {selected.liabilities
                .filter((l) => l !== selected.ionClass)
                .map((l) => (
                  <span
                    key={l}
                    className={`tag-badge ${l.includes('Favorable') ? 'tag-pine' : 'tag-vermilion'}`}
                  >
                    {formatLiability(l)}
                  </span>
                ))}
            </div>

            {selClinicalNote && (
              <div className="clinical-note-box">
                <strong>Clinical context:</strong> {selClinicalNote}
              </div>
            )}

            <div className="smiles-box mono" title={selected.smiles}>
              <span className="muted-num">SMILES: </span>
              {selected.smiles}
            </div>

            <button
              type="button"
              className="primary-btn"
              style={{ width: '100%', marginTop: 14 }}
              onClick={() => handleSendToSim(selected)}
            >
              Simulate {selected.name} in Brain Model ↑
            </button>
          </div>
        </div>
      </div>
    </section>
  );
}
