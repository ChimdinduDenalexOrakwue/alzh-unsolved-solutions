import { useMemo } from 'react';
import data from '../data/combinatoricsData.json';
import { analyzePair, sanitizeDnaInput } from '../engine/deletionBalls.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

interface CollisionLabSectionProps {
  strandA: string;
  strandB: string;
  activePresetId: string | null;
  onChangeStrandA: (v: string) => void;
  onChangeStrandB: (v: string) => void;
  onSelectPreset: (id: string, a: string, b: string) => void;
}

const BASE_COLORS: Record<string, { bg: string; fg: string; border: string }> = {
  A: { bg: '#EBF6F2', fg: '#16735B', border: '#C0E2D5' },
  C: { bg: '#EEF3FC', fg: '#2457C5', border: '#C9D8F5' },
  G: { bg: '#FDF6EA', fg: '#9A5B13', border: '#EED9B3' },
  T: { bg: '#FAF0ED', fg: '#B83820', border: '#E8CBC2' },
};

function StrandStrip({
  strand,
  deletedPair,
  label,
}: {
  strand: string;
  deletedPair: [number, number] | null;
  label: string;
}) {
  return (
    <div className="strand-strip" aria-label={label}>
      {strand.split('').map((base, idx) => {
        const isDel = deletedPair !== null && (idx === deletedPair[0] || idx === deletedPair[1]);
        const palette = BASE_COLORS[base] ?? {
          bg: '#F4F1EA',
          fg: '#14181F',
          border: '#E0DDD4',
        };
        return (
          <span
            key={`${idx}-${base}`}
            className={`base-tile mono${isDel ? ' base-deleted' : ''}`}
            style={
              isDel
                ? undefined
                : {
                    backgroundColor: palette.bg,
                    color: palette.fg,
                    borderColor: palette.border,
                  }
            }
          >
            <span className="base-char">{base}</span>
            <span className="base-idx">{idx}</span>
          </span>
        );
      })}
    </div>
  );
}

export function CollisionLabSection({
  strandA,
  strandB,
  activePresetId,
  onChangeStrandA,
  onChangeStrandB,
  onSelectPreset,
}: CollisionLabSectionProps) {
  const analysis = useMemo(() => analyzePair(strandA, strandB), [strandA, strandB]);
  const firstCollision = analysis.collisions[0] ?? null;

  const sortedBallA = useMemo(() => {
    return [...analysis.ballA].sort((x, y) => {
      const cx = analysis.collisionSet.has(x.subseq) ? 0 : 1;
      const cy = analysis.collisionSet.has(y.subseq) ? 0 : 1;
      if (cx !== cy) return cx - cy;
      return x.subseq.localeCompare(y.subseq);
    });
  }, [analysis]);

  const sortedBallB = useMemo(() => {
    return [...analysis.ballB].sort((x, y) => {
      const cx = analysis.collisionSet.has(x.subseq) ? 0 : 1;
      const cy = analysis.collisionSet.has(y.subseq) ? 0 : 1;
      if (cx !== cy) return cx - cy;
      return x.subseq.localeCompare(y.subseq);
    });
  }, [analysis]);

  const sharedCount = analysis.collisions.length;
  const hasCollision = analysis.valid && sharedCount > 0;
  const isSafe = analysis.valid && sharedCount === 0;

  return (
    <section id="collision-lab" className="hero-section">
      <div className="container">
        <div className="hero-top">
          <div className="hero-copy">
            <h1 className="hero-title">DNA two-deletion bounds and checked proofs</h1>
            <p className="hero-lead">
              Drop two bases from a DNA strand and distinct words can shrink to the same string.
              Every code size, SDP limit, and hitting set below has a checked proof.{' '}
              <InfoTooltip
                ariaLabel="About the paper and proof archive"
                title="Preprint & Archive"
                content="Machine-Checkable Dual Bounds and Constructive Records for DNA Two-Deletion Codes and Universal Hitting Sets (Concept DOI 10.5281/zenodo.24711884; Release v0.2.0-comb-certificates)."
              />
            </p>
          </div>

          <div className="kpi-strip" aria-label="Verified summary bounds">
            <div className="kpi-card">
              <div className="kpi-head">
                <span className="kpi-value mono kpi-cobalt">D₄(6, 2) ≤ 30</span>
                <InfoTooltip
                  ariaLabel="Theorem 1 proof details"
                  title="Theorem 1 · 133/133 SDP Duals"
                  content="4 Case-A 10-block S₄×C₂ cut-SDPs (2,806 4-mer cuts) plus 129 Case-B residual θ′ dual factor matrices covering all 4,096 subsets of O_{a³b³}. Worst bound 30.9602 < 31; Higham forward-error margin δ/ε_PD ≥ 56× at δ = 10⁻⁸."
                />
              </div>
              <div className="kpi-sub">133 SDP duals · gap [28, 30]</div>
            </div>

            <div className="kpi-card">
              <div className="kpi-head">
                <span className="kpi-value mono kpi-cobalt">D₄(7, 2) ≤ 86</span>
                <InfoTooltip
                  ariaLabel="Theorem 2 proof details"
                  title="Theorem 2 · Canonical 10-Block θ′"
                  content="Canonical 10-block S₄×C₂ Schrijver θ′ certificate on 15,084 core words (max block 974). Rigorous bound 86.6018 < 87 (down from LP 87.65); Higham margin 232×, Gershgorin 1,778×."
                />
              </div>
              <div className="kpi-sub">10-block θ′ SDP · LP was 87.65</div>
            </div>

            <div className="kpi-card">
              <div className="kpi-head">
                <span className="kpi-value mono kpi-pine">162 · 436 · 1,148</span>
                <InfoTooltip
                  ariaLabel="Constructive codebook records"
                  title="Verified Codebook Records (n = 8, 9, 10)"
                  content="Disjoint 2-deletion codebooks verified by exact subsequence enumeration: D₄(8,2) ≥ 162 (+2 over prior 160), D₄(9,2) ≥ 436 (unrestricted LP ≤ 775), and D₄(10,2) ≥ 1,148."
                />
              </div>
              <div className="kpi-sub">New DNA records (n = 8, 9, 10)</div>
            </div>

            <div className="kpi-card">
              <div className="kpi-head">
                <span className="kpi-value mono">10 exact · 26 Farkas</span>
                <InfoTooltip
                  ariaLabel="UHS certificate summary"
                  title="UHS Optima, Duals & Support Checks"
                  content="10 non-Mykkeltveit exact UHS optima proved without symmetry breaking, 26 exact rational Fraction Farkas duals, 6 infinite Mykkeltveit families, and 244/244 bundled support-cut checks (229 HiGHS MILPs + 15 graph checks)."
                  align="right"
                />
              </div>
              <div className="kpi-sub">UHS proofs · 244 support checks</div>
            </div>
          </div>
        </div>

        {/* Interactive DNA 2-Deletion Collision Tester */}
        <div className="panel lab-panel">
          <div className="panel-header">
            <div className="panel-title-group">
              <h2 className="panel-title">2-Deletion Collision Tester</h2>
              <InfoTooltip
                ariaLabel="2-deletion ball rule"
                title="Exact Two-Deletion Rule"
                content="Two length-n strands can sit in the same two-deletion codebook if and only if their sets B₂(u) and B₂(v) of length-(n−2) subsequences have empty intersection. Runs exact enumeration matching verify.py."
              />
            </div>

            <div className="preset-bar" role="group" aria-label="Strand pair presets">
              {data.collisionPresets.map((preset) => (
                <button
                  key={preset.id}
                  type="button"
                  className={`pill-btn${activePresetId === preset.id ? ' active' : ''}${
                    preset.kind === 'collision' ? ' pill-warn' : ''
                  }`}
                  onClick={() => onSelectPreset(preset.id, preset.strandA, preset.strandB)}
                >
                  {preset.label}
                </button>
              ))}
            </div>
          </div>

          <div className="lab-grid">
            <div className="lab-inputs-col">
              <div className="strand-input-card">
                <div className="strand-input-head">
                  <label htmlFor="strand-a-input" className="field-label">
                    Strand A
                  </label>
                  <span className="field-meta mono">
                    n = {analysis.strandA.length} · |B₂| = {analysis.valid ? analysis.ballA.length : '—'}
                  </span>
                </div>
                <input
                  id="strand-a-input"
                  type="text"
                  className="dna-input mono"
                  value={strandA}
                  maxLength={10}
                  spellCheck={false}
                  autoComplete="off"
                  onChange={(e) => onChangeStrandA(sanitizeDnaInput(e.target.value))}
                />
                <StrandStrip
                  strand={analysis.strandA}
                  deletedPair={firstCollision ? firstCollision.delA : null}
                  label="Strand A bases"
                />
              </div>

              <div className="strand-input-card">
                <div className="strand-input-head">
                  <label htmlFor="strand-b-input" className="field-label">
                    Strand B
                  </label>
                  <span className="field-meta mono">
                    n = {analysis.strandB.length} · |B₂| = {analysis.valid ? analysis.ballB.length : '—'}
                  </span>
                </div>
                <input
                  id="strand-b-input"
                  type="text"
                  className="dna-input mono"
                  value={strandB}
                  maxLength={10}
                  spellCheck={false}
                  autoComplete="off"
                  onChange={(e) => onChangeStrandB(sanitizeDnaInput(e.target.value))}
                />
                <StrandStrip
                  strand={analysis.strandB}
                  deletedPair={firstCollision ? firstCollision.delB : null}
                  label="Strand B bases"
                />
              </div>
            </div>

            {/* Visual SVG Deletion-Ball Overlap Diagram */}
            <div className="lab-visual-col">
              <div
                className={`verdict-banner${
                  hasCollision ? ' verdict-collision' : isSafe ? ' verdict-safe' : ' verdict-muted'
                }`}
                role="status"
                aria-live="polite"
              >
                {analysis.valid ? (
                  <>
                    <span className="verdict-badge mono">
                      {hasCollision
                        ? `${sharedCount} shared ${analysis.subLen}-mer${sharedCount > 1 ? 's' : ''}`
                        : `0 shared ${analysis.subLen}-mers`}
                    </span>
                    <span className="verdict-text">
                      {hasCollision ? 'Collision · cannot share a codebook' : 'Disjoint balls · valid code pair'}
                    </span>
                    <span className="verdict-hd mono">Hamming d = {analysis.hammingDistance}</span>
                  </>
                ) : (
                  <span className="verdict-text">{analysis.error}</span>
                )}
              </div>

              <div className="venn-wrap">
                <svg
                  viewBox="0 0 460 162"
                  className="venn-svg"
                  role="img"
                  aria-label={
                    analysis.valid
                      ? `Two-deletion balls: Strand A has ${analysis.ballA.length} subsequences, Strand B has ${analysis.ballB.length}, overlap ${sharedCount}.`
                      : 'Waiting for equal-length DNA strands of 6 to 10 bases.'
                  }
                >
                  {/* Circle A (exact 42-40-58 Pythagorean lens when colliding) */}
                  <circle
                    cx={hasCollision ? 188 : 144}
                    cy="74"
                    r="58"
                    fill={hasCollision ? '#FAF0ED' : '#EBF6F2'}
                    fillOpacity="0.82"
                    stroke={hasCollision ? '#C84B31' : '#16735B'}
                    strokeWidth="1.6"
                  />
                  {/* Circle B */}
                  <circle
                    cx={hasCollision ? 272 : 316}
                    cy="74"
                    r="58"
                    fill="#EEF3FC"
                    fillOpacity="0.78"
                    stroke="#2457C5"
                    strokeWidth="1.6"
                  />
                  {/* Exact geometric intersection lens (cx=188/272, cy=74, r=58 -> y=34..114) */}
                  {hasCollision && (
                    <path
                      d="M 230 34 A 58 58 0 0 1 230 114 A 58 58 0 0 1 230 34 Z"
                      fill="#C84B31"
                      fillOpacity="0.16"
                      stroke="#C84B31"
                      strokeWidth="1.4"
                    />
                  )}

                  <text
                    x={hasCollision ? 166 : 144}
                    y="64"
                    textAnchor="middle"
                    className="svg-label-mono"
                    fill="#14181F"
                  >
                    B₂(A)
                  </text>
                  <text
                    x={hasCollision ? 166 : 144}
                    y="88"
                    textAnchor="middle"
                    className="svg-count-mono"
                    fill={hasCollision ? '#A63923' : '#16735B'}
                  >
                    {analysis.valid ? analysis.ballA.length : '—'}
                  </text>

                  <text
                    x={hasCollision ? 294 : 316}
                    y="64"
                    textAnchor="middle"
                    className="svg-label-mono"
                    fill="#14181F"
                  >
                    B₂(B)
                  </text>
                  <text
                    x={hasCollision ? 294 : 316}
                    y="88"
                    textAnchor="middle"
                    className="svg-count-mono"
                    fill="#2457C5"
                  >
                    {analysis.valid ? analysis.ballB.length : '—'}
                  </text>

                  <text
                    x="230"
                    y="66"
                    textAnchor="middle"
                    className="svg-sub-label"
                    fill={hasCollision ? '#A63923' : '#5C6573'}
                  >
                    ∩
                  </text>
                  <text
                    x="230"
                    y="88"
                    textAnchor="middle"
                    className="svg-count-mono"
                    fill={hasCollision ? '#C84B31' : '#16735B'}
                  >
                    {analysis.valid ? sharedCount : '—'}
                  </text>

                  {firstCollision && (
                    <g>
                      <rect
                        x="122"
                        y="138"
                        width="216"
                        height="20"
                        rx="2"
                        fill="#FAF0ED"
                        stroke="#E8CBC2"
                        strokeWidth="1"
                      />
                      <text
                        x="230"
                        y="152"
                        textAnchor="middle"
                        className="svg-witness-mono"
                        fill="#A63923"
                      >
                        {`Match ${firstCollision.subseq} · del A(${firstCollision.delA[0]},${firstCollision.delA[1]}) B(${firstCollision.delB[0]},${firstCollision.delB[1]})`}
                      </text>
                    </g>
                  )}
                </svg>
              </div>
            </div>
          </div>

          {analysis.valid && (
            <div className="subseq-columns">
              <div className="subseq-box">
                <div className="subseq-head">
                  <span className="subseq-title">
                    Strand A length-{analysis.subLen} strings
                  </span>
                  <span className="mono subseq-count">{analysis.ballA.length} distinct</span>
                </div>
                <div className="chip-grid">
                  {sortedBallA.map((item) => {
                    const hit = analysis.collisionSet.has(item.subseq);
                    return (
                      <span
                        key={item.subseq}
                        className={`subseq-chip mono${hit ? ' chip-collision' : ''}`}
                        title={`Delete indices ${item.delPair[0]} and ${item.delPair[1]}`}
                      >
                        {item.subseq}
                        {hit && (
                          <span className="chip-del">
                            −{item.delPair[0]},{item.delPair[1]}
                          </span>
                        )}
                      </span>
                    );
                  })}
                </div>
              </div>

              <div className="subseq-box">
                <div className="subseq-head">
                  <span className="subseq-title">
                    Strand B length-{analysis.subLen} strings
                  </span>
                  <span className="mono subseq-count">{analysis.ballB.length} distinct</span>
                </div>
                <div className="chip-grid">
                  {sortedBallB.map((item) => {
                    const hit = analysis.collisionSet.has(item.subseq);
                    return (
                      <span
                        key={item.subseq}
                        className={`subseq-chip mono${hit ? ' chip-collision' : ''}`}
                        title={`Delete indices ${item.delPair[0]} and ${item.delPair[1]}`}
                      >
                        {item.subseq}
                        {hit && (
                          <span className="chip-del">
                            −{item.delPair[0]},{item.delPair[1]}
                          </span>
                        )}
                      </span>
                    );
                  })}
                </div>
              </div>
            </div>
          )}
        </div>
      </div>
    </section>
  );
}
