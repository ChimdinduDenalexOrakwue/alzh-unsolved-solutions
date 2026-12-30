import { useMemo, useState } from 'react';
import data from '../data/combinatoricsData.json';
import { analyzePair, sanitizeDnaInput } from '../engine/deletionBalls.ts';
import { InfoTooltip } from './InfoTooltip.tsx';
import { VideoExplainer } from './VideoExplainer.tsx';

const SHORT_PRESET_LABELS: Record<string, string> = {
  'n6-safe': 'n=6 Safe',
  'n6-collide': 'n=6 Match',
  'n8-safe': 'n=8 Safe',
  'n8-collide': 'n=8 Match',
  'n10-safe': 'n=10 Safe',
};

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
            title={`Position ${idx}: ${base}`}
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
  const [showSubseqs, setShowSubseqs] = useState(true);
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
            <h1 className="hero-title">
              DNA Deletion Bounds{' '}
              <InfoTooltip
                ariaLabel="About DNA two-deletion codes and checked proofs"
                title="Storing Data in DNA Without Ambiguity"
                content="When digital data is stored in DNA strands, synthesis and reading can drop letters at random. If two different strands can shrink to the exact same shorter string after losing two letters, a reader can no longer tell them apart. This explorer lets you test deletion collisions directly and inspect machine-checkable math bounds on DNA storage capacity and universal hitting sets."
              />
            </h1>
          </div>
        </div>

        {/* Explainer Cinema Stage */}
        <VideoExplainer
          slug="dna_storage_bounds"
          title="How Much Data Can You Pack Into DNA Without Typos?"
          durationLabel="2:45"
          version="d1dcfda6"
        />

        {/* Interactive DNA 2-Deletion Collision Tester */}
        <div className="panel lab-panel">
          <div className="panel-header">
            <div className="panel-title-group">
              <h2 className="panel-title">Collision Tester</h2>
              <InfoTooltip
                ariaLabel="2-deletion ball rule"
                title="When Two Strands Collide"
                content="Two DNA strands of length n can sit in the same two-deletion codebook only if dropping any 2 letters from Strand A never produces the same shorter string as dropping 2 letters from Strand B."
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
                  {SHORT_PRESET_LABELS[preset.id] ?? preset.label}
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
                    |B₂|={analysis.valid ? analysis.ballA.length : '—'}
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
                    |B₂|={analysis.valid ? analysis.ballB.length : '—'}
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
                        ? `${sharedCount} shared`
                        : '0 shared'}
                    </span>
                    <span className="verdict-text">
                      {hasCollision ? 'Collision' : 'Valid pair'}
                    </span>
                    <span className="verdict-hd mono">d={analysis.hammingDistance}</span>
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
            <div className="subseq-toggle-wrap">
              <div
                className="subseq-head"
                style={{
                  padding: showSubseqs ? '12px 18px 0' : '12px 18px 14px',
                  marginBottom: 0,
                }}
              >
                <span className="subseq-title mono">
                  {hasCollision
                    ? `Matches: ${analysis.collisions.slice(0, 4).map((c) => c.subseq).join(', ')}${analysis.collisions.length > 4 ? '…' : ''}`
                    : `${analysis.ballA.length} vs ${analysis.ballB.length} disjoint ${analysis.subLen}-mers`}
                </span>
                <button
                  type="button"
                  className="pill-btn mono"
                  aria-expanded={showSubseqs}
                  onClick={() => setShowSubseqs((v) => !v)}
                >
                  {showSubseqs ? 'Hide strings' : `All ${analysis.ballA.length + analysis.ballB.length} strings`}
                </button>
              </div>

              {showSubseqs && (
                <div className="subseq-columns">
                  <div className="subseq-box">
                    <div className="subseq-head">
                      <span className="subseq-title">Strand A ({analysis.ballA.length})</span>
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
                      <span className="subseq-title">Strand B ({analysis.ballB.length})</span>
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
          )}
        </div>
      </div>
    </section>
  );
}
