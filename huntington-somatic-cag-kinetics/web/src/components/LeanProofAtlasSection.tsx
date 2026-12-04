import { useMemo, useState } from 'react';
import {
  LEAN_FILE_BASE_URL,
  LEAN_PROOF_GROUPS,
  LEAN_TOTAL_LINES,
  LEAN_TOTAL_THEOREMS,
  type ProofCategory,
} from '../engine/leanAtlas.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

const FILTER_TABS: ReadonlyArray<{ id: ProofCategory; label: string }> = [
  { id: 'all', label: 'All' },
  { id: 'single-snapshot', label: 'Single Snapshot' },
  { id: 'two-age', label: 'Two-Age Recovery' },
  { id: 'cohort-paradox', label: 'Cohort Paradox' },
  { id: 'conditioning', label: 'Information & Conditioning' },
];

export function LeanProofAtlasSection() {
  const [activeCategory, setActiveCategory] = useState<ProofCategory>('all');

  const counts = useMemo(() => {
    const map: Record<ProofCategory, number> = {
      all: 0,
      'single-snapshot': 0,
      'two-age': 0,
      'cohort-paradox': 0,
      conditioning: 0,
    };
    for (const grp of LEAN_PROOF_GROUPS) {
      map.all += grp.theorems.length;
      map[grp.category] += grp.theorems.length;
    }
    return map;
  }, []);

  const visibleGroups = useMemo(
    () =>
      activeCategory === 'all'
        ? LEAN_PROOF_GROUPS
        : LEAN_PROOF_GROUPS.filter((g) => g.category === activeCategory),
    [activeCategory]
  );

  const visibleTheoremCount = visibleGroups.reduce((s, g) => s + g.theorems.length, 0);

  return (
    <section id="lean-atlas" className="band-section">
      <div className="container">
        <div className="section-head-row">
          <div className="section-head-copy">
            <p className="eyebrow mono">MACHINE-CHECKED FORMALIZATION · LEAN 4 v4.33.1</p>
            <div className="heading-with-tip">
              <h2 className="section-title">
                36 core theorems verified with zero gaps
              </h2>
              <InfoTooltip
                ariaLabel="What does Lean 4 zero-sorry verification guarantee?"
                title="Formal Machine Verification"
                content="Every theorem in HuntingtonCAG.lean (5,360 lines) is checked step by step by the Lean 4 kernel using only standard math axioms (propext, Classical.choice, Quot.sound). Zero unproven gaps (zero sorry) and zero edge-case shortcuts."
              />
            </div>
            <p className="section-intro">
              Click any theorem chip below to jump straight to its exact line in{' '}
              <code className="inline-code">HuntingtonCAG.lean</code> on GitHub.
            </p>
          </div>

          <div className="lean-cert-strip mono">
            <span className="cert-pill cert-pill-pine">
              {LEAN_TOTAL_THEOREMS} Core Theorems
            </span>
            <span className="cert-pill">{LEAN_TOTAL_LINES.toLocaleString()} Lines</span>
            <span className="cert-pill">0 sorry</span>
            <span className="cert-pill">Standard Axioms Only</span>
          </div>
        </div>

        {/* Filter Bar */}
        <div className="atlas-filter-row">
          <div className="segmented-tabs atlas-tabs" role="tablist" aria-label="Filter Lean theorems">
            {FILTER_TABS.map((tab) => {
              const isActive = activeCategory === tab.id;
              return (
                <button
                  key={tab.id}
                  type="button"
                  role="tab"
                  aria-selected={isActive}
                  className={`seg-btn${isActive ? ' active' : ''}`}
                  onClick={() => setActiveCategory(tab.id)}
                >
                  {tab.label}{' '}
                  <span className="tab-count mono">({counts[tab.id]})</span>
                </button>
              );
            })}
          </div>
          <span className="atlas-showing mono">
            Showing {visibleTheoremCount} of {LEAN_TOTAL_THEOREMS} theorems
          </span>
        </div>

        {/* Crisp 2-Column Editorial Theorem Ledger */}
        <div className="atlas-grid">
          {visibleGroups.map((grp) => (
            <article key={grp.id} className="atlas-card">
              <div className="atlas-card-top">
                <div className="atlas-card-tags">
                  <span className="atlas-paper-ref mono">{grp.paperRef}</span>
                  <span className={`atlas-cat-tag cat-${grp.category}`}>
                    {grp.categoryLabel}
                  </span>
                </div>
                <a
                  href={`${LEAN_FILE_BASE_URL}#L${grp.startLine}-L${grp.endLine}`}
                  target="_blank"
                  rel="noreferrer"
                  className="atlas-line-link mono"
                >
                  {grp.lineRange} ↗
                </a>
              </div>

              <h3 className="atlas-card-title">{grp.label}</h3>
              <p className="atlas-card-summary">{grp.plainSummary}</p>

              <div className="theorem-chip-list">
                {grp.theorems.map((thm) => (
                  <a
                    key={thm.name}
                    href={`${LEAN_FILE_BASE_URL}#L${thm.line}`}
                    target="_blank"
                    rel="noreferrer"
                    className="theorem-chip mono"
                    title={`Open ${thm.name} at line ${thm.line} on GitHub`}
                  >
                    <span>{thm.name}</span>
                    <span className="chip-line">L{thm.line}</span>
                  </a>
                ))}
              </div>
            </article>
          ))}
        </div>
      </div>
    </section>
  );
}
