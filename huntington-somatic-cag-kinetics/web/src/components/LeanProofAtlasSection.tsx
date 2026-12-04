import { useMemo, useState } from 'react';
import {
  LEAN_FILE_BASE_URL,
  LEAN_PROOF_GROUPS,
  LEAN_TOTAL_LINES,
  LEAN_TOTAL_THEOREMS,
  PROOF_CATEGORY_SUMMARIES,
  type ProofCategory,
} from '../engine/leanAtlas.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

const FILTER_TABS: ReadonlyArray<{ id: ProofCategory; label: string }> = [
  { id: 'all', label: 'All' },
  { id: 'single-snapshot', label: '1. Single Autopsy' },
  { id: 'two-age', label: '2. Two-Age Recovery' },
  { id: 'cohort-paradox', label: '3. 5-Group Paradox' },
  { id: 'conditioning', label: '4. 150-Repeat Cliff' },
];

export function LeanProofAtlasSection() {
  const [browseOpen, setBrowseOpen] = useState<boolean>(false);
  const [activeCategory, setActiveCategory] = useState<ProofCategory>('all');
  const [query, setQuery] = useState<string>('');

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

  const visibleGroups = useMemo(() => {
    const q = query.trim().toLowerCase();
    return LEAN_PROOF_GROUPS.filter((g) => {
      if (activeCategory !== 'all' && g.category !== activeCategory) return false;
      if (!q) return true;
      return (
        g.label.toLowerCase().includes(q) ||
        g.paperRef.toLowerCase().includes(q) ||
        g.plainSummary.toLowerCase().includes(q) ||
        g.theorems.some((t) => t.name.toLowerCase().includes(q))
      );
    });
  }, [activeCategory, query]);

  const visibleTheoremCount = visibleGroups.reduce((s, g) => s + g.theorems.length, 0);

  const openCategory = (cat: ProofCategory) => {
    setActiveCategory(cat);
    setBrowseOpen(true);
  };

  return (
    <section id="lean-atlas" className="band-section">
      <div className="container">
        <div className="section-head-row">
          <div className="section-head-copy">
            <h2 className="section-title section-title-with-tip">
              36 machine-checked math proofs — zero gaps{' '}
              <InfoTooltip
                ariaLabel="What does Lean 4 machine-checked verification mean?"
                title="Checked Line by Line in Lean 4"
                content="Every theorem in HuntingtonCAG.lean (5,360 lines, Lean 4 v4.33.1) is checked by a computer proof verifier using only standard math axioms (propext, Classical.choice, Quot.sound), with zero unproven steps (0 sorry)."
              />
            </h2>
            <p className="section-intro">
              A computer proof checker verified every logical step of all four results from basic
              rules, with zero skipped steps.
            </p>
          </div>

          <div className="lean-cert-strip mono">
            <span className="cert-pill cert-pill-pine">{LEAN_TOTAL_THEOREMS} Proofs</span>
            <span className="cert-pill">{LEAN_TOTAL_LINES.toLocaleString()} Lines</span>
            <span className="cert-pill">0 Unproven Steps</span>
          </div>
        </div>

        {/* 4 Clean Plain-English Summary Cards */}
        <div className="proof-summary-grid">
          {PROOF_CATEGORY_SUMMARIES.map((card) => (
            <button
              key={card.id}
              type="button"
              className={`proof-summary-card cat-accent-${card.id}`}
              onClick={() => openCategory(card.id)}
            >
              <div className="proof-summary-top">
                <h3 className="proof-summary-title">
                  {card.number}. {card.title}
                </h3>
                <span className="proof-summary-count mono">{card.theoremCount} proofs</span>
              </div>
              <p className="proof-summary-text">{card.summary}</p>
            </button>
          ))}
        </div>

        {/* Clean Expandable Searchable 36-Theorem Table */}
        <div className="proof-browser-panel">
          <button
            type="button"
            className="proof-browser-toggle"
            aria-expanded={browseOpen}
            onClick={() => setBrowseOpen((v) => !v)}
          >
            <span className="proof-browser-toggle-left">
              <strong>Browse all 36 Lean 4 proofs</strong>
              <span className="proof-browser-sub mono">
                5,360 lines · 0 unproven steps (0 sorry) · standard axioms only · GitHub source links
              </span>
            </span>
            <span className="drawer-icon mono" aria-hidden="true">
              {browseOpen ? '−' : '+'}
            </span>
          </button>

          {browseOpen && (
            <div className="proof-browser-body">
              <div className="atlas-filter-row">
                <div
                  className="segmented-tabs atlas-tabs"
                  role="tablist"
                  aria-label="Filter math proofs"
                >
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

                <div className="atlas-search-wrap">
                  <input
                    type="search"
                    className="atlas-search-input"
                    aria-label="Search all 36 Lean 4 proofs"
                    placeholder="Search proofs or theorem names…"
                    value={query}
                    onChange={(e) => setQuery(e.target.value)}
                  />
                  <span className="atlas-showing mono">
                    {visibleTheoremCount} / {LEAN_TOTAL_THEOREMS}
                  </span>
                </div>
              </div>

              {visibleGroups.length === 0 ? (
                <p className="atlas-empty">No proofs matched &ldquo;{query}&rdquo;.</p>
              ) : (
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
              )}
            </div>
          )}
        </div>
      </div>
    </section>
  );
}
