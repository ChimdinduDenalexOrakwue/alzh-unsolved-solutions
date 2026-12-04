import { useState } from 'react';
import { AutopsyIllusionWorkbench } from './components/AutopsyIllusionWorkbench.tsx';
import { CohortParadoxSection } from './components/CohortParadoxSection.tsx';
import { ConditioningCliffSection } from './components/ConditioningCliffSection.tsx';
import { CagBrandEmblem, DocIcon, GitHubIcon, GridIcon } from './components/Icons.tsx';
import { LeanProofAtlasSection } from './components/LeanProofAtlasSection.tsx';
import {
  GITHUB_REPO_URL,
  ReproducibilityAndFooter,
  RESEARCH_HUB_URL,
  ZENODO_CONCEPT_DOI_URL,
} from './components/ReproducibilityAndFooter.tsx';

type ActiveNav = 'autopsy-illusion' | 'cohort-paradox' | 'residence-cliff' | 'lean-atlas';

export function App() {
  const [activeNav, setActiveNav] = useState<ActiveNav>('autopsy-illusion');

  return (
    <div className="page-shell">
      <header className="site-header">
        <div className="container header-inner">
          <div className="header-left">
            <a
              href="#autopsy-illusion"
              className="brand-link"
              onClick={() => setActiveNav('autopsy-illusion')}
            >
              <CagBrandEmblem />
              <span>CAG Kinetics</span>
            </a>

            <nav className="nav-links" aria-label="Primary navigation">
              <a
                href="#autopsy-illusion"
                className={`nav-link${activeNav === 'autopsy-illusion' ? ' active' : ''}`}
                onClick={() => setActiveNav('autopsy-illusion')}
              >
                Autopsy Illusion
              </a>
              <a
                href="#cohort-paradox"
                className={`nav-link${activeNav === 'cohort-paradox' ? ' active' : ''}`}
                onClick={() => setActiveNav('cohort-paradox')}
              >
                Cohort Paradox
              </a>
              <a
                href="#residence-cliff"
                className={`nav-link${activeNav === 'residence-cliff' ? ' active' : ''}`}
                onClick={() => setActiveNav('residence-cliff')}
              >
                150-CAG Cliff
              </a>
              <a
                href="#lean-atlas"
                className={`nav-link${activeNav === 'lean-atlas' ? ' active' : ''}`}
                onClick={() => setActiveNav('lean-atlas')}
              >
                Lean 4 Proofs
              </a>
            </nav>
          </div>

          <div className="header-right">
            <a
              href={RESEARCH_HUB_URL}
              target="_blank"
              rel="noreferrer"
              className="header-ext"
            >
              <GridIcon />
              <span>Research Hub</span>
            </a>
            <a
              href={ZENODO_CONCEPT_DOI_URL}
              target="_blank"
              rel="noreferrer"
              className="header-ext"
            >
              <DocIcon />
              <span>Zenodo DOI</span>
            </a>
            <a
              href={GITHUB_REPO_URL}
              target="_blank"
              rel="noreferrer"
              className="header-ext header-ext-strong"
            >
              <GitHubIcon />
              <span>GitHub</span>
            </a>
          </div>

          <div className="mobile-header-links">
            <a
              href="#cohort-paradox"
              className="mobile-nav-link"
              onClick={() => setActiveNav('cohort-paradox')}
            >
              Paradox
            </a>
            <a
              href="#residence-cliff"
              className="mobile-nav-link"
              onClick={() => setActiveNav('residence-cliff')}
            >
              150-CAG
            </a>
            <a
              href={ZENODO_CONCEPT_DOI_URL}
              target="_blank"
              rel="noreferrer"
              className="mobile-nav-link"
            >
              DOI
            </a>
            <a
              href={GITHUB_REPO_URL}
              target="_blank"
              rel="noreferrer"
              className="mobile-nav-icon"
              aria-label="Huntington CAG Kinetics on GitHub"
            >
              <GitHubIcon />
            </a>
          </div>
        </div>
      </header>

      <main>
        {/* Above-the-Fold Hero + Theorem 1 Viral Visual Workbench */}
        <AutopsyIllusionWorkbench />

        {/* Module 2: Theorem 3 5-Allele Cohort Paradox & Theorem 2 Two-Age Shatter */}
        <CohortParadoxSection />

        {/* Module 3: 5.7-Hour Residence-Time Cliff & 10^7x Loewner DPI Collapse */}
        <ConditioningCliffSection />

        {/* Module 4: 36-Theorem Machine-Checked Lean 4 Proof Atlas */}
        <LeanProofAtlasSection />

        {/* Module 5: Local Reproducibility Console, Honest Limits, Glossary & Footer */}
        <ReproducibilityAndFooter />
      </main>
    </div>
  );
}

export default App;
