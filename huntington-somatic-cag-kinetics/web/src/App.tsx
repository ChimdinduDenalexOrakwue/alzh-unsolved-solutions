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
                5-Group Paradox
              </a>
              <a
                href="#residence-cliff"
                className={`nav-link${activeNav === 'residence-cliff' ? ' active' : ''}`}
                onClick={() => setActiveNav('residence-cliff')}
              >
                150-Repeat Cliff
              </a>
              <a
                href="#lean-atlas"
                className={`nav-link${activeNav === 'lean-atlas' ? ' active' : ''}`}
                onClick={() => setActiveNav('lean-atlas')}
              >
                Math Proofs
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
              <span>Paper DOI</span>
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
              5-Group
            </a>
            <a
              href="#residence-cliff"
              className="mobile-nav-link"
              onClick={() => setActiveNav('residence-cliff')}
            >
              150-Cliff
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
        {/* Hero + Module 1: The Autopsy Illusion */}
        <AutopsyIllusionWorkbench />

        {/* Module 2: The 5-Group Paradox & Adding a Second Age */}
        <CohortParadoxSection />

        {/* Module 3: The 5.7-Hour Cliff at 150 Repeats */}
        <ConditioningCliffSection />

        {/* Module 4: 36 Machine-Checked Math Proofs */}
        <LeanProofAtlasSection />

        {/* Module 5: Reproduce Locally, Technical Details, Honest Limits, Words & Footer */}
        <ReproducibilityAndFooter />
      </main>
    </div>
  );
}

export default App;
