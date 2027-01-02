import { useState } from 'react';
import {
  PAPER_DOI_URL,
  PROBLEM_REF_URL,
  RESEARCH_HUB_URL,
  type LeiCnsPreset,
} from './data/types.ts';
import { AdDrugExplorerSection } from './components/AdDrugExplorerSection.tsx';
import { BenchmarkExplorerSection } from './components/BenchmarkExplorerSection.tsx';
import { BbbEmblem, HeroBbbSvgDesktop, HeroBbbSvgMobile } from './components/Icons.tsx';
import { InfoTooltip } from './components/InfoTooltip.tsx';
import { LeiCnsPkSection } from './components/LeiCnsPkSection.tsx';
import { ProjectSwitcher } from './components/ProjectSwitcher.tsx';
import { QuickstartAndFooter } from './components/QuickstartAndFooter.tsx';
import { TransporterIonizationSection } from './components/TransporterIonizationSection.tsx';
import { VideoExplainer } from './components/VideoExplainer.tsx';

type ActiveNav = 'benchmarks' | 'leicns-pk' | 'transporters-pka' | 'ad-explorer' | 'quickstart';

export function App() {
  const [activeNav, setActiveNav] = useState<ActiveNav>('benchmarks');
  const [simPreset, setSimPreset] = useState<LeiCnsPreset | null>(null);

  const handleLoadInSimulator = (preset: LeiCnsPreset) => {
    setSimPreset(preset);
    setActiveNav('leicns-pk');
    const el = document.getElementById('leicns-pk');
    if (el) el.scrollIntoView({ behavior: 'smooth', block: 'start' });
  };

  return (
    <div className="page-shell">
      <header className="site-header">
        <div className="container header-inner">
          <div className="header-left">
            <a href={RESEARCH_HUB_URL} className="header-hub-link">
              <span aria-hidden="true">←</span>
              <span>All Research</span>
            </a>
            <span className="header-left-sep" aria-hidden="true" />
            <a href="#top" className="brand-link" onClick={() => setActiveNav('benchmarks')}>
              <BbbEmblem />
              <span>Brain Barrier</span>
            </a>

            <nav className="nav-links" aria-label="Primary navigation">
              <a
                href="#benchmarks"
                className={`nav-link${activeNav === 'benchmarks' ? ' active' : ''}`}
                onClick={() => setActiveNav('benchmarks')}
              >
                Accuracy
              </a>
              <a
                href="#leicns-pk"
                className={`nav-link${activeNav === 'leicns-pk' ? ' active' : ''}`}
                onClick={() => setActiveNav('leicns-pk')}
              >
                Simulator
              </a>
              <a
                href="#transporters-pka"
                className={`nav-link${activeNav === 'transporters-pka' ? ' active' : ''}`}
                onClick={() => setActiveNav('transporters-pka')}
              >
                Pumps &amp; pH
              </a>
              <a
                href="#ad-explorer"
                className={`nav-link${activeNav === 'ad-explorer' ? ' active' : ''}`}
                onClick={() => setActiveNav('ad-explorer')}
              >
                Drugs
              </a>
              <a
                href="#quickstart"
                className={`nav-link${activeNav === 'quickstart' ? ' active' : ''}`}
                onClick={() => setActiveNav('quickstart')}
              >
                Run
              </a>
            </nav>
          </div>

          <div className="header-right">
            <ProjectSwitcher currentId="bbb" />
            <span className="header-sep" aria-hidden="true" />
            <a
              href={PAPER_DOI_URL}
              target="_blank"
              rel="noreferrer"
              className="header-ext"
              title="Zenodo Concept DOI 10.5281/zenodo.25245313"
            >
              <span>Paper</span>
            </a>
            <a
              href={PROBLEM_REF_URL}
              target="_blank"
              rel="noreferrer"
              className="header-ext"
              title="Alzheimer's blood-brain barrier problem statement"
            >
              <span>Problem</span>
            </a>
          </div>

          <div className="mobile-header-links">
            <a href={RESEARCH_HUB_URL} className="mobile-hub-link" aria-label="All Research Hub">
              ← Hub
            </a>
            <ProjectSwitcher currentId="bbb" compact />
          </div>
        </div>
      </header>

      <main id="top">
        <section className="hero-section">
          <div className="container">
            <div className="hero-grid">
              <div className="hero-copy-col">
                <h1 className="hero-title">
                  Predicting drugs across the blood–brain barrier{' '}
                  <InfoTooltip
                    align="left"
                    ariaLabel="How drugs cross or get blocked by the blood-brain barrier"
                    title="How the blood–brain barrier works"
                    content="Blood vessels in the brain form a tight protective wall lined with microscopic exit pumps. Only free, unbound medicine that gets past those pumps can reach brain cells. This tool models free brain entry, 24-hour brain dosing, charge trapping, and Alzheimer's drug screening."
                  />
                </h1>
                <p className="hero-subtitle">
                  Models how free medicines cross the brain&apos;s protective wall, how exit pumps push drugs back out,
                  and why spinal fluid can mislead brain dosing.
                </p>

                <div className="hero-actions desktop-only-flex">
                  <a
                    href="#leicns-pk"
                    className="primary-btn"
                    onClick={() => setActiveNav('leicns-pk')}
                  >
                    Brain Simulator ↓
                  </a>
                  <a
                    href="#ad-explorer"
                    className="paper-link"
                    onClick={() => setActiveNav('ad-explorer')}
                  >
                    Explore Drugs ↓
                  </a>
                </div>
              </div>

              <div className="hero-visual-col">
                <div className="hero-diagram-frame">
                  <div className="desktop-only-block">
                    <HeroBbbSvgDesktop />
                  </div>
                  <div className="mobile-only-block">
                    <HeroBbbSvgMobile />
                  </div>
                </div>

                <a
                  href="#leicns-pk"
                  className="primary-btn mobile-hero-cta mobile-only-block"
                  onClick={() => setActiveNav('leicns-pk')}
                >
                  Brain Simulator ↓
                </a>
              </div>
            </div>
          </div>
        </section>

        <VideoExplainer
          slug="bbb_brain_entry"
          title="How Medicines Cross the Brain's Gatekeepers"
          duration="3:05"
          version="ba1d205b"
        />

        <BenchmarkExplorerSection />

        <LeiCnsPkSection externalPreset={simPreset} />

        <TransporterIonizationSection />

        <AdDrugExplorerSection onLoadInSimulator={handleLoadInSimulator} />

        <QuickstartAndFooter />
      </main>
    </div>
  );
}

export default App;
