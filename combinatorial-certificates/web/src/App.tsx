import { useState } from 'react';
import data from './data/combinatoricsData.json';
import { CertificateLedgerSection } from './components/CertificateLedgerSection.tsx';
import { CollisionLabSection } from './components/CollisionLabSection.tsx';
import { DnaFrontierSection } from './components/DnaFrontierSection.tsx';
import { CombBrandEmblem, DocIcon, GitHubIcon, GridIcon } from './components/Icons.tsx';
import { VerifyAndFooterSection } from './components/VerifyAndFooterSection.tsx';

type ActiveNav = 'collision-lab' | 'dna-frontier' | 'proof-ledger' | 'verify';

export function App() {
  const initialPreset = data.collisionPresets[1]; // Start on n=6 Collision to immediately visualize overlap
  const [activeNav, setActiveNav] = useState<ActiveNav>('collision-lab');
  const [strandA, setStrandA] = useState<string>(initialPreset.strandA);
  const [strandB, setStrandB] = useState<string>(initialPreset.strandB);
  const [activePresetId, setActivePresetId] = useState<string | null>(initialPreset.id);

  const handleSelectPreset = (id: string, a: string, b: string) => {
    setActivePresetId(id);
    setStrandA(a);
    setStrandB(b);
  };

  const handleLoadCodebookPair = (n: number, a: string, b: string) => {
    const match = data.collisionPresets.find(
      (p) => p.n === n && p.strandA === a && p.strandB === b
    );
    setActivePresetId(match ? match.id : null);
    setStrandA(a);
    setStrandB(b);
    setActiveNav('collision-lab');
    document.getElementById('collision-lab')?.scrollIntoView({ behavior: 'smooth' });
  };

  return (
    <div className="page-shell">
      <header className="site-header">
        <div className="container header-inner">
          <div className="header-left">
            <a
              href="#collision-lab"
              className="brand-link"
              onClick={() => setActiveNav('collision-lab')}
            >
              <CombBrandEmblem />
              <span>Combinatorial Certificates</span>
            </a>

            <nav className="nav-links" aria-label="Primary navigation">
              <a
                href="#collision-lab"
                className={`nav-link${activeNav === 'collision-lab' ? ' active' : ''}`}
                onClick={() => setActiveNav('collision-lab')}
              >
                Collision Lab
              </a>
              <a
                href="#dna-frontier"
                className={`nav-link${activeNav === 'dna-frontier' ? ' active' : ''}`}
                onClick={() => setActiveNav('dna-frontier')}
              >
                DNA Frontier
              </a>
              <a
                href="#proof-ledger"
                className={`nav-link${activeNav === 'proof-ledger' ? ' active' : ''}`}
                onClick={() => setActiveNav('proof-ledger')}
              >
                Proof Ledger
              </a>
              <a
                href="#verify"
                className={`nav-link${activeNav === 'verify' ? ' active' : ''}`}
                onClick={() => setActiveNav('verify')}
              >
                Verify
              </a>
            </nav>
          </div>

          <div className="header-right">
            <a
              href={data.metadata.researchHubUrl}
              target="_blank"
              rel="noreferrer"
              className="header-ext"
            >
              <GridIcon />
              <span>Research Hub</span>
            </a>
            <a
              href={data.metadata.conceptDoiUrl}
              target="_blank"
              rel="noreferrer"
              className="header-ext"
            >
              <DocIcon />
              <span>Paper DOI</span>
            </a>
            <a
              href={data.metadata.repoUrl}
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
              href="#dna-frontier"
              className="mobile-nav-link"
              onClick={() => setActiveNav('dna-frontier')}
            >
              Frontier
            </a>
            <a
              href="#proof-ledger"
              className="mobile-nav-link"
              onClick={() => setActiveNav('proof-ledger')}
            >
              Ledger
            </a>
            <a
              href={data.metadata.conceptDoiUrl}
              target="_blank"
              rel="noreferrer"
              className="mobile-nav-link"
            >
              DOI
            </a>
            <a
              href={data.metadata.repoUrl}
              target="_blank"
              rel="noreferrer"
              className="mobile-nav-icon"
              aria-label="Combinatorial Certificates on GitHub"
            >
              <GitHubIcon />
            </a>
          </div>
        </div>
      </header>

      <main>
        <CollisionLabSection
          strandA={strandA}
          strandB={strandB}
          activePresetId={activePresetId}
          onChangeStrandA={(v) => {
            setActivePresetId(null);
            setStrandA(v);
          }}
          onChangeStrandB={(v) => {
            setActivePresetId(null);
            setStrandB(v);
          }}
          onSelectPreset={handleSelectPreset}
        />

        <DnaFrontierSection onLoadCodebookPair={handleLoadCodebookPair} />

        <CertificateLedgerSection />

        <VerifyAndFooterSection />
      </main>
    </div>
  );
}

export default App;
