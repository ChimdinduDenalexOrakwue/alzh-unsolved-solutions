export function BbbEmblem() {
  return (
    <svg className="brand-emblem" width="24" height="24" viewBox="0 0 44 44" fill="none" aria-hidden="true">
      <rect width="44" height="44" rx="4" fill="#14181F" />
      <rect x="18" y="7" width="8" height="30" rx="1.5" stroke="#FAF8F4" strokeWidth="1.8" />
      <path d="M7 16H35" stroke="#4EC39F" strokeWidth="2.1" strokeLinecap="round" />
      <path
        d="M31 12L36 16L31 20"
        stroke="#4EC39F"
        strokeWidth="2.1"
        strokeLinecap="round"
        strokeLinejoin="round"
      />
      <path d="M35 28H9" stroke="#E87158" strokeWidth="2.1" strokeLinecap="round" />
      <path
        d="M13 24L8 28L13 32"
        stroke="#E87158"
        strokeWidth="2.1"
        strokeLinecap="round"
        strokeLinejoin="round"
      />
    </svg>
  );
}

export function InfoIcon() {
  return (
    <svg className="info-svg" width="14" height="14" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <circle cx="8" cy="8" r="6.5" stroke="currentColor" strokeWidth="1.35" />
      <path
        d="M6.1 6.1C6.1 5.05 6.95 4.35 8.05 4.35C9.15 4.35 9.95 5 9.95 5.95C9.95 6.75 9.4 7.15 8.65 7.55C8.15 7.82 7.95 8.1 7.95 8.75V9.1"
        stroke="currentColor"
        strokeWidth="1.35"
        strokeLinecap="round"
      />
      <circle cx="8" cy="11.35" r="0.8" fill="currentColor" />
    </svg>
  );
}

export function ClipboardIcon() {
  return (
    <svg width="13" height="13" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <rect x="5" y="2.5" width="8.5" height="10.5" rx="1.5" stroke="currentColor" strokeWidth="1.3" />
      <path
        d="M3.2 5.2H2.8C2.1 5.2 1.6 5.7 1.6 6.4V13.2C1.6 13.9 2.1 14.4 2.8 14.4H9.6C10.3 14.4 10.8 13.9 10.8 13.2V12.8"
        stroke="currentColor"
        strokeWidth="1.3"
        strokeLinecap="round"
      />
    </svg>
  );
}

export function CheckIcon() {
  return (
    <svg width="13" height="13" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <path
        d="M3.2 8.4L6.4 11.6L12.8 4.8"
        stroke="currentColor"
        strokeWidth="1.6"
        strokeLinecap="round"
        strokeLinejoin="round"
      />
    </svg>
  );
}

export function HeroBbbSvgDesktop() {
  return (
    <svg
      className="responsive-svg"
      viewBox="0 0 680 264"
      role="img"
      aria-label="Diagram of drug movement from blood across the blood-brain barrier against exit pumps and entry carriers into brain fluid versus spinal fluid"
    >
      {/* Background compartments */}
      <rect x="8" y="14" width="160" height="236" rx="3" fill="#FAF0ED" stroke="#E9CFC7" />
      <rect x="184" y="14" width="194" height="236" rx="3" fill="#F3F0E8" stroke="#DFDDD5" />
      <rect x="394" y="14" width="278" height="134" rx="3" fill="#EBF6F2" stroke="#C4E2D7" />
      <rect x="394" y="164" width="278" height="86" rx="3" fill="#EEF3FC" stroke="#C9D8F7" />

      {/* Compartment Headers */}
      <text x="18" y="34" fill="#A63923" fontSize="10" fontWeight="600" fontFamily="JetBrains Mono, monospace">
        BLOOD (pH 7.4)
      </text>
      <text x="18" y="51" fill="#47505E" fontSize="9.8" fontFamily="IBM Plex Sans, sans-serif">
        Free drug in blood
      </text>

      <text x="196" y="34" fill="#14181F" fontSize="10" fontWeight="600" fontFamily="JetBrains Mono, monospace">
        BRAIN BARRIER
      </text>
      <text x="196" y="51" fill="#646E7D" fontSize="9.6" fontFamily="IBM Plex Sans, sans-serif">
        Tight wall · 3D pump pockets
      </text>

      <text x="406" y="34" fill="#16735B" fontSize="10" fontWeight="600" fontFamily="JetBrains Mono, monospace">
        BRAIN FLUID (pH 7.3)
      </text>
      <text x="406" y="51" fill="#47505E" fontSize="9.8" fontFamily="IBM Plex Sans, sans-serif">
        Target ratio: free brain / free blood
      </text>

      <text x="406" y="183" fill="#2457C5" fontSize="10" fontWeight="600" fontFamily="JetBrains Mono, monospace">
        SPINAL FLUID (CSF)
      </text>
      <text x="406" y="200" fill="#47505E" fontSize="9.6" fontFamily="IBM Plex Sans, sans-serif">
        Lacks P-gp pumps → ~3× higher than brain
      </text>

      {/* Passive diffusion arrow */}
      <line x1="154" y1="87" x2="400" y2="87" stroke="#16735B" strokeWidth="2" />
      <polygon points="404,87 395,82.5 395,91.5" fill="#16735B" />
      <rect x="211" y="75" width="140" height="22" rx="2" fill="#FFFFFF" stroke="#C4E2D7" />
      <text x="281" y="89.5" textAnchor="middle" fill="#16735B" fontSize="9.5" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Passive crossing
      </text>

      {/* Active Efflux arrow (Brain -> Blood) */}
      <line x1="402" y1="127" x2="158" y2="127" stroke="#C84B31" strokeWidth="2.2" />
      <polygon points="152,127 161,122.5 161,131.5" fill="#C84B31" />
      <rect x="197" y="115" width="168" height="24" rx="2" fill="#FFFFFF" stroke="#E9CFC7" />
      <text x="281" y="130.5" textAnchor="middle" fill="#A63923" fontSize="8.9" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Exit pumps (P-gp, BCRP, OAT3)
      </text>

      {/* Active Uptake arrow (Blood -> Brain) */}
      <line x1="154" y1="168" x2="386" y2="168" stroke="#2457C5" strokeWidth="1.8" strokeDasharray="4 3" />
      <polygon points="390,168 381,163.5 381,172.5" fill="#2457C5" />
      <rect x="206" y="156" width="150" height="22" rx="2" fill="#FFFFFF" stroke="#C9D8F7" />
      <text x="281" y="170.5" textAnchor="middle" fill="#2457C5" fontSize="9.2" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Entry carriers (H⁺/OC)
      </text>

      {/* Bulk Flow ECF -> CSF */}
      <line x1="533" y1="148" x2="533" y2="162" stroke="#646E7D" strokeWidth="1.6" />
      <polygon points="533,166 529,158 537,158" fill="#646E7D" />
      <text x="543" y="159" fill="#646E7D" fontSize="9.2" fontFamily="IBM Plex Sans, sans-serif">
        Fluid flow
      </text>

      {/* Formula pill inside Brain ECF */}
      <rect x="406" y="66" width="254" height="68" rx="2" fill="#FFFFFF" stroke="#C4E2D7" />
      <text x="414" y="84" fill="#14181F" fontSize="9.0" fontWeight="600" fontFamily="JetBrains Mono, monospace">
        K_p,uu = (in + passive) / (out + flow)
      </text>
      <text x="414" y="103" fill="#47505E" fontSize="9.6" fontFamily="IBM Plex Sans, sans-serif">
        Diazepam: 1.07 (enters) · Loperamide: 0.007
      </text>
      <text x="414" y="121" fill="#646E7D" fontSize="8.8" fontFamily="IBM Plex Sans, sans-serif">
        Trapping in cells (pH 7.0) &amp; lysosomes (5.0)
      </text>

      {/* Bottom plasma note */}
      <rect x="18" y="198" width="140" height="40" rx="2" fill="#FFFFFF" stroke="#E9CFC7" />
      <text x="26" y="214" fill="#14181F" fontSize="9.2" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        New drug families
      </text>
      <text x="26" y="229" fill="#646E7D" fontSize="8.6" fontFamily="IBM Plex Sans, sans-serif">
        Direct brain ratios only
      </text>

      {/* Bottom barrier note */}
      <rect x="196" y="198" width="170" height="40" rx="2" fill="#FFFFFF" stroke="#DFDDD5" />
      <text x="206" y="214" fill="#14181F" fontSize="9.2" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Quantum solvation
      </text>
      <text x="206" y="229" fill="#646E7D" fontSize="8.6" fontFamily="IBM Plex Sans, sans-serif">
        Acidity (pKa) + floor model
      </text>

      {/* CSF box metrics */}
      <text x="406" y="220" fill="#2457C5" fontSize="9.0" fontFamily="IBM Plex Sans, sans-serif">
        Human spinal fluid reads ~3.0× too high
      </text>
      <text x="406" y="236" fill="#646E7D" fontSize="9.0" fontFamily="IBM Plex Sans, sans-serif">
        Spinal taps miss brain exit pumps
      </text>
    </svg>
  );
}

export function HeroBbbSvgMobile() {
  return (
    <svg
      className="responsive-svg"
      viewBox="0 0 340 150"
      role="img"
      aria-label="Blood-brain barrier transport diagram"
    >
      <rect x="6" y="8" width="94" height="134" rx="3" fill="#FAF0ED" stroke="#E9CFC7" />
      <rect x="110" y="8" width="112" height="134" rx="3" fill="#F3F0E8" stroke="#DFDDD5" />
      <rect x="232" y="8" width="102" height="78" rx="3" fill="#EBF6F2" stroke="#C4E2D7" />
      <rect x="232" y="94" width="102" height="48" rx="3" fill="#EEF3FC" stroke="#C9D8F7" />

      <text x="14" y="27" fill="#A63923" fontSize="10" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Blood
      </text>
      <text x="118" y="27" fill="#14181F" fontSize="10" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Barrier
      </text>
      <text x="240" y="27" fill="#16735B" fontSize="10" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Brain
      </text>
      <text x="240" y="122" fill="#2457C5" fontSize="9.5" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Spinal ~3×
      </text>

      <line x1="90" y1="56" x2="234" y2="56" stroke="#16735B" strokeWidth="1.8" />
      <polygon points="238,56 230,52 230,60" fill="#16735B" />
      <text x="166" y="49" textAnchor="middle" fill="#16735B" fontSize="9" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Diffuses
      </text>

      <line x1="236" y1="86" x2="94" y2="86" stroke="#C84B31" strokeWidth="2" />
      <polygon points="89,86 97,82 97,90" fill="#C84B31" />
      <text x="166" y="79" textAnchor="middle" fill="#A63923" fontSize="9" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Pumped out
      </text>

      <line x1="90" y1="118" x2="226" y2="118" stroke="#2457C5" strokeWidth="1.6" strokeDasharray="3 3" />
      <polygon points="230,118 222,114 222,122" fill="#2457C5" />
      <text x="166" y="111" textAnchor="middle" fill="#2457C5" fontSize="9" fontWeight="600" fontFamily="IBM Plex Sans, sans-serif">
        Carried in
      </text>
    </svg>
  );
}
