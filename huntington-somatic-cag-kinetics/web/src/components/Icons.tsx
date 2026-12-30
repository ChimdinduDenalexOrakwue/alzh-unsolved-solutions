/**
 * Crisp geometric brand mark (CAG birth-with-killing step ladder + hidden alias curve)
 * and minimal editorial UI icons.
 */

export function CagBrandEmblem() {
  return (
    <svg
      className="brand-emblem"
      width="25"
      height="25"
      viewBox="0 0 44 44"
      fill="none"
      xmlns="http://www.w3.org/2000/svg"
      aria-hidden="true"
    >
      <rect x="1" y="1" width="42" height="42" rx="3" fill="#FAF8F4" stroke="#14181F" strokeWidth="1.6" />
      {/* Subtle grid hairlines */}
      <line x1="8" y1="34" x2="36" y2="34" stroke="#C7C4B8" strokeWidth="1" />
      <line x1="8" y1="10" x2="8" y2="34" stroke="#C7C4B8" strokeWidth="1" />
      {/* Discrete somatic CAG expansion staircase (pine) */}
      <path
        d="M8 31H15V25H22V18H29V12H36"
        stroke="#16735B"
        strokeWidth="2.2"
        strokeLinecap="square"
        strokeLinejoin="miter"
      />
      {/* Hidden threshold death hazard curve (vermilion dashed) */}
      <path
        d="M8 33C16 33 22 31 27 22C30 16 33 12 36 11"
        stroke="#C84B31"
        strokeWidth="1.8"
        strokeDasharray="3 2.2"
        fill="none"
      />
      {/* Step nodes */}
      <rect x="13.2" y="23.2" width="3.6" height="3.6" fill="#16735B" />
      <rect x="20.2" y="16.2" width="3.6" height="3.6" fill="#2457C5" />
      <rect x="27.2" y="10.2" width="3.6" height="3.6" fill="#C84B31" />
    </svg>
  );
}

export function GitHubIcon() {
  return (
    <svg width="14.5" height="14.5" viewBox="0 0 24 24" fill="currentColor" aria-hidden="true">
      <path d="M12 1.5C6.2 1.5 1.5 6.2 1.5 12c0 4.64 3.01 8.57 7.18 9.96.52.1.72-.23.72-.5 0-.25-.01-1.08-.01-1.96-2.92.64-3.54-1.24-3.54-1.24-.48-1.21-1.17-1.53-1.17-1.53-.96-.65.07-.64.07-.64 1.06.08 1.62 1.09 1.62 1.09.94 1.61 2.47 1.15 3.07.88.09-.68.37-1.15.67-1.41-2.33-.27-4.78-1.17-4.78-5.19 0-1.15.41-2.08 1.08-2.82-.11-.26-.47-1.34.1-2.79 0 0 .88-.28 2.89 1.08a10.05 10.05 0 0 1 5.26 0c2-1.36 2.88-1.08 2.88-1.08.58 1.45.22 2.53.11 2.79.67.74 1.08 1.67 1.08 2.82 0 4.03-2.46 4.92-4.8 5.18.38.33.72.97.72 1.96 0 1.42-.01 2.56-.01 2.91 0 .28.19.61.73.5A10.51 10.51 0 0 0 22.5 12c0-5.8-4.7-10.5-10.5-10.5Z" />
    </svg>
  );
}

export function InfoIcon() {
  return (
    <svg className="info-svg" width="13" height="13" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <circle cx="8" cy="8" r="6.5" stroke="currentColor" strokeWidth="1.35" />
      <path
        d="M6.2 6.2a1.9 1.9 0 0 1 3.55.85c0 1.05-1.15 1.35-1.55 1.85-.15.18-.2.42-.2.75"
        stroke="currentColor"
        strokeWidth="1.3"
        strokeLinecap="round"
      />
      <circle cx="8" cy="11.6" r="0.7" fill="currentColor" />
    </svg>
  );
}

export function ClipboardIcon() {
  return (
    <svg width="14" height="14" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <rect x="5.2" y="5.2" width="8.3" height="8.3" rx="1.2" stroke="currentColor" strokeWidth="1.3" />
      <path
        d="M10.8 5.2V3.6C10.8 2.94 10.26 2.4 9.6 2.4H3.6C2.94 2.4 2.4 2.94 2.4 3.6V9.6C2.4 10.26 2.94 10.8 3.6 10.8H5.2"
        stroke="currentColor"
        strokeWidth="1.3"
      />
    </svg>
  );
}

export function CheckIcon() {
  return (
    <svg width="14" height="14" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <path d="M3.2 8.4L6.4 11.6L12.8 4.8" stroke="#81C9A8" strokeWidth="1.6" strokeLinecap="square" />
    </svg>
  );
}

export function PlayIcon() {
  return (
    <svg width="11" height="11" viewBox="0 0 12 12" fill="currentColor" aria-hidden="true">
      <polygon points="2.5,1.5 10.5,6 2.5,10.5" />
    </svg>
  );
}

export function PauseIcon() {
  return (
    <svg width="11" height="11" viewBox="0 0 12 12" fill="currentColor" aria-hidden="true">
      <rect x="2" y="1.5" width="3" height="9" />
      <rect x="7" y="1.5" width="3" height="9" />
    </svg>
  );
}

export function DocIcon({ color = 'currentColor' }: { color?: string }) {
  return (
    <svg width="14" height="14" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <rect x="2.5" y="1.75" width="11" height="12.5" rx="1" stroke={color} strokeWidth="1.2" />
      <line x1="5" y1="5.5" x2="11" y2="5.5" stroke={color} strokeWidth="1.2" />
      <line x1="5" y1="8.2" x2="11" y2="8.2" stroke={color} strokeWidth="1.2" />
      <line x1="5" y1="10.9" x2="9" y2="10.9" stroke={color} strokeWidth="1.2" />
    </svg>
  );
}

export function GridIcon({ color = 'currentColor' }: { color?: string }) {
  return (
    <svg width="13.5" height="13.5" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <rect x="2" y="2" width="5" height="5" stroke={color} strokeWidth="1.2" />
      <rect x="9" y="2" width="5" height="5" stroke={color} strokeWidth="1.2" />
      <rect x="2" y="9" width="5" height="5" stroke={color} strokeWidth="1.2" />
      <rect x="9" y="9" width="5" height="5" stroke={color} strokeWidth="1.2" />
    </svg>
  );
}

export function BookIcon() {
  return (
    <svg width="14.5" height="14.5" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <path
        d="M2 3.2C3.8 2.6 6 2.8 8 4C10 2.8 12.2 2.6 14 3.2V12.8C12.2 12.2 10 12.4 8 13.5C6 12.4 3.8 12.2 2 12.8V3.2Z"
        stroke="#5F6877"
        strokeWidth="1.2"
      />
      <line x1="8" y1="4" x2="8" y2="13.5" stroke="#5F6877" strokeWidth="1.2" />
    </svg>
  );
}

export function AlertIcon() {
  return (
    <svg width="14.5" height="14.5" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <polygon points="8,2 14.5,13.5 1.5,13.5" stroke="#5F6877" strokeWidth="1.2" strokeLinejoin="miter" />
      <line x1="8" y1="6.2" x2="8" y2="9.8" stroke="#5F6877" strokeWidth="1.2" />
      <circle cx="8" cy="11.6" r="0.6" fill="#5F6877" />
    </svg>
  );
}
