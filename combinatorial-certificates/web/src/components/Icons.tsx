export function CombBrandEmblem() {
  return (
    <svg
      width="26"
      height="26"
      viewBox="0 0 44 44"
      fill="none"
      className="brand-emblem"
      aria-hidden="true"
    >
      <rect width="44" height="44" rx="4" fill="#14181F" />
      <rect x="7" y="9" width="8" height="8" fill="#4EC39F" />
      <rect x="18" y="9" width="8" height="8" fill="#6B9BFF" />
      <rect
        x="29"
        y="9"
        width="8"
        height="8"
        stroke="#E87158"
        strokeWidth="2"
        strokeDasharray="2.2 2"
      />
      <rect x="7" y="27" width="8" height="8" fill="#6B9BFF" />
      <rect x="18" y="27" width="8" height="8" fill="#4EC39F" />
      <rect x="29" y="27" width="8" height="8" fill="#F0B45A" />
      <path d="M11 17V27M22 17V27" stroke="#FAF9F6" strokeWidth="1.8" />
    </svg>
  );
}

export function InfoIcon() {
  return (
    <svg width="14" height="14" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <circle cx="8" cy="8" r="6.5" stroke="currentColor" strokeWidth="1.35" />
      <path
        d="M6.15 6.1C6.15 5.05 6.98 4.35 8.05 4.35C9.12 4.35 9.85 5 9.85 5.95C9.85 6.8 9.28 7.22 8.58 7.64C8.16 7.9 8 8.22 8 8.75V9.1"
        stroke="currentColor"
        strokeWidth="1.3"
        strokeLinecap="round"
      />
      <circle cx="8" cy="11.35" r="0.78" fill="currentColor" />
    </svg>
  );
}

export function GridIcon({ color = 'currentColor' }: { color?: string }) {
  return (
    <svg width="13.5" height="13.5" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <rect x="2" y="2" width="5" height="5" stroke={color} strokeWidth="1.35" />
      <rect x="9" y="2" width="5" height="5" stroke={color} strokeWidth="1.35" />
      <rect x="2" y="9" width="5" height="5" stroke={color} strokeWidth="1.35" />
      <rect x="9" y="9" width="5" height="5" stroke={color} strokeWidth="1.35" />
    </svg>
  );
}

export function DocIcon({ color = 'currentColor' }: { color?: string }) {
  return (
    <svg width="13.5" height="13.5" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <path
        d="M3.5 2H10L12.5 4.5V14H3.5V2Z"
        stroke={color}
        strokeWidth="1.35"
        strokeLinejoin="miter"
      />
      <path d="M5.7 7.3H10.3M5.7 9.8H10.3M5.7 12H8.4" stroke={color} strokeWidth="1.2" />
    </svg>
  );
}

export function GitHubIcon() {
  return (
    <svg width="14" height="14" viewBox="0 0 16 16" fill="currentColor" aria-hidden="true">
      <path
        fillRule="evenodd"
        clipRule="evenodd"
        d="M8 1.2a6.8 6.8 0 0 0-2.15 13.25c.34.06.46-.15.46-.33v-1.26c-1.88.41-2.28-.8-2.28-.8-.31-.78-.75-.99-.75-.99-.62-.42.05-.41.05-.41.68.05 1.04.7 1.04.7.61 1.04 1.6.74 1.99.57.06-.44.24-.74.43-.91-1.5-.17-3.08-.75-3.08-3.35 0-.74.26-1.35.7-1.82-.07-.17-.3-.86.07-1.8 0 0 .57-.18 1.87.7a6.5 6.5 0 0 1 3.4 0c1.3-.88 1.87-.7 1.87-.7.37.94.14 1.63.07 1.8.44.47.7 1.08.7 1.82 0 2.61-1.58 3.18-3.09 3.35.24.21.46.63.46 1.27v1.88c0 .18.12.39.47.33A6.8 6.8 0 0 0 8 1.2Z"
      />
    </svg>
  );
}

export function ClipboardIcon() {
  return (
    <svg width="13.5" height="13.5" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <rect x="5" y="4.5" width="8" height="9.5" stroke="currentColor" strokeWidth="1.35" />
      <path d="M11 4.5V2.5H3V11.5H5" stroke="currentColor" strokeWidth="1.35" />
    </svg>
  );
}

export function CheckIcon() {
  return (
    <svg width="13.5" height="13.5" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <path d="M3 8.4L6.4 11.7L13.2 4.6" stroke="currentColor" strokeWidth="1.65" />
    </svg>
  );
}

export function OrcidIcon() {
  return (
    <svg width="14" height="14" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <circle cx="8" cy="8" r="6.6" stroke="currentColor" strokeWidth="1.25" />
      <circle cx="5.4" cy="5.2" r="0.7" fill="currentColor" />
      <line x1="5.4" y1="6.8" x2="5.4" y2="10.8" stroke="currentColor" strokeWidth="1.25" strokeLinecap="square" />
      <path
        d="M7.6 10.8V6.8H9.2C10.5 6.8 11.3 7.55 11.3 8.8C11.3 10.05 10.5 10.8 9.2 10.8H7.6Z"
        stroke="currentColor"
        strokeWidth="1.2"
        strokeLinejoin="miter"
      />
    </svg>
  );
}
