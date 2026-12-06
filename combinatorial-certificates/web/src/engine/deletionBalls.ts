/**
 * Exact DNA 2-deletion ball & collision engine.
 * Mirrors verify.py::subsequences_of_len(s, len(s) - 2) identically.
 */

export const DNA_ALPHABET = ['A', 'C', 'G', 'T'] as const;
export type DnaBase = (typeof DNA_ALPHABET)[number];

export interface DeletionWitness {
  subseq: string;
  /** First pair of 0-based indices (i < j) whose deletion yields `subseq`. */
  delPair: [number, number];
  /** Total number of index pairs in the strand that collapse to `subseq`. */
  multiplicity: number;
}

export interface CollisionAnalysis {
  valid: boolean;
  error?: string;
  n: number;
  subLen: number;
  strandA: string;
  strandB: string;
  hammingDistance: number;
  ballA: DeletionWitness[];
  ballB: DeletionWitness[];
  collisions: {
    subseq: string;
    delA: [number, number];
    delB: [number, number];
  }[];
  collisionSet: Set<string>;
}

/** Sanitize user input to uppercase DNA bases A/C/G/T, max 10 bases. */
export function sanitizeDnaInput(raw: string): string {
  return raw
    .toUpperCase()
    .replace(/[^ACGT]/g, '')
    .slice(0, 10);
}

/** Generate all distinct length-(n-2) subsequences with canonical deletion pairs. */
export function computeDeletion2Ball(strand: string): DeletionWitness[] {
  const n = strand.length;
  const map = new Map<string, DeletionWitness>();
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      const subseq = strand.slice(0, i) + strand.slice(i + 1, j) + strand.slice(j + 1);
      const existing = map.get(subseq);
      if (existing) {
        existing.multiplicity += 1;
      } else {
        map.set(subseq, { subseq, delPair: [i, j], multiplicity: 1 });
      }
    }
  }
  return Array.from(map.values()).sort((a, b) => a.subseq.localeCompare(b.subseq));
}

export function analyzePair(rawA: string, rawB: string): CollisionAnalysis {
  const strandA = sanitizeDnaInput(rawA);
  const strandB = sanitizeDnaInput(rawB);
  const n = strandA.length;

  if (strandA.length < 6 || strandA.length > 10 || strandB.length < 6 || strandB.length > 10) {
    return {
      valid: false,
      error: 'Enter 6–10 bases (A, C, G, T) for both strands.',
      n,
      subLen: Math.max(0, n - 2),
      strandA,
      strandB,
      hammingDistance: 0,
      ballA: [],
      ballB: [],
      collisions: [],
      collisionSet: new Set(),
    };
  }
  if (strandA.length !== strandB.length) {
    return {
      valid: false,
      error: `Strand lengths must match (${strandA.length} vs. ${strandB.length}).`,
      n,
      subLen: n - 2,
      strandA,
      strandB,
      hammingDistance: 0,
      ballA: [],
      ballB: [],
      collisions: [],
      collisionSet: new Set(),
    };
  }

  let hammingDistance = 0;
  for (let i = 0; i < n; i++) {
    if (strandA[i] !== strandB[i]) hammingDistance += 1;
  }

  const ballA = computeDeletion2Ball(strandA);
  const ballB = computeDeletion2Ball(strandB);
  const mapB = new Map(ballB.map((w) => [w.subseq, w]));
  const collisions: CollisionAnalysis['collisions'] = [];
  const collisionSet = new Set<string>();

  for (const wA of ballA) {
    const wB = mapB.get(wA.subseq);
    if (wB) {
      collisionSet.add(wA.subseq);
      collisions.push({
        subseq: wA.subseq,
        delA: wA.delPair,
        delB: wB.delPair,
      });
    }
  }

  return {
    valid: true,
    n,
    subLen: n - 2,
    strandA,
    strandB,
    hammingDistance,
    ballA,
    ballB,
    collisions,
    collisionSet,
  };
}
