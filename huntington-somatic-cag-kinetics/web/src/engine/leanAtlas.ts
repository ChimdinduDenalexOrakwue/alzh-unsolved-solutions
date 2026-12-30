/**
 * Complete machine-checked Lean 4 Proof Atlas for HuntingtonCAG.lean
 * (5,360 lines, 36 core theorems, 0 sorry, standard axioms only).
 */

export type ProofCategory =
  | 'all'
  | 'single-snapshot'
  | 'two-age'
  | 'cohort-paradox'
  | 'conditioning';

export interface LeanTheoremRef {
  name: string;
  line: number;
}

export interface LeanProofGroup {
  id: string;
  label: string;
  paperRef: string;
  category: Exclude<ProofCategory, 'all'>;
  categoryLabel: string;
  plainSummary: string;
  lineRange: string;
  startLine: number;
  endLine: number;
  theorems: LeanTheoremRef[];
}

export interface ProofCategorySummary {
  id: Exclude<ProofCategory, 'all'>;
  number: string;
  title: string;
  summary: string;
  theoremCount: number;
}

export const LEAN_FILE_BASE_URL =
  'https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/blob/main/huntington-somatic-cag-kinetics/lean/HuntingtonCAG.lean';

export const LEAN_TOTAL_LINES = 5360;
export const LEAN_TOTAL_THEOREMS = 36;

export const PROOF_CATEGORY_SUMMARIES: ReadonlyArray<ProofCategorySummary> = [
  {
    id: 'single-snapshot',
    number: '1',
    title: 'Single Autopsy',
    summary:
      'As soon as any brain cells die, one autopsy age can never separate growth speed from cell death.',
    theoremCount: 12,
  },
  {
    id: 'two-age',
    number: '2',
    title: 'Two-Age Recovery',
    summary:
      'Two snapshots at different positive ages pin down repeat growth and relative death; adding one survival count at a positive age and at least that starting repeat pins down exact death.',
    theoremCount: 9,
  },
  {
    id: 'cohort-paradox',
    number: '3',
    title: '5-Group Paradox',
    summary:
      'Even comparing five groups where longer repeats die younger still hides lookalike diseases, until one starting repeat is measured at two ages.',
    theoremCount: 10,
  },
  {
    id: 'conditioning',
    number: '4',
    title: '150-Repeat Cliff',
    summary:
      'Past 150 repeats, cells stay at one length for only days and the age timing signal shrinks to hours.',
    theoremCount: 5,
  },
];

export const LEAN_PROOF_GROUPS: ReadonlyArray<LeanProofGroup> = [
  {
    id: 'lemma-1-ode',
    label: 'Exact Cell-Flow Equations',
    paperRef: 'Lemma 1(2)',
    category: 'single-snapshot',
    categoryLabel: 'Single Autopsy Illusion',
    plainSummary:
      'Proves exact rate equations for how living brain cells move from one repeat length to the next, even when two lengths share the exact same exit speed.',
    lineRange: 'L461–L538',
    startLine: 461,
    endLine: 538,
    theorems: [
      { name: 'hasDerivAt_q_self', line: 461 },
      { name: 'hasDerivAt_q_succ', line: 468 },
      { name: 'q_backward_conv', line: 489 },
      { name: 'hasDerivAt_q_backward', line: 531 },
    ],
  },
  {
    id: 'lemma-1-survival',
    label: 'Cell Survival Balance & Zero-Death Test',
    paperRef: 'Lemma 1(3)',
    category: 'single-snapshot',
    categoryLabel: 'Single Autopsy Illusion',
    plainSummary:
      'Proves every brain cell is counted as either alive or dead. Survival stays at 100% if and only if zero cells die at every repeat length.',
    lineRange: 'L714–L868',
    startLine: 714,
    endLine: 868,
    theorems: [
      { name: 'survival_identity_nonExplosive', line: 714 },
      { name: 'S_eq_one_iff_mu_zero', line: 831 },
    ],
  },
  {
    id: 'lemma-4-kp',
    label: 'Karlin–Proschan Order Preservation',
    paperRef: 'Lemma 4',
    category: 'single-snapshot',
    categoryLabel: 'Single Autopsy Illusion',
    plainSummary:
      'Self-contained proof that blending a rising rate curve with a downward-bending distribution keeps ratios rising—the engine behind our single-autopsy overlap.',
    lineRange: 'L1679–L1841',
    startLine: 1679,
    endLine: 1841,
    theorems: [{ name: 'karlin_proschan_conv', line: 1679 }],
  },
  {
    id: 'lemma-6-affine',
    label: 'Straight-Line Exit-Rate Formula',
    paperRef: 'Lemma 6',
    category: 'single-snapshot',
    categoryLabel: 'Single Autopsy Illusion',
    plainSummary:
      'Gives an exact formula when total exit rates rise in a straight line across repeat lengths, including the flat-rate special case.',
    lineRange: 'L1879–L1941',
    startLine: 1879,
    endLine: 1941,
    theorems: [{ name: 'q_affine_gamma', line: 1879 }],
  },
  {
    id: 'thm-1a-rigidity',
    label: 'One Autopsy Works Only When Zero Cells Die',
    paperRef: 'Theorem 1(a)',
    category: 'single-snapshot',
    categoryLabel: 'Single Autopsy Illusion',
    plainSummary:
      'If 100% of brain cells survive with zero death, a single autopsy snapshot uniquely pins down every repeat growth speed.',
    lineRange: 'L2013–L2073',
    startLine: 2013,
    endLine: 2073,
    theorems: [
      { name: 'theorem1a_zero_death_rigidity', line: 2013 },
      { name: 'theorem1a_zero_death_rigidity_pS', line: 2068 },
    ],
  },
  {
    id: 'thm-1bc-aliasing',
    label: 'The Autopsy Illusion: Single-Snapshot Overlap',
    paperRef: 'Theorem 1(b)–(c)',
    category: 'single-snapshot',
    categoryLabel: 'Single Autopsy Illusion',
    plainSummary:
      'Once even a tiny fraction of brain cells can die, an entire continuous curve of different disease models leaves the exact same autopsy bars and survival rate.',
    lineRange: 'L2086–L2621',
    startLine: 2086,
    endLine: 2621,
    theorems: [
      { name: 'theorem1c_affine_death_aliasing', line: 2086 },
      { name: 'theorem1b_universal_aliasing', line: 2458 },
    ],
  },
  {
    id: 'lemma-2-logconc',
    label: 'Downward Curvature of Expanded Repeat Waves',
    paperRef: 'Lemma 2',
    category: 'two-age',
    categoryLabel: 'Two-Age Recovery',
    plainSummary:
      'For every expanded repeat length (k > k₀), the log of the cell count bends strictly downward over time, whereas at the starting length k₀ it forms a straight line. That curvature is why two ages lock onto one solution.',
    lineRange: 'L1020–L1078',
    startLine: 1020,
    endLine: 1078,
    theorems: [
      { name: 'q_logDeriv_antitone_and_strict', line: 1020 },
      { name: 'q_log_second_deriv_neg', line: 1076 },
    ],
  },
  {
    id: 'lemma-3-lawa',
    label: 'Age-Ordering Rule (Law A)',
    paperRef: 'Lemma 3 (Law A)',
    category: 'two-age',
    categoryLabel: 'Two-Age Recovery',
    plainSummary:
      'Across two donor ages T₁ < T₂, speeding up a repeat length\'s exit rate strictly shrinks its later-to-earlier ratio, ensuring each step has at most one solution.',
    lineRange: 'L1577–L1612',
    startLine: 1577,
    endLine: 1612,
    theorems: [
      { name: 'lawA_general', line: 1577 },
      { name: 'lawA_q', line: 1604 },
    ],
  },
  {
    id: 'thm-2a-gauge',
    label: 'Two Histograms Alone: Growth & Relative Death',
    paperRef: 'Theorem 2(a)',
    category: 'two-age',
    categoryLabel: 'Two-Age Recovery',
    plainSummary:
      'Two autopsy repeat histograms alone (at distinct positive ages 0 < T₁ < T₂, with zero survival counts) uniquely recover every growth speed (λ_k) and all relative death-rate differences (μ_k − μ_(k₀)), leaving only one shared baseline death shift.',
    lineRange: 'L2629–L2747',
    startLine: 2629,
    endLine: 2747,
    theorems: [
      { name: 'theorem2a_conditioned_gauge', line: 2629 },
      { name: 'theorem2a_expansion_and_relative_death_unique', line: 2740 },
    ],
  },
  {
    id: 'thm-2bc-global',
    label: 'One Survival Count Pins Exact Death Rates',
    paperRef: 'Theorem 2(b)–(c)',
    category: 'two-age',
    categoryLabel: 'Two-Age Recovery',
    plainSummary:
      'Adding just one surviving-cell fraction at a positive age and a starting repeat length of at least k₀ (such as S_(k₀)(T₁), or any single S_(k₁)(T₃) with k₁ ≥ k₀ and T₃ > 0) eliminates that baseline shift, pinning exact death rates and giving a direct formula for the missing second survival count (at age 0, survival is always 1).',
    lineRange: 'L2753–L2806',
    startLine: 2753,
    endLine: 2806,
    theorems: [
      { name: 'theorem2b_single_survival_global_injectivity', line: 2753 },
      { name: 'theorem2_unconditioned_global_uniqueness', line: 2778 },
      { name: 'theorem2c_survival_recovery', line: 2795 },
    ],
  },
  {
    id: 'lemma-3-lawb',
    label: 'Repeat-Ordering Rule (Law B)',
    paperRef: 'Lemma 3 (Law B)',
    category: 'cohort-paradox',
    categoryLabel: '5-Group Paradox',
    plainSummary:
      'Comparing a shorter starting repeat at a younger or equal age against a longer starting repeat produces a strictly rising ratio, enabling recovery across neighboring repeat groups.',
    lineRange: 'L1614–L1674',
    startLine: 1614,
    endLine: 1674,
    theorems: [{ name: 'lawB_q', line: 1614 }],
  },
  {
    id: 'thm-3a-seed',
    label: 'Multi-Group Recovery With Small Gaps',
    paperRef: 'Theorem 3(a)',
    category: 'cohort-paradox',
    categoryLabel: '5-Group Paradox',
    plainSummary:
      'Adjacent starting repeats where age does not go backward pin down the whole tail, and stepping backward uniquely fills gaps of up to two repeats when survival counts are known.',
    lineRange: 'L2813–L3114',
    startLine: 2813,
    endLine: 3114,
    theorems: [
      { name: 'theorem3a_adjacent_nondecreasing', line: 2813 },
      { name: 'backward_gap1_recovery', line: 2909 },
      { name: 'backward_gap2_recovery', line: 2940 },
      { name: 'theorem3a_general_seed_and_gaps', line: 3070 },
    ],
  },
  {
    id: 'thm-3b1-paradox',
    label: "The 5-Group Huntington's Paradox",
    paperRef: 'Theorem 3(b1) & (b3)',
    category: 'cohort-paradox',
    categoryLabel: '5-Group Paradox',
    plainSummary:
      'Whenever longer inherited repeats are only observed at younger ages, an exact exit-rate swap hides two distinct disease speeds behind identical histograms and survival counts in every group.',
    lineRange: 'L3750–L4193',
    startLine: 3750,
    endLine: 4193,
    theorems: [{ name: 'theorem3b1_huntington_cohort_paradox', line: 3750 }],
  },
  {
    id: 'thm-3b2-gap',
    label: 'Repeat-Gap & Missing-Survival Blind Spots',
    paperRef: 'Theorem 3(b2) & (b4)',
    category: 'cohort-paradox',
    categoryLabel: '5-Group Paradox',
    plainSummary:
      'Skipping two or more repeats between snapshots, or dropping one survival count across adjacent starting repeats, still leaves room for hidden lookalike models.',
    lineRange: 'L4588–L5013',
    startLine: 4588,
    endLine: 5013,
    theorems: [
      { name: 'theorem3b2_3b4_unified_aliasing', line: 4588 },
      { name: 'theorem3b2_allele_gap_aliasing', line: 4988 },
      { name: 'theorem3b4_missing_S2_aliasing', line: 5002 },
    ],
  },
  {
    id: 'cor-3-1',
    label: 'Complete Rule for Every 2-Snapshot Study',
    paperRef: 'Corollary 3.1',
    category: 'cohort-paradox',
    categoryLabel: '5-Group Paradox',
    plainSummary:
      'Gives the exact yes-or-no rule for any two full snapshots (bars plus survival): they uniquely identify every rate if and only if they measure one starting repeat at two ages, or adjacent repeats without age going backward.',
    lineRange: 'L5020–L5065',
    startLine: 5020,
    endLine: 5065,
    theorems: [{ name: 'corollary3_1_two_snapshot_classification', line: 5020 }],
  },
  {
    id: 'thm-4-conditioning',
    label: 'Timing-Gap Sensitivity & High-Speed Collapse',
    paperRef: 'Theorem 4',
    category: 'conditioning',
    categoryLabel: '150-Repeat Cliff',
    plainSummary:
      'Proves the exact sensitivity formula behind the age timing gap, derives the steady-speed case, and shows why timing precision collapses rapidly once exit rates accelerate past 150 repeats.',
    lineRange: 'L5076–L5358',
    startLine: 5076,
    endLine: 5358,
    theorems: [
      { name: 'theorem4_1_augmented_identity', line: 5076 },
      { name: 'theorem4_1_log_derivs', line: 5090 },
      { name: 'theorem4_1_jacobian_det', line: 5119 },
      { name: 'theorem4_3a_constant_rate_residence_time', line: 5139 },
      { name: 'theorem4_3b_high_gamma_collapse', line: 5244 },
    ],
  },
];
