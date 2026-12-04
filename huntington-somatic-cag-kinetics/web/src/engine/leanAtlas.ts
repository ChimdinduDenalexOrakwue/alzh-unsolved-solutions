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

export const LEAN_FILE_BASE_URL =
  'https://github.com/ChimdinduDenalexOrakwue/alzh-unsolved-solutions/blob/main/huntington-somatic-cag-kinetics/lean/HuntingtonCAG.lean';

export const LEAN_TOTAL_LINES = 5360;
export const LEAN_TOTAL_THEOREMS = 36;

export const LEAN_PROOF_GROUPS: ReadonlyArray<LeanProofGroup> = [
  {
    id: 'lemma-1-ode',
    label: 'Forward & Backward Cell Flow Equations',
    paperRef: 'Lemma 1(2)',
    category: 'single-snapshot',
    categoryLabel: 'Single Snapshot',
    plainSummary:
      'Proves exact differential equations for how surviving cells move across CAG lengths, even when two states share the exact same exit rate.',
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
    label: 'Cell Survival Identity & Zero-Death Test',
    paperRef: 'Lemma 1(3)',
    category: 'single-snapshot',
    categoryLabel: 'Single Snapshot',
    plainSummary:
      'Shows every cell is accounted for as alive or dead in non-explosive models. Survival equals 100% if and only if zero cells die at every length.',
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
    categoryLabel: 'Single Snapshot',
    plainSummary:
      'Self-contained proof that mixing a rising likelihood ratio with a log-concave curve keeps the ratio strictly rising. This powers our universal single-age alias family.',
    lineRange: 'L1679–L1841',
    startLine: 1679,
    endLine: 1841,
    theorems: [{ name: 'karlin_proschan_conv', line: 1679 }],
  },
  {
    id: 'lemma-6-affine',
    label: 'Closed-Form Linear Exit-Rate Formula',
    paperRef: 'Lemma 6',
    category: 'single-snapshot',
    categoryLabel: 'Single Snapshot',
    plainSummary:
      'Exact formula when total exit rates rise in a straight line across CAG length, including the flat-rate limit c = 0.',
    lineRange: 'L1879–L1941',
    startLine: 1879,
    endLine: 1941,
    theorems: [{ name: 'q_affine_gamma', line: 1879 }],
  },
  {
    id: 'thm-1a-rigidity',
    label: 'Single Snapshot Works Only When Zero Cells Die',
    paperRef: 'Theorem 1(a)',
    category: 'single-snapshot',
    categoryLabel: 'Single Snapshot',
    plainSummary:
      'If 100% of brain cells survive (S = 1), one autopsy snapshot pins down every repeat growth speed uniquely with zero cell death.',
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
    label: 'The Autopsy Illusion: Single-Snapshot Aliasing',
    paperRef: 'Theorem 1(b)–(c)',
    category: 'single-snapshot',
    categoryLabel: 'Single Snapshot',
    plainSummary:
      'Once even one neuron can die (S < 1), a full continuous curve of different disease models yields the exact same autopsy snapshot and survival fraction.',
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
    label: 'Strict Log-Concavity of Repeat Waves',
    paperRef: 'Lemma 2',
    category: 'two-age',
    categoryLabel: 'Two-Age Recovery',
    plainSummary:
      'Proves that the log of each state probability bends strictly downward over time. That curvature is why two donor ages lock onto a single answer.',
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
    label: 'Age-Ordering Monotonicity (Law A)',
    paperRef: 'Lemma 3 (Law A)',
    category: 'two-age',
    categoryLabel: 'Two-Age Recovery',
    plainSummary:
      'At two donor ages T1 < T2, raising a state exit rate strictly lowers its T2-to-T1 ratio. Every step therefore has at most one solution.',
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
    label: 'Two Ages Without Survival Counts',
    paperRef: 'Theorem 2(a)',
    category: 'two-age',
    categoryLabel: 'Two-Age Recovery',
    plainSummary:
      'Two autopsy histograms for the same inherited allele recover every growth speed and all relative death rates, even with zero cell-loss counts.',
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
    label: 'One Survival Count Breaks All Ambiguity',
    paperRef: 'Theorem 2(b)–(c)',
    category: 'two-age',
    categoryLabel: 'Two-Age Recovery',
    plainSummary:
      'Adding just one survival fraction pins down every expansion and death rate globally, and algebraically recovers the missing second survival count.',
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
    label: 'Allele-Ordering Monotonicity (Law B)',
    paperRef: 'Lemma 3 (Law B)',
    category: 'cohort-paradox',
    categoryLabel: 'Cohort Paradox',
    plainSummary:
      'Comparing a shorter allele at a younger or equal age against a longer allele gives a strictly rising rate ratio, unlocking adjacent-allele recovery.',
    lineRange: 'L1614–L1674',
    startLine: 1614,
    endLine: 1674,
    theorems: [{ name: 'lawB_q', line: 1614 }],
  },
  {
    id: 'thm-3a-seed',
    label: 'Multi-Allele Recovery With Seeds & Small Gaps',
    paperRef: 'Theorem 3(a)',
    category: 'cohort-paradox',
    categoryLabel: 'Cohort Paradox',
    plainSummary:
      'Adjacent alleles with non-decreasing ages identify the whole tail, and backward steps uniquely fill missing alleles whenever gaps stay at 2 repeats or less.',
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
    label: "The Huntington's Cohort Paradox",
    paperRef: 'Theorem 3(b1) & (b3)',
    category: 'cohort-paradox',
    categoryLabel: 'Cohort Paradox',
    plainSummary:
      'For any cohort where longer inherited alleles die younger, an exact exit-rate swap hides two distinct models behind identical snapshots across every group.',
    lineRange: 'L3750–L4193',
    startLine: 3750,
    endLine: 4193,
    theorems: [{ name: 'theorem3b1_huntington_cohort_paradox', line: 3750 }],
  },
  {
    id: 'thm-3b2-gap',
    label: 'Allele-Gap & Missing-Survival Blind Spots',
    paperRef: 'Theorem 3(b2) & (b4)',
    category: 'cohort-paradox',
    categoryLabel: 'Cohort Paradox',
    plainSummary:
      'Skipping two or more repeats between two snapshots, or dropping one survival count across adjacent alleles, still allows hidden non-explosive lookalikes.',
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
    label: 'Complete Classification of Every 2-Snapshot Study',
    paperRef: 'Corollary 3.1',
    category: 'cohort-paradox',
    categoryLabel: 'Cohort Paradox',
    plainSummary:
      'Exact if-and-only-if rule: two snapshots uniquely identify all rates iff they test one allele at two ages, or adjacent alleles with non-decreasing age.',
    lineRange: 'L5020–L5065',
    startLine: 5020,
    endLine: 5065,
    theorems: [{ name: 'corollary3_1_two_snapshot_classification', line: 5020 }],
  },
  {
    id: 'thm-4-conditioning',
    label: 'Log-Jacobian Sensitivity & O(γ_k⁻²) Residence-Time Collapse',
    paperRef: 'Theorem 4',
    category: 'conditioning',
    categoryLabel: 'Information & Conditioning',
    plainSummary:
      'Proves the exact 2×2 sensitivity block determinant −Δm_k, the flat-rate formula (T2 − T1)/(k − k0 + 1), and the O(γ_k⁻²) collapse at high exit rates.',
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
