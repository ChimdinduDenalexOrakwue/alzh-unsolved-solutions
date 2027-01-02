export const RESEARCH_HUB_URL = 'https://denalex-computational-science.pages.dev/';
export const PAPER_DOI_URL = 'https://doi.org/10.5281/zenodo.25245313';
export const PROBLEM_REF_URL = 'https://alzh.ai/unsolved/bbb-kpuu-efflux-scaffold';
export const ORCID_URL = 'https://orcid.org/0009-0003-9851-042X';

export interface ParityPoint {
  ik14: string;
  name: string;
  smiles: string;
  fold: number;
  yTrue: number;
  predV2: number;
  predBio: number;
  predV3: number | null;
  pi90Lo: number | null;
  pi90Hi: number | null;
  isCensored: boolean;
  regime: string;
  ionClass: string;
  nMeas: number;
  labStd: number;
  sources: string;
  mw: number | null;
  clogp: number | null;
  tpsa: number | null;
  pkaAcid: number;
  pkaBase: number;
}

export interface ModelBenchmark {
  id: string;
  label: string;
  family: string;
  r2: number;
  r2Ci: [number, number] | null;
  rmse: number;
  mae: number | null;
  rho: number | null;
  within3x: number | null;
}

export interface ModalityAblation {
  key: string;
  label: string;
  nFeatures: number;
  r2: number;
  r2Ci: [number, number];
  rmse: number;
  rho: number;
  within3x: number;
}

export interface TransporterEntry {
  id: string;
  name: string;
  gene: string;
  direction: string;
  regimeEffect: string;
  cryoEmPdb: string;
  v2Count: number;
  v3Count: number | null;
  zeroShotCorr: string;
  liabilityTag: string;
}

export interface DrugEntry {
  id: string;
  ik14: string;
  name: string;
  smiles: string;
  cohort: string;
  maxPhase: number | null;
  isNovelScaffold: boolean;
  maxSimWtRat: number;
  predLog10V2: number | null;
  predKpuuV2: number | null;
  predLog10V3: number | null;
  predKpuuV3: number | null;
  pi90Lo: number | null;
  pi90Hi: number | null;
  expRatLog10: number | null;
  expMonkeyLog10: number | null;
  expHumanLog10: number | null;
  expHumanCsfLog10: number | null;
  mdr1Er: number | null;
  bcrpEr: number | null;
  oat3Prob: number | null;
  mrp4Prob: number | null;
  hocProb: number | null;
  fuBrain: number;
  fuPlasma: number;
  ionClass: string;
  liabilities: string[];
  clinicalNote: string | null;
}

export interface RegimeStats {
  n: number;
  r2: number;
  rmse: number;
  mae: number;
  bias: number;
  pearson_r: number;
  spearman_rho: number;
  within_2fold_pct: number;
  within_3fold_pct: number;
}

export interface BbbWebData {
  meta: {
    generatedAt: string;
    dataStatus: 'v2_baseline_awaiting_v3' | 'v3_verified';
    splitPolicy: string;
    maxPrimaryCrossFoldTanimoto: number;
    maxAuxTanimoto: number;
    nPrimaryTotal: number;
    nWtRat: number;
    nFeaturesV3: number;
    nAuxV2: number;
    nAuxV3: number | null;
    nAuxV3RawRecords: number | null;
    zeroLogBB: boolean;
    zeroB3DB: boolean;
  };
  headline: {
    v2: {
      model: string;
      r2: number;
      r2Ci: [number, number];
      rmse: number;
      rmseCi: [number, number];
      mae: number;
      pearsonR: number;
      spearmanRho: number;
      within2x: number;
      within3x: number;
    };
    v3: {
      name?: string;
      r2: number;
      r2_ci95?: [number, number];
      rmse: number;
      rmse_ci95?: [number, number];
      mae?: number;
      pearson_r?: number;
      spearman_rho?: number;
      within_2fold_pct?: number;
      within_3fold_pct?: number;
      floor_rmse?: number;
      floor_bias?: number;
      floor_pct_total_sse?: number;
      pred_std?: number;
      pred_to_true_std_ratio?: number;
      ols_calibration_slope?: number;
      per_fold_selected_models?: string[];
      per_fold_calibrator_modes?: string[];
      latent_pre_calibration_r2?: number;
      latent_pre_calibration_rmse?: number;
      latent_pre_calibration_floor_rmse?: number;
      max_abs_calibrated_minus_latent?: number;
    } | null;
    v3Deltas: {
      delta_r2: number;
      delta_rmse: number;
      delta_mae: number;
      delta_spearman_rho: number;
      delta_within_2fold_pct: number;
      delta_within_3fold_pct: number;
      delta_pred_std: number;
      delta_floor_rmse: number;
      delta_floor_bias: number;
    } | null;
    biophysicalEq: {
      r2: number;
      r2V2: number;
      r2Ci: [number, number];
      rmse: number;
      spearmanRho: number;
      within3x: number;
      nParams: number;
    };
  };
  noiseFloor: {
    source: string;
    nWtRat: number;
    varY: number;
    stdY: number;
    primaryDedupSigma: number;
    primaryDedupWeightedRmse: number;
    primaryDedupNCompounds: number;
    primaryDedupDf: number;
    primaryDedupCopiesRemoved: number;
    labNoiseVar: number;
    labNoiseSharePct: number;
    r2AssayCeilingWeighted: number;
    r2AssayCeilingSingle: number;
    rmseGraduationTarget: number;
    r2GraduationTarget: number;
    r2RequiredForRmse042: number;
    r2RequiredForRmse042Sample: number;
    rmseRequiredForR2052: number;
    sdWhereBarsCoincide: number;
    dedupCrossDocSigma: number;
    dedupCrossDocR2Max: number;
    dedupCrossDocNCompounds: number;
    dedupCrossDocDf: number;
    dedupChemblLitNonCopyN: number;
    dedupChemblLitRmseDiff: number;
    dedupChemblLitSigmaIid: number;
    dedupChemblLitR2MaxIid: number;
    dedupSatoNonCopyN: number;
    dedupSatoRmseDiff: number;
    dedupSatoSigmaIid: number;
    dedupSatoR2MaxIid: number;
    dedupWithinChemblSigma: number;
    dedupWithinChemblR2Max: number;
    dedupWithinChemblNCompounds: number;
    dedupWithinChemblDf: number;
    floorLog10: number;
    nFloorRows: number;
    floorOriginDoc: string;
    floorOriginAssay: string;
    floorLloqVerifiedInRawMetadata: boolean;
    floorMetadataCaveat: string;
    floorV2Rmse: number;
    floorV2Bias: number;
    floorPctTotalSse: number;
    floorV3Rmse: number | null;
    floorV3Bias: number | null;
    floorV3PctTotalSse: number | null;
    v2PredStd: number;
    v3PredStd: number | null;
    v2VarianceShrinkageRatio: number;
    v3VarianceShrinkageRatio: number | null;
    olsCalibrationSlopeV2: number;
    olsCalibrationSlopeV3: number | null;
    l2OptimalPredStdV2: number;
    naiveStretchRmseV2: number;
    murphy: {
      bias_squared: number;
      slope_scale_miscalibration: number;
      unexplained_correlation_variance: number;
      total_mse_check: number;
      naive_variance_matching_mse_penalty: number;
      naive_variance_matching_rmse: number;
      interpretation: string;
    } | null;
    regimeSseBreakdown: Record<
      string,
      {
        n: number;
        pct_of_dataset: number;
        rmse: number;
        mae: number;
        bias_pred_minus_true: number;
        within_3fold_pct: number;
        pct_of_total_sse: number;
      }
    > | null;
    regimeV2vsV3: Record<
      string,
      {
        n: number;
        v2: { rmse: number; bias: number; within_3fold_pct: number };
        v3: { rmse: number; bias: number; within_3fold_pct: number };
        delta_rmse: number;
        delta_bias: number;
      }
    > | null;
  };
  perFold: Array<{
    fold: number;
    n: number;
    v2: { r2: number; rmse: number; within3x: number };
    v3: { r2: number; rmse: number; within3x: number } | null;
  }>;
  modelBenchmarks: ModelBenchmark[];
  v3StepAblations: Array<{
    stepId: string;
    label: string;
    nFeatures: number;
    r2: number;
    rmse: number;
    rho: number;
    within3x: number;
    bioR2: number | null;
    floorRmse: number;
  }>;
  modalityAblations: ModalityAblation[];
  microPkaSummary: {
    acidN: number | null;
    acidR2: number | null;
    acidMae: number | null;
    acidRmse: number | null;
    acidWithin1: number | null;
    baseN: number | null;
    baseR2: number | null;
    baseMae: number | null;
    baseRmse: number | null;
    baseWithin1: number | null;
    zwitterionsUnswapped: number | null;
    wtRatCorrs: Record<string, number> | null;
  } | null;
  ionizationV2vsV3: Record<
    string,
    {
      n: number;
      v2: { rmse: number; spearman_rho: number; within_3fold_pct: number };
      v3: { rmse: number; spearman_rho: number; within_3fold_pct: number };
      delta_rmse: number;
    }
  > | null;
  conformal: {
    n: number;
    uncertainty_error_spearman_rho: number;
    uncertainty_error_p_value: number;
    levels: Record<
      string,
      {
        nominal_coverage: number;
        standard_conformal_coverage: number;
        standard_mean_width_log10: number;
        adaptive_conformal_coverage: number;
        adaptive_mean_width_log10: number;
        adaptive_half_width_fold_factor: number;
      }
    >;
  };
  multispecies: Record<string, RegimeStats>;
  satoHumanMatched: {
    n16: {
      n: number;
      v2: RegimeStats;
      v3: RegimeStats;
    } | null;
    n13: {
      n: number;
      wet_lab_rat_brain: RegimeStats;
      v2: RegimeStats;
      v3: RegimeStats;
    } | null;
  };
  applicabilityDomain: {
    nn_tanimoto_max: number;
    nn_tanimoto_median: number;
    by_nn_tanimoto: Record<string, RegimeStats>;
    by_ionization_class: Record<string, RegimeStats>;
    by_mw_bro5: Record<string, RegimeStats>;
    by_kpuu_regime: Record<string, RegimeStats>;
  };
  adSummary: {
    n_alzh_drugs: number;
    n_novel_scaffolds_le_040: number;
    n_high_efflux_excluded_lt_015: number;
    n_favorable_cns_ge_040: number;
  };
  transporters: TransporterEntry[];
  parityPoints: ParityPoint[];
  drugCatalog: DrugEntry[];
}

export interface LeiCnsPreset {
  id: string;
  label: string;
  subtitle: string;
  kpuuBrain: number;
  psBbbMlH: number;
  fuPlasma: number;
  fuBrain: number;
  kpuuCellPh: number;
  bcsfbEffluxRatio: number;
  targetKiNm: number;
  cmaxTotalPlasmaNm: number;
}
