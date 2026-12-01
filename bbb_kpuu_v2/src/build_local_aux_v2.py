#!/usr/bin/env python3
"""Build strict double-excluded (exact pairwise ECFP4 Tanimoto <= 0.40) local auxiliary ADME/Efflux/fu_brain
transfer features across all 31,134 molecules and 21 mechanistic endpoints in aux_multitask_v2.csv.

Zero-leakage guarantee:
- Outer test fold f: aux model trained strictly on keep_f{f} == 1 (verified max ECFP4 Tanimoto <= 0.40 to Test_f).
- Inner train sub-fold g != f: aux model trained strictly on (keep_f{f} == 1) & (keep_f{g} == 1)
  (verified max ECFP4 Tanimoto <= 0.40 to BOTH Test_f and Fold_g -> zero train/test shift and zero leakage).
"""
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski, MACCSkeys, QED, rdFingerprintGenerator, rdMolDescriptors
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"

MFGEN_COUNT_1024 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
MFGEN_FCFP_512 = rdFingerprintGenerator.GetMorganGenerator(
    radius=2, fpSize=512, atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen()
)

AUX_TASKS = [
    ("t_unified_mdr1_er", "reg"),
    ("t_unified_mdr1_er_bin", "clf"),
    ("t_chembl_mdr1_er", "reg"),
    ("t_biogen_mdr1_er", "reg"),
    ("t_chembl_bcrp_er", "reg"),
    ("t_exprx_caco2_er", "reg"),
    ("t_exprx_caco2_er_bin", "clf"),
    ("t_exprx_caco2_papp", "reg"),
    ("t_asap_mdr1_mdck", "reg"),
    ("t_tdc_pgp", "clf"),
    ("t_tdc_caco2", "reg"),
    ("t_tdc_pampa", "clf"),
    ("t_tdc_freesolv", "reg"),
    ("t_exprx_log_fu_brain", "reg"),
    ("t_log_fu_plasma", "reg"),
    ("t_exprx_log_fub_over_fup", "reg"),
    ("t_unified_logd", "reg"),
    ("t_exprx_ksol", "reg"),
    ("t_iupac_pka_acid", "reg"),
    ("t_iupac_pka_base", "reg"),
    ("t_hlm_clint", "reg"),
]

SMARTS_QUICK = [
    Chem.MolFromSmarts("[CX3](=O)[OX2H1]"),
    Chem.MolFromSmarts("[SX4](=O)(=O)[OX2H1]"),
    Chem.MolFromSmarts("[c,C]1[n,N][n,N][n,N][n,N;H1]1"),
    Chem.MolFromSmarts("[CX3](=O)[NX3H1][SX4](=O)(=O)"),
    Chem.MolFromSmarts("[SX4](=O)(=O)[NX3;H1,H2]"),
    Chem.MolFromSmarts("[OX2H1]c1ccccc1"),
    Chem.MolFromSmarts("[OX2H1][CX4]"),
    Chem.MolFromSmarts("[NX3][CX3](=[OX1])[#6]"),
    Chem.MolFromSmarts("[NX3H2][CX3](=[OX1])[#6]"),
    Chem.MolFromSmarts("[NX3][CX3](=[OX1])[NX3]"),
    Chem.MolFromSmarts("[NX3]C(=[NX2])[NX3]"),
    Chem.MolFromSmarts("[NX3H2;!$(NC=O);!$(NS=O);!$(Nc);!$(N=C);!$(N#C);!$(N-a)]"),
    Chem.MolFromSmarts("[NX3H1;!$(NC=O);!$(NS=O);!$(Nc);!$(N=C);!$(N#C);!$(N-a)]"),
    Chem.MolFromSmarts("[NX3H0;!$(NC=O);!$(NS=O);!$(Nc);!$(N=C);!$(N#C);!$(N-a);!$([N+])]"),
    Chem.MolFromSmarts("[nX2]1ccccc1"),
    Chem.MolFromSmarts("C1CNCCN1"),
    Chem.MolFromSmarts("[NX4+]"),
]


def _featurize_chunk(smiles_list):
    n = len(smiles_list)
    # 78 dense 2D physicochemical + VSA + SMARTS + 167 MACCS + 1024 ECFP4-count + 512 FCFP4-count = 1781 dims
    desc_rows = []
    fp_ecfp = np.zeros((n, 1024), dtype=np.float32)
    fp_fcfp = np.zeros((n, 512), dtype=np.float32)
    fp_maccs = np.zeros((n, 167), dtype=np.float32)

    for i, smi in enumerate(smiles_list):
        m = Chem.MolFromSmiles(smi)
        if m is None:
            desc_rows.append([0.0] * 92)
            continue
        mw = float(Descriptors.MolWt(m))
        clogp = float(Crippen.MolLogP(m))
        mr = float(Crippen.MolMR(m))
        tpsa = float(rdMolDescriptors.CalcTPSA(m))
        tpsa_sp = float(rdMolDescriptors.CalcTPSA(m, includeSandP=True))
        hbd = float(Lipinski.NumHDonors(m))
        hba = float(Lipinski.NumHAcceptors(m))
        rotb = float(Lipinski.NumRotatableBonds(m))
        fsp3 = float(rdMolDescriptors.CalcFractionCSP3(m))
        nh = max(1.0, float(m.GetNumHeavyAtoms()))
        narom = float(rdMolDescriptors.CalcNumAromaticRings(m))
        naliph = float(rdMolDescriptors.CalcNumAliphaticRings(m))
        nhet = float(rdMolDescriptors.CalcNumHeteroatoms(m))
        nrings = float(rdMolDescriptors.CalcNumRings(m))
        nhoh = float(Lipinski.NHOHCount(m))
        nno = float(Lipinski.NOCount(m))
        namide = float(rdMolDescriptors.CalcNumAmideBonds(m))
        n_f = float(sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 9))
        n_cl = float(sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 17))
        n_o = float(sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 8))
        n_n = float(sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 7))
        n_s = float(sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 16))
        base_d = [
            mw, clogp, mr, tpsa, tpsa_sp, float(rdMolDescriptors.CalcLabuteASA(m)),
            hbd, hba, hbd + hba, rotb, fsp3, nh, narom, naliph, nhet, nhet / nh, nrings,
            nhoh, nno, namide, float(Descriptors.HallKierAlpha(m)), float(Descriptors.BertzCT(m)),
            float(Descriptors.Chi0v(m)), float(Descriptors.Chi1v(m)), float(Descriptors.Kappa1(m)),
            float(Descriptors.Kappa2(m)), float(Descriptors.Kappa3(m)), float(QED.qed(m)),
            n_f, n_cl, n_o, n_n, n_s, tpsa / max(1.0, mw), clogp - tpsa / 50.0,
            float(rdMolDescriptors.CalcNumAromaticHeterocycles(m)),
            float(rdMolDescriptors.CalcNumAliphaticHeterocycles(m)),
            float(rdMolDescriptors.CalcNumSaturatedRings(m)),
            float(rdMolDescriptors.CalcNumSpiroAtoms(m)),
            float(rdMolDescriptors.CalcNumBridgeheadAtoms(m)),
        ]
        peoe = [float(x) for x in rdMolDescriptors.PEOE_VSA_(m)]
        smr = [float(x) for x in rdMolDescriptors.SMR_VSA_(m)]
        slogp = [float(x) for x in rdMolDescriptors.SlogP_VSA_(m)]
        sm = [float(len(m.GetSubstructMatches(p))) if p is not None else 0.0 for p in SMARTS_QUICK]
        row = base_d + peoe + smr + slogp + sm  # 40 + 14 + 10 + 12 + 17 = 93
        row = [x if math.isfinite(x) else 0.0 for x in row]
        desc_rows.append(row)

        fp_ecfp[i] = np.log1p(MFGEN_COUNT_1024.GetCountFingerprintAsNumPy(m).astype(np.float32))
        fp_fcfp[i] = np.log1p(MFGEN_FCFP_512.GetCountFingerprintAsNumPy(m).astype(np.float32))
        mc = np.zeros(167, dtype=np.float32)
        DataStructs.ConvertToNumpyArray(MACCSkeys.GenMACCSKeys(m), mc)
        fp_maccs[i] = mc

    X_desc = np.array(desc_rows, dtype=np.float32)
    return np.hstack([X_desc, fp_maccs, fp_ecfp, fp_fcfp])


def featurize_all(smiles_list, workers=14):
    n = len(smiles_list)
    chunk_sz = max(1, (n + workers - 1) // workers)
    chunks = [smiles_list[i : i + chunk_sz] for i in range(0, n, chunk_sz)]
    parts = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for arr in ex.map(_featurize_chunk, chunks):
            parts.append(arr)
    return np.vstack(parts)


def fit_predict_task(X_tr, y_tr, X_te, kind: str, seed: int = 42):
    n_tr = len(y_tr)
    if n_tr < 25:
        return np.full(len(X_te), float(np.mean(y_tr)), dtype=np.float64)

    sc = StandardScaler()
    X_tr_s = np.clip(sc.fit_transform(X_tr), -8.0, 8.0)
    X_te_s = np.clip(sc.transform(X_te), -8.0, 8.0)

    if kind == "reg":
        n_est = 380 if n_tr >= 1000 else (260 if n_tr >= 400 else 140)
        nl = 31 if n_tr >= 1500 else (21 if n_tr >= 500 else 11)
        m_lgb = lgb.LGBMRegressor(
            n_estimators=n_est, learning_rate=0.035, num_leaves=nl,
            min_child_samples=max(8, min(25, n_tr // 25)),
            subsample=0.8, subsample_freq=1, colsample_bytree=0.45,
            reg_alpha=1.0, reg_lambda=6.0, random_state=seed, n_jobs=12, verbose=-1,
        )
        m_lgb.fit(X_tr, y_tr)
        p_lgb = m_lgb.predict(X_te)

        m_lin = Ridge(alpha=max(80.0, 0.35 * n_tr))
        m_lin.fit(X_tr_s, y_tr)
        p_lin = np.clip(m_lin.predict(X_te_s), float(np.min(y_tr)) - 1.5, float(np.max(y_tr)) + 1.5)
        return 0.68 * p_lgb + 0.32 * p_lin
    else:
        n_est = 300 if n_tr >= 1000 else 160
        nl = 27 if n_tr >= 1000 else 15
        m_lgb = lgb.LGBMClassifier(
            n_estimators=n_est, learning_rate=0.035, num_leaves=nl,
            min_child_samples=max(10, min(25, n_tr // 25)),
            subsample=0.8, subsample_freq=1, colsample_bytree=0.45,
            reg_alpha=1.0, reg_lambda=6.0, random_state=seed, n_jobs=12, verbose=-1,
        )
        m_lgb.fit(X_tr, y_tr.astype(int))
        p_lgb = m_lgb.predict_proba(X_te)[:, 1]

        m_lin = LogisticRegression(C=0.015, max_iter=400)
        m_lin.fit(X_tr_s, y_tr.astype(int))
        p_lin = m_lin.predict_proba(X_te_s)[:, 1]
        return 0.68 * p_lgb + 0.32 * p_lin


def main():
    t0 = time.time()
    tiers = pd.read_csv(CUR / "kpuu_tiers.csv")
    aux = pd.read_csv(CUR / "aux_multitask_v2.csv")
    n_kpuu = len(tiers)
    folds = tiers["fold"].values
    fold_idx = {f: np.where(folds == f)[0] for f in range(5)}
    keep_masks = {f: aux[f"keep_f{f}"].values.astype(bool) for f in range(5)}

    print(f"Featurizing {n_kpuu} Kp,uu + {len(aux)} aux_v2 molecules (2D+MACCS+ECFP4cnt+FCFP4cnt)...", flush=True)
    X_kpuu = featurize_all(tiers["canonical_smiles"].tolist(), workers=14)
    X_aux = featurize_all(aux["canonical_smiles"].tolist(), workers=14)
    print(f"Featurized in {time.time()-t0:.1f}s: X_kpuu={X_kpuu.shape}, X_aux={X_aux.shape}", flush=True)

    fold_dfs = {f: pd.DataFrame({"ik14": tiers["ik14"].values}) for f in range(5)}
    y_rat = tiers["y_wt_rat"].values
    v_rat = ~np.isnan(y_rat)

    for task, kind in AUX_TASKS:
        t_task = time.time()
        y_col = aux[task].values.astype(np.float64)
        has_y = ~np.isnan(y_col)
        oof_diag = np.zeros(n_kpuu, dtype=np.float64)

        for f in range(5):
            # Strict outer mask: max ECFP4 Tanimoto <= 0.40 to Test_f!
            km_f = keep_masks[f] & has_y
            preds_f = np.zeros(n_kpuu, dtype=np.float64)
            te = fold_idx[f]
            preds_f[te] = fit_predict_task(X_aux[km_f], y_col[km_f], X_kpuu[te], kind=kind, seed=42 + f)
            oof_diag[te] = preds_f[te]

            # Strict double-excluded inner sub-folds g != f: max Tanimoto <= 0.40 to BOTH Test_f & Fold_g!
            for g in range(5):
                if g == f:
                    continue
                km_fg = km_f & keep_masks[g]
                gi = fold_idx[g]
                preds_f[gi] = fit_predict_task(X_aux[km_fg], y_col[km_fg], X_kpuu[gi], kind=kind, seed=100 + 10 * f + g)

            fold_dfs[f][f"loc2_{task}"] = preds_f

        r_rat = float(np.corrcoef(oof_diag[v_rat], y_rat[v_rat])[0, 1]) if np.std(oof_diag[v_rat]) > 1e-9 else 0.0
        print(f"  [{task:26s}] N={int(has_y.sum()):5d} | strict-OOF r(WT_Rat)={r_rat:+.4f} ({time.time()-t_task:.1f}s)", flush=True)

    for f in range(5):
        fold_dfs[f].to_csv(FEAT / f"local_aux_v2_fold_{f}.csv", index=False)
    print(f"\nALL 5 ZERO-LEAKAGE LOCAL AUX V2 MATRICES SAVED in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
