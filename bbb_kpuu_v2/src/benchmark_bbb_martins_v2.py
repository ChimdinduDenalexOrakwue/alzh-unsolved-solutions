#!/usr/bin/env python3
"""Strictly isolated secondary TDC BBB_Martins benchmark (N=1,920 canonical compounds).
NEVER touches or leaks into Kp,uu,brain features or models!
Evaluates exact connected-component ECFP4 Tanimoto <= 0.40 split vs standard Bemis-Murcko split.
"""
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
from catboost import CatBoostRegressor, CatBoostClassifier
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, MACCSkeys, QED, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.metrics import average_precision_score, roc_auc_score

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
RES = ROOT / "results"
MFGEN_2048 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
MFGEN_1024 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)


def _feat_chunk(smis):
    rows_d, rows_fp, rows_mc = [], [], []
    for smi in smis:
        m = Chem.MolFromSmiles(smi)
        mw = float(Descriptors.MolWt(m))
        clogp = float(Crippen.MolLogP(m))
        tpsa = float(rdMolDescriptors.CalcTPSA(m))
        hbd = float(Lipinski.NumHDonors(m))
        hba = float(Lipinski.NumHAcceptors(m))
        nh = max(1.0, float(m.GetNumHeavyAtoms()))
        d = [
            mw, clogp, float(Crippen.MolMR(m)), tpsa,
            float(rdMolDescriptors.CalcTPSA(m, includeSandP=True)),
            float(rdMolDescriptors.CalcLabuteASA(m)),
            hbd, hba, hbd + hba, float(Lipinski.NumRotatableBonds(m)),
            float(rdMolDescriptors.CalcFractionCSP3(m)), nh,
            float(rdMolDescriptors.CalcNumAromaticRings(m)),
            float(rdMolDescriptors.CalcNumAliphaticRings(m)),
            float(rdMolDescriptors.CalcNumHeteroatoms(m)),
            float(rdMolDescriptors.CalcNumHeteroatoms(m)) / nh,
            float(rdMolDescriptors.CalcNumRings(m)),
            float(Lipinski.NHOHCount(m)), float(Lipinski.NOCount(m)),
            float(rdMolDescriptors.CalcNumAmideBonds(m)),
            float(Descriptors.HallKierAlpha(m)), float(Descriptors.BertzCT(m)),
            float(Descriptors.Kappa1(m)), float(Descriptors.Kappa2(m)),
            float(Descriptors.Kappa3(m)), float(QED.qed(m)),
            tpsa / max(1.0, mw), clogp - tpsa / 50.0,
        ]
        d += [float(x) for x in rdMolDescriptors.PEOE_VSA_(m)]
        d += [float(x) for x in rdMolDescriptors.SMR_VSA_(m)]
        d += [float(x) for x in rdMolDescriptors.SlogP_VSA_(m)]
        d = [x if math.isfinite(x) else 0.0 for x in d]
        rows_d.append(d)
        rows_fp.append(MFGEN_1024.GetCountFingerprintAsNumPy(m).astype(np.float32))
        mc = np.zeros(167, dtype=np.float32)
        DataStructs.ConvertToNumpyArray(MACCSkeys.GenMACCSKeys(m), mc)
        rows_mc.append(mc)
    return np.array(rows_d, dtype=np.float32), np.vstack(rows_fp), np.vstack(rows_mc)


def make_strict_cc_folds(fps, y, threshold=0.40, n_folds=5):
    n = len(fps)
    r_e, c_e = [], []
    sim_mat = np.eye(n, dtype=np.float32)
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1 :])
        for off, s in enumerate(sims):
            j = i + 1 + off
            sim_mat[i, j] = sim_mat[j, i] = s
            if s > threshold:
                r_e.extend([i, j]); c_e.extend([j, i])
    adj = csr_matrix((np.ones(len(r_e), dtype=np.int8), (r_e, c_e)), shape=(n, n))
    n_comp, labels = connected_components(adj, directed=False)
    comps = [(c, int((labels == c).sum()), np.where(labels == c)[0].tolist()) for c in range(n_comp)]
    comps.sort(key=lambda x: (-x[1], x[0]))
    counts = [0] * n_folds
    fold_arr = np.full(n, -1, dtype=int)
    for _, sz, idxs in comps:
        bf = min(range(n_folds), key=lambda f: counts[f])
        for i in idxs:
            fold_arr[i] = bf
        counts[bf] += sz
    max_s = max(float(sim_mat[np.ix_(fold_arr != f, fold_arr == f)].max()) for f in range(n_folds))
    assert max_s <= threshold + 1e-7
    return fold_arr, n_comp, max_s, sim_mat


def make_murcko_folds(smis, sim_mat, n_folds=5):
    scaf_map = {}
    for i, s in enumerate(smis):
        m = Chem.MolFromSmiles(s)
        try:
            sc = MurckoScaffold.MurckoScaffoldSmiles(mol=m) if m else ""
        except Exception:
            sc = s
        scaf_map.setdefault(sc, []).append(i)
    groups = sorted(scaf_map.values(), key=lambda g: -len(g))
    counts = [0] * n_folds
    fold_arr = np.full(len(smis), -1, dtype=int)
    for g in groups:
        bf = min(range(n_folds), key=lambda f: counts[f])
        for i in g:
            fold_arr[i] = bf
        counts[bf] += len(g)
    max_s = max(float(sim_mat[np.ix_(fold_arr != f, fold_arr == f)].max()) for f in range(n_folds))
    return fold_arr, max_s


def eval_split(X_fp, X_full, y, folds):
    oof_fp = np.zeros(len(y))
    oof_ens = np.zeros(len(y))
    for f in range(5):
        tr = folds != f
        te = folds == f
        m_fp = lgb.LGBMClassifier(n_estimators=250, learning_rate=0.04, num_leaves=23, subsample=0.8, colsample_bytree=0.5, random_state=42 + f, n_jobs=8, verbose=-1)
        m_fp.fit(X_fp[tr], y[tr])
        oof_fp[te] = m_fp.predict_proba(X_fp[te])[:, 1]

        m1 = lgb.LGBMClassifier(n_estimators=320, learning_rate=0.035, num_leaves=23, subsample=0.8, colsample_bytree=0.5, reg_lambda=4.0, random_state=42 + f, n_jobs=8, verbose=-1)
        m1.fit(X_full[tr], y[tr])
        m2 = CatBoostClassifier(iterations=650, learning_rate=0.035, depth=5, l2_leaf_reg=6.0, random_seed=42 + f, verbose=0)
        m2.fit(X_full[tr], y[tr])
        m3 = ExtraTreesClassifier(n_estimators=400, max_features=0.35, min_samples_leaf=2, random_state=42 + f, n_jobs=-1)
        m3.fit(X_full[tr], y[tr])
        oof_ens[te] = (m1.predict_proba(X_full[te])[:, 1] + m2.predict_proba(X_full[te])[:, 1] + m3.predict_proba(X_full[te])[:, 1]) / 3.0

    return {
        "ecfp4_only_lgb_auroc": round(float(roc_auc_score(y, oof_fp)), 4),
        "ecfp4_only_lgb_auprc": round(float(average_precision_score(y, oof_fp)), 4),
        "mechanistic_ensemble_auroc": round(float(roc_auc_score(y, oof_ens)), 4),
        "mechanistic_ensemble_auprc": round(float(average_precision_score(y, oof_ens)), 4),
        "auroc_lift": round(float(roc_auc_score(y, oof_ens) - roc_auc_score(y, oof_fp)), 4),
    }


def main():
    t0 = time.time()
    df = pd.read_csv(CUR / "bench_tdc_bbb_martins.csv")
    smis = df["canonical_smiles"].tolist()
    y = df["y"].values.astype(int)
    mols = [Chem.MolFromSmiles(s) for s in smis]
    fps = [MFGEN_2048.GetFingerprint(m) for m in mols]

    chunks = [smis[i : i + 200] for i in range(0, len(smis), 200)]
    ds, fps_c, mcs = [], [], []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for d, fp, mc in ex.map(_feat_chunk, chunks):
            ds.append(d); fps_c.append(fp); mcs.append(mc)
    X_d = np.vstack(ds)
    X_fp = np.vstack(fps_c)
    X_full = np.hstack([X_d, np.vstack(mcs), X_fp])

    f_cc, n_comp, max_cc, sim_mat = make_strict_cc_folds(fps, y, threshold=0.40, n_folds=5)
    f_mk, max_mk = make_murcko_folds(smis, sim_mat, n_folds=5)

    res = {
        "dataset": "TDC BBB_Martins (strictly isolated secondary benchmark, ZERO overlap with Kp,uu features)",
        "n_compounds": int(len(df)),
        "strict_cc_tanimoto_le_040": {
            "n_components": int(n_comp),
            "max_cross_fold_tanimoto": round(max_cc, 6),
            **eval_split(X_fp, X_full, y, f_cc),
        },
        "standard_bemis_murcko": {
            "max_cross_fold_tanimoto": round(max_mk, 6),
            **eval_split(X_fp, X_full, y, f_mk),
        },
        "runtime_sec": round(time.time() - t0, 1),
    }
    (RES / "bbb_martins_secondary_v2.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2), flush=True)


if __name__ == "__main__":
    main()
