#!/usr/bin/env python3
"""Secondary benchmark from agent.txt: TDC BBB_Martins under strict ECFP4 Tanimoto <= 0.40 cluster split & Bemis-Murcko scaffold split."""
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import MACCSkeys, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.ensemble import ExtraTreesClassifier

from featurize_3d_mechanistic import featurize_one

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
RES_DIR = ROOT / "results"
MFGEN_2048 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
MFGEN_1024 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)


def _feat_chunk(smis):
    ds, fps, mcs = [], [], []
    for i, s in enumerate(smis):
        _, d = featurize_one((i, s, False))
        ds.append(d)
        m = Chem.MolFromSmiles(s)
        fps.append(MFGEN_1024.GetFingerprintAsNumPy(m).astype(np.float32))
        mc = np.zeros(167, dtype=np.float32)
        DataStructs.ConvertToNumpyArray(MACCSkeys.GenMACCSKeys(m), mc)
        mcs.append(mc)
    return ds, np.vstack(fps), np.vstack(mcs)


def main():
    t0 = time.time()
    df = pd.read_csv(CUR / "bench_tdc_bbb_martins.csv")
    smis = df["canonical_smiles"].tolist()
    y = df["y"].values.astype(int)
    n = len(df)
    mols = [Chem.MolFromSmiles(s) for s in smis]
    fps2048 = [MFGEN_2048.GetFingerprint(m) for m in mols]

    # 1. Standard Bemis-Murcko scaffold 5-fold split
    scaf_map = {}
    for i, m in enumerate(mols):
        try:
            sc = MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False) or f"acyclic_{i}"
        except Exception:
            sc = f"fallback_{i}"
        scaf_map.setdefault(sc, []).append(i)
    murcko_folds = np.zeros(n, dtype=int)
    f_cnt = [0] * 5
    for sc, idxs in sorted(scaf_map.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        bf = min(range(5), key=lambda f: f_cnt[f])
        for i in idxs:
            murcko_folds[i] = bf
        f_cnt[bf] += len(idxs)

    # 2. Strict ECFP4 Tanimoto <= 0.40 connected-component 5-fold split
    rows_e, cols_e = [], []
    sim_mat = np.eye(n, dtype=np.float32)
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps2048[i], fps2048[i + 1 :])
        for off, s in enumerate(sims):
            j = i + 1 + off
            sim_mat[i, j] = sim_mat[j, i] = s
            if s > 0.40:
                rows_e.extend([i, j])
                cols_e.extend([j, i])
    n_comp, labels = connected_components(csr_matrix((np.ones(len(rows_e), dtype=np.int8), (rows_e, cols_e)), shape=(n, n)), directed=False)
    strict_folds = np.zeros(n, dtype=int)
    f_cnt2 = [0] * 5
    for c in sorted(range(n_comp), key=lambda k: (-int(np.sum(labels == k)), k)):
        idxs = np.where(labels == c)[0]
        bf = min(range(5), key=lambda f: f_cnt2[f])
        strict_folds[idxs] = bf
        f_cnt2[bf] += len(idxs)

    max_strict_sim = max(float(sim_mat[np.ix_(strict_folds != f, strict_folds == f)].max()) for f in range(5))
    max_murcko_sim = max(float(sim_mat[np.ix_(murcko_folds != f, murcko_folds == f)].max()) for f in range(5))
    assert max_strict_sim <= 0.40 + 1e-7

    # Featurize 2D + pH 7.4 + MACCS + ECFP4
    chunks = [smis[i : i + 160] for i in range(0, n, 160)]
    all_d, all_fp, all_mc = [], [], []
    with ProcessPoolExecutor(max_workers=12) as ex:
        for d, fp, mc in ex.map(_feat_chunk, chunks):
            all_d.extend(d)
            all_fp.append(fp)
            all_mc.append(mc)
    df_d = pd.DataFrame(all_d).fillna(0.0)
    X_mech = np.hstack([df_d.values.astype(np.float32), np.vstack(all_mc), np.vstack(all_fp)])
    X_ecfp = np.vstack(all_fp)

    results = {
        "n_molecules": int(n),
        "positive_rate": round(float(y.mean()), 4),
        "murcko_max_cross_fold_tanimoto": round(max_murcko_sim, 4),
        "strict_max_cross_fold_tanimoto": round(max_strict_sim, 6),
        "strict_n_components": int(n_comp),
        "splits": {},
    }

    for sname, fls in [("bemis_murcko_5fold", murcko_folds), ("strict_tanimoto_le_040_5fold", strict_folds)]:
        out_s = {}
        for mname, X_use in [("ECFP4_only_LGB", X_ecfp), ("Mechanistic_2D_pH74_MACCS_ECFP4_Ensemble", X_mech)]:
            oof = np.zeros(n)
            for f in range(5):
                tr, te = fls != f, fls == f
                clf1 = lgb.LGBMClassifier(n_estimators=300, learning_rate=0.04, num_leaves=23, subsample=0.8, colsample_bytree=0.5, reg_lambda=5.0, random_state=42 + f, n_jobs=8, verbose=-1)
                clf1.fit(X_use[tr], y[tr])
                p1 = clf1.predict_proba(X_use[te])[:, 1]
                if "Ensemble" in mname:
                    clf2 = ExtraTreesClassifier(n_estimators=400, max_features="sqrt", min_samples_leaf=2, random_state=42 + f, n_jobs=-1)
                    clf2.fit(X_use[tr], y[tr])
                    p2 = clf2.predict_proba(X_use[te])[:, 1]
                    oof[te] = 0.55 * p1 + 0.45 * p2
                else:
                    oof[te] = p1
            auroc = float(roc_auc_score(y, oof))
            auprc = float(average_precision_score(y, oof))
            out_s[mname] = {"auroc": round(auroc, 4), "auprc": round(auprc, 4)}
            print(f"  BBB_Martins [{sname:28s}] {mname:40s} | AUROC={auroc:.4f} | AUPRC={auprc:.4f}", flush=True)
        results["splits"][sname] = out_s

    (RES_DIR / "bbb_martins_secondary_benchmark.json").write_text(json.dumps(results, indent=2))
    print(f"Saved BBB_Martins secondary benchmark in {time.time()-t0:.1f}s (Note: strictly separate from Kp,uu target!)")


if __name__ == "__main__":
    main()
