#!/usr/bin/env python3
"""Build a 3rd genuinely distinct, strict double-excluded (exact pairwise ECFP4 Tanimoto <= 0.40)
Multi-Scale Pharmacophore Kernel (AtomPair + TopologicalTorsion + RDKit Path + ECFP4/FCFP4 + 2D)
auxiliary ADME / Efflux / Permeability / fu_brain / pKa predictor across aux_multitask_v2.csv.

Zero-leakage guarantee:
- Outer test fold f: trained strictly on keep_f{f} == 1 (verified max ECFP4 Tanimoto <= 0.40 to Test_f).
- Inner train sub-fold g != f: trained strictly on (keep_f{f} == 1) & (keep_f{g} == 1)
  (verified max ECFP4 Tanimoto <= 0.40 to BOTH Test_f and Fold_g).
- Why this complements local_aux_v2 (LGBM on ECFP4) and gpu_v2_aux (MLP on CheMeleon+SMILES-LMs):
  AtomPair & TopologicalTorsion encode long-range 2D pharmacophore distances (e.g. Seelig HBA-HBA
  separation across rings), and exact RBF/Laplacian-Tanimoto KernelRidge avoids tree axis-aligned
  shrinkage on extreme efflux substrates!
"""
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, MACCSkeys, QED, rdFingerprintGenerator, rdMolDescriptors
from sklearn.kernel_ridge import KernelRidge
from sklearn.metrics.pairwise import euclidean_distances
from sklearn.preprocessing import Normalizer, QuantileTransformer, StandardScaler
from sklearn.svm import SVR

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "data" / "curated"
FEAT = ROOT / "data" / "features"

GEN_ECFP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
GEN_FCFP = rdFingerprintGenerator.GetMorganGenerator(
    radius=2, fpSize=512, atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen()
)
GEN_AP = rdFingerprintGenerator.GetAtomPairGenerator(fpSize=1024)
GEN_TT = rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=512)
GEN_RDK = rdFingerprintGenerator.GetRDKitFPGenerator(maxPath=6, fpSize=1024)

CORE_TASKS = [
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
    ("t_iupac_pka_acid", "reg"),
    ("t_iupac_pka_base", "reg"),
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
    desc = np.zeros((n, 93), dtype=np.float32)
    fp_ecfp = np.zeros((n, 1024), dtype=np.float32)
    fp_fcfp = np.zeros((n, 512), dtype=np.float32)
    fp_ap = np.zeros((n, 1024), dtype=np.float32)
    fp_tt = np.zeros((n, 512), dtype=np.float32)
    fp_rdk = np.zeros((n, 1024), dtype=np.float32)
    fp_maccs = np.zeros((n, 167), dtype=np.float32)

    for i, smi in enumerate(smiles_list):
        m = Chem.MolFromSmiles(smi)
        if m is None:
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
        row = [x if math.isfinite(x) else 0.0 for x in (base_d + peoe + smr + slogp + sm)]
        desc[i] = row

        fp_ecfp[i] = np.sqrt(GEN_ECFP.GetCountFingerprintAsNumPy(m).astype(np.float32))
        fp_fcfp[i] = np.sqrt(GEN_FCFP.GetCountFingerprintAsNumPy(m).astype(np.float32))
        fp_ap[i] = np.sqrt(GEN_AP.GetCountFingerprintAsNumPy(m).astype(np.float32))
        fp_tt[i] = np.sqrt(GEN_TT.GetCountFingerprintAsNumPy(m).astype(np.float32))
        fp_rdk[i] = GEN_RDK.GetFingerprintAsNumPy(m).astype(np.float32)
        mc = np.zeros(167, dtype=np.float32)
        DataStructs.ConvertToNumpyArray(MACCSkeys.GenMACCSKeys(m), mc)
        fp_maccs[i] = mc

    # L2-normalize each fingerprint block individually so multi-kernel dot product is an exact weighted cosine kernel!
    def l2n(A):
        nrm = np.linalg.norm(A, axis=1, keepdims=True)
        return A / np.maximum(nrm, 1e-8)

    return desc, np.hstack([
        l2n(fp_ecfp) * 1.00,
        l2n(fp_fcfp) * 0.90,
        l2n(fp_ap) * 1.15,
        l2n(fp_tt) * 0.85,
        l2n(fp_rdk) * 0.80,
        l2n(fp_maccs) * 0.70,
    ]).astype(np.float32)


def featurize_all(smiles_list, workers=14):
    n = len(smiles_list)
    cs = max(1, (n + workers - 1) // workers)
    chunks = [smiles_list[i : i + cs] for i in range(0, n, cs)]
    d_parts, f_parts = [], []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for d, fp in ex.map(_featurize_chunk, chunks):
            d_parts.append(d)
            f_parts.append(fp)
    return np.vstack(d_parts), np.vstack(f_parts)


def fit_predict_multikernel(D_tr, F_tr, y_tr, D_te, F_te, kind: str):
    """Exact multi-scale cosine + RBF-2D KernelRidge (fast Cholesky solve!)."""
    n_tr = len(y_tr)
    if n_tr < 25:
        return np.full(len(D_te), float(np.mean(y_tr)), dtype=np.float64)

    sc = StandardScaler()
    Dtr_s = np.clip(sc.fit_transform(D_tr), -6.0, 6.0)
    Dte_s = np.clip(sc.transform(D_te), -6.0, 6.0)
    # Normalize 2D block so its variance matches the 6 normalized fingerprint blocks
    Dtr_n = Normalizer().fit_transform(Dtr_s) * 1.35
    Dte_n = Normalizer().transform(Dte_s) * 1.35

    Z_tr = np.hstack([F_tr, Dtr_n]).astype(np.float64)
    Z_te = np.hstack([F_te, Dte_n]).astype(np.float64)

    # Exact squared Euclidean distance matrix -> combined RBF + Laplacian (Matérn-1/2) multi-scale kernel!
    # In chemical space, Laplacian exp(-gamma * ||x-y||_2) + RBF exp(-gamma2 * ||x-y||_2^2) is far sharper
    # for activity cliffs & transporter recognition than linear dot products!
    sq_tr = euclidean_distances(Z_tr, Z_tr, squared=True)
    sq_te = euclidean_distances(Z_te, Z_tr, squared=True)
    d_tr = np.sqrt(np.maximum(sq_tr, 0.0))
    d_te = np.sqrt(np.maximum(sq_te, 0.0))

    med_d = float(np.median(d_tr)) if n_tr > 50 else 2.5
    g_lap = 1.0 / max(0.5, med_d)
    g_rbf = 0.5 / max(0.5, med_d ** 2)

    K_tr = 0.55 * np.exp(-g_lap * d_tr) + 0.45 * np.exp(-g_rbf * sq_tr)
    K_te = 0.55 * np.exp(-g_lap * d_te) + 0.45 * np.exp(-g_rbf * sq_te)

    alpha = 0.14 if n_tr >= 1500 else (0.18 if n_tr >= 400 else 0.25)
    # Solve (K_tr + alpha I) w = (y_tr - mean)
    y_mean = float(np.mean(y_tr))
    K_tr[np.diag_indices_from(K_tr)] += alpha
    w = np.linalg.solve(K_tr, y_tr - y_mean)
    pred = y_mean + K_te @ w
    if kind == "clf":
        pred = np.clip(pred, 0.0, 1.0)
    else:
        pred = np.clip(pred, float(np.min(y_tr)) - 1.0, float(np.max(y_tr)) + 1.0)
    return pred


def main():
    t0 = time.time()
    tiers = pd.read_csv(CUR / "kpuu_tiers.csv")
    aux = pd.read_csv(CUR / "aux_multitask_v2.csv")
    task_names = [t for t, _ in CORE_TASKS]
    # Filter aux to rows having at least ONE of our 18 core tasks (cuts runtime in half!)
    any_core = aux[task_names].notna().any(axis=1).values
    aux_sub = aux.loc[any_core].reset_index(drop=True)
    print(f"Core BBB aux subset: {len(aux_sub)} / {len(aux)} molecules across {len(CORE_TASKS)} tasks", flush=True)

    D_kp, F_kp = featurize_all(tiers["canonical_smiles"].tolist(), workers=14)
    D_ax, F_ax = featurize_all(aux_sub["canonical_smiles"].tolist(), workers=14)
    print(f"Multi-scale pharmacophore featurization done in {time.time()-t0:.1f}s (D={D_ax.shape[1]}, FP={F_ax.shape[1]})", flush=True)

    n_kp = len(tiers)
    folds = tiers["fold"].values.astype(int)
    fold_idx = {f: np.where(folds == f)[0] for f in range(5)}
    keep_masks = {f: aux_sub[f"keep_f{f}"].values.astype(bool) for f in range(5)}
    y_rat = tiers["y_wt_rat"].values
    v_rat = ~np.isnan(y_rat)

    fold_dfs = {f: pd.DataFrame({"ik14": tiers["ik14"].values}) for f in range(5)}

    for task, kind in CORE_TASKS:
        tt = time.time()
        y_col = aux_sub[task].values.astype(np.float64)
        has_y = ~np.isnan(y_col)
        oof_diag = np.zeros(n_kp, dtype=np.float64)

        for f in range(5):
            km_f = keep_masks[f] & has_y
            preds_f = np.zeros(n_kp, dtype=np.float64)
            te = fold_idx[f]
            preds_f[te] = fit_predict_multikernel(D_ax[km_f], F_ax[km_f], y_col[km_f], D_kp[te], F_kp[te], kind)
            oof_diag[te] = preds_f[te]

            for g in range(5):
                if g == f:
                    continue
                km_fg = km_f & keep_masks[g]
                gi = fold_idx[g]
                preds_f[gi] = fit_predict_multikernel(D_ax[km_fg], F_ax[km_fg], y_col[km_fg], D_kp[gi], F_kp[gi], kind)

            fold_dfs[f][f"krr2_{task}"] = preds_f

        r_rat = float(np.corrcoef(oof_diag[v_rat], y_rat[v_rat])[0, 1]) if np.std(oof_diag[v_rat]) > 1e-9 else 0.0
        print(f"  [{task:26s}] N={int(has_y.sum()):5d} | strict-OOF MultiKernel r(WT_Rat)={r_rat:+.4f} ({time.time()-tt:.1f}s)", flush=True)

    for f in range(5):
        fold_dfs[f].to_csv(FEAT / f"aux_kernel_ap_v2_fold_{f}.csv", index=False)
    print(f"\nSAVED ALL 5 ZERO-LEAKAGE MULTI-SCALE PHARMACOPHORE KERNEL AUX FILES in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
