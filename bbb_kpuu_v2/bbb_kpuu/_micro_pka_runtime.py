"""Self-contained pure-sklearn/RDKit site-aware micro-pKa runtime bundled inside `bbb_kpuu`.

Requires only core package dependencies (`numpy`, `scipy`, `rdkit`, `scikit-learn`, `joblib`)
with zero optional LightGBM dependency, ensuring identical trained micro-pKa ionization in both
editable repo installs and isolated wheel-only virtual environments.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union

import joblib
import numpy as np
import scipy.sparse as sp
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski, MACCSkeys, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from sklearn.metrics.pairwise import euclidean_distances

RDLogger.DisableLog("rdApp.*")

PACKAGED_PKA_BUNDLE = Path(__file__).resolve().parent / "models" / "micro_pka_bundle.joblib"

ALLOWED_ELEMENTS = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
_LFC = rdMolStandardize.LargestFragmentChooser()
_UNCHARGER = rdMolStandardize.Uncharger()

_MFGEN_R1 = rdFingerprintGenerator.GetMorganGenerator(radius=1, fpSize=128)
_MFGEN_R2 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=256)
_MFGEN_R3 = rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=256)
_MFGEN_MOL = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=512)

ACID_TEMPLATES = [
    ("sulfonic_acid", "[SX4](=O)(=O)[OX2H1]", 3),
    ("sulfinic_acid", "[SX3](=O)[OX2H1]", 2),
    ("phosphonic_acid", "[PX4](=O)[OX2H1]", 2),
    ("carboxylic_acid", "[CX3](=O)[OX2H1]", 2),
    ("carbothioic_acid", "[CX3](=S)[SX2H1,OX2H1]", 2),
    ("tetrazole_nh", "[nH1,NH1]1[n,N][n,N][n,N][c,C]1", 0),
    ("acylsulfonamide_nh", "[CX3](=O)[NX3H1][SX4](=O)(=O)", 2),
    ("sulfonylurea_nh", "[SX4](=O)(=O)[NX3H1][CX3](=[O,S])[NX3]", 3),
    ("imide_barbiturate_nh", "[CX3](=[O,S])[NX3H1][CX3](=[O,S])", 2),
    ("hydroxamic_acid", "[CX3](=O)[NX3][OX2H1]", 3),
    ("vinylogous_enol", "[OX1]=[CX3][CX3]=[CX3][OX2H1]", 4),
    ("enol_conj", "[#6]=[#6]([OX2H1])[#6]=O", 2),
    ("beta_dicarbonyl_ch", "[CX3](=O)[CX4;H1,H2][CX3](=O)", 2),
    ("sulfonamide_nh", "[SX4](=O)(=O)[NX3;H1,H2;!$(NC=O)]", 3),
    ("phenol_het_oh", "[c,n][OX2H1]", 1),
    ("lactim_oh", "[NX2]=[CX3][OX2H1]", 2),
    ("thiol", "[#6][SX2H1]", 1),
    ("boronic_acid", "[BX3][OX2H1]", 1),
    ("oxime_oh", "[#6]=[NX2][OX2H1]", 2),
    ("azole_nh", "[nH1]1[n,c][n,c][n,c][n,c]1", 0),
    ("cyclic_lactam_nh", "[#7;H1;R][CX3;R](=[O,S])", 0),
    ("thioamide_nh", "[CX3](=S)[NX3;H1,H2]", 2),
    ("acylhydrazide_nh", "[CX3](=[O,S])[NX3H1][NX3]", 2),
    ("enol_generic", "[CX3]=[CX3][OX2H1]", 2),
    ("perfluoro_oh", "[CX4](F)(F)[OX2H1]", 3),
    ("perfluoro_ch2oh", "[CX4](F)(F)[CX4][OX2H1]", 4),
    ("nitro_ch", "[CX4;H1,H2][N+](=O)[O-]", 0),
    ("activated_ch", "[CX3](=O)[CX4;H1,H2][c]", 2),
    ("aryl_amide_nh", "[CX3](=O)[NX3H1][c]", 2),
]

BASE_TEMPLATES = [
    ("guanidine", "[NX3;!$(NC=O);!$(NS=O)]C(=[NX2;!$(N[O,N])])[NX3;!$(NC=O);!$(NS=O)]", 2),
    ("amidine", "[#6,#1]C(=[NX2;!$(N[O,N])])[NX3;!$(NC=O);!$(NS=O)]", 2),
    ("aliph_amine_3", "[NX3;H0;!$(NC=[O,S]);!$(NS=O);!$(Nc);!$(N=C);!$(N#C);!$(N[N+,O]);!$([N+])]", 0),
    ("aliph_amine_2", "[NX3;H1;!$(NC=[O,S]);!$(NS=O);!$(Nc);!$(N=C);!$(N#C);!$(N[N+,O]);!$([N+])]", 0),
    ("aliph_amine_1", "[NX3;H2;!$(NC=[O,S]);!$(NS=O);!$(Nc);!$(N=C);!$(N#C);!$(N[N+,O]);!$([N+])]", 0),
    ("imine", "[#6]=[NX2;!$(N=[O]);!$(N-O)]", 1),
    ("imidazole_n", "[nX2;H0]1[c,n][nH1,nX3][c,n][c,n]1", 0),
    ("arom_het_n", "[nX2;H0]", 0),
    ("aniline", "[NX3;H2,H1,H0;!$(NC=[O,S]);!$(NS=O);!$(N=C);!$([N+])][c]", 0),
    ("hydrazine_ha", "[NX3;H2,H1,H0;!$(NC=[O,S]);!$(NS=O)][NX3,OX2]", 0),
]

_QUAT_PAT = Chem.MolFromSmarts("[$([NX4+;!$([N+][O-])]),$([nX3+;!$([n+][O-])]),$([PX4+;!$([P+][O-])])]")
_ACID_PATS = [(nm, Chem.MolFromSmarts(sm), idx) for nm, sm, idx in ACID_TEMPLATES]
_BASE_PATS = [(nm, Chem.MolFromSmarts(sm), idx) for nm, sm, idx in BASE_TEMPLATES]

_EWG_CARB_PAT = Chem.MolFromSmarts("[CX3]=[OX1]")
_EWG_SULF_PAT = Chem.MolFromSmarts("[SX4](=O)(=O)")
_EWG_NITRO_PAT = Chem.MolFromSmarts("[N+](=O)[O-]")
_EWG_CYANO_PAT = Chem.MolFromSmarts("[CX2]#[NX1]")

_HYB_MAP = {
    Chem.rdchem.HybridizationType.SP: 1.0,
    Chem.rdchem.HybridizationType.SP2: 2.0,
    Chem.rdchem.HybridizationType.SP3: 3.0,
}

_CACHED_PKA_BUNDLE: Optional[dict] = None
_CACHED_PKA_PATH: Optional[str] = None


def _standardize_smiles(smi: str) -> Optional[Tuple[str, str, str]]:
    if not isinstance(smi, str) or not smi.strip():
        return None
    s = smi.strip().split()[0]
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return None
    try:
        mol = _LFC.choose(mol)
        mol = _UNCHARGER.uncharge(mol)
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    if mol.GetNumHeavyAtoms() < 3 or Descriptors.MolWt(mol) > 1200.0:
        return None
    if any(a.GetAtomicNum() not in ALLOWED_ELEMENTS for a in mol.GetAtoms()):
        return None
    can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    ik = Chem.MolToInchiKey(mol)
    if not ik or len(ik) < 14:
        return None
    return can_smi, ik, ik[:14]


def _detect_ionizable_sites(mol: Chem.Mol) -> Dict[str, object]:
    acid_sites = []
    seen_a = set()
    for cls_idx, (cname, pat, match_pos) in enumerate(_ACID_PATS):
        for match in mol.GetSubstructMatches(pat):
            atom_idx = int(match[match_pos])
            if atom_idx not in seen_a:
                seen_a.add(atom_idx)
                acid_sites.append((atom_idx, cls_idx, cname))

    base_sites = []
    seen_b = set()
    for cls_idx, (cname, pat, match_pos) in enumerate(_BASE_PATS):
        for match in mol.GetSubstructMatches(pat):
            atom_idx = int(match[match_pos])
            if atom_idx not in seen_b:
                seen_b.add(atom_idx)
                base_sites.append((atom_idx, cls_idx, cname))

    quat_atoms = [int(m[0]) for m in mol.GetSubstructMatches(_QUAT_PAT)] if _QUAT_PAT is not None else []
    return {"acid_sites": acid_sites, "base_sites": base_sites, "n_quat": len(quat_atoms)}


def _mol_context_cache(mol: Chem.Mol) -> dict:
    try:
        AllChem.ComputeGasteigerCharges(mol)
        q = []
        for a in mol.GetAtoms():
            v = float(a.GetDoubleProp("_GasteigerCharge")) if a.HasProp("_GasteigerCharge") else 0.0
            q.append(v if math.isfinite(v) else 0.0)
        q = np.array(q, dtype=np.float32)
    except Exception:
        q = np.zeros(mol.GetNumAtoms(), dtype=np.float32)

    dmat = Chem.GetDistanceMatrix(mol)
    crippen = rdMolDescriptors._CalcCrippenContribs(mol)
    tpsa_c = rdMolDescriptors._CalcTPSAContribs(mol)

    carb_atoms = {m[0] for m in mol.GetSubstructMatches(_EWG_CARB_PAT)}
    sulf_atoms = {m[0] for m in mol.GetSubstructMatches(_EWG_SULF_PAT)}
    nitro_atoms = {m[0] for m in mol.GetSubstructMatches(_EWG_NITRO_PAT)}
    cyano_atoms = {m[0] for m in mol.GetSubstructMatches(_EWG_CYANO_PAT)}

    nh = max(1.0, float(mol.GetNumHeavyAtoms()))
    mw = float(Descriptors.MolWt(mol))
    clogp = float(Crippen.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = float(Lipinski.NumHDonors(mol))
    hba = float(Lipinski.NumHAcceptors(mol))
    rotb = float(Lipinski.NumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    narom = float(rdMolDescriptors.CalcNumAromaticRings(mol))
    naliph = float(rdMolDescriptors.CalcNumAliphaticRings(mol))
    nhet = float(rdMolDescriptors.CalcNumHeteroatoms(mol))
    n_f = float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 9))
    n_cl = float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 17))
    n_br_i = float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() in (35, 53)))
    n_o = float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 8))
    n_n = float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 7))
    n_s = float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 16))
    n_p = float(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 15))
    mol_desc = np.array(
        [
            mw / 100.0, clogp, float(Crippen.MolMR(mol)) / 50.0, tpsa / 50.0, hbd, hba,
            rotb, fsp3, nh / 20.0, narom, naliph, nhet / nh,
            n_f, n_cl, n_br_i, n_o, n_n, n_s, n_p,
            float(len(carb_atoms)), float(len(sulf_atoms)), float(len(nitro_atoms)), float(len(cyano_atoms)),
            float(np.min(q)) if len(q) else 0.0, float(np.max(q)) if len(q) else 0.0,
            fsp3, float(rdMolDescriptors.CalcNumAmideBonds(mol)),
            float(rdMolDescriptors.CalcNumAromaticHeterocycles(mol)),
            float(rdMolDescriptors.CalcNumAliphaticHeterocycles(mol)),
            float(Lipinski.NHOHCount(mol)), float(Lipinski.NOCount(mol)),
            float(Descriptors.HallKierAlpha(mol)),
        ],
        dtype=np.float32,
    )
    mol_desc = np.nan_to_num(mol_desc, nan=0.0, posinf=0.0, neginf=0.0)

    mol_fp = np.log1p(_MFGEN_MOL.GetCountFingerprintAsNumPy(mol).astype(np.float32))
    maccs = np.zeros(167, dtype=np.float32)
    DataStructs.ConvertToNumpyArray(MACCSkeys.GenMACCSKeys(mol), maccs)

    return {
        "q": q,
        "dmat": dmat,
        "crippen": crippen,
        "tpsa_c": tpsa_c,
        "carb_atoms": carb_atoms,
        "sulf_atoms": sulf_atoms,
        "nitro_atoms": nitro_atoms,
        "cyano_atoms": cyano_atoms,
        "mol_desc": mol_desc,
        "mol_fp": mol_fp,
        "maccs": maccs,
    }


def _featurize_site(
    mol: Chem.Mol,
    site_atom_idx: int,
    cls_idx: int,
    kind: str,
    n_same_sites: int,
    n_other_sites: int,
    ctx: dict,
) -> np.ndarray:
    n_cls = len(_ACID_PATS) if kind == "acid" else len(_BASE_PATS)
    cls_oh = np.zeros(n_cls, dtype=np.float32)
    if 0 <= cls_idx < n_cls:
        cls_oh[cls_idx] = 1.0

    atom = mol.GetAtomWithIdx(site_atom_idx)
    q = ctx["q"]
    dists = ctx["dmat"][site_atom_idx]
    crippen = ctx["crippen"]
    tpsa_c = ctx["tpsa_c"]

    atom_feats = [
        float(atom.GetAtomicNum()),
        _HYB_MAP.get(atom.GetHybridization(), 0.0),
        float(atom.GetDegree()),
        float(atom.GetTotalNumHs()),
        float(atom.GetFormalCharge()),
        1.0 if atom.GetIsAromatic() else 0.0,
        1.0 if atom.IsInRing() else 0.0,
        1.0 if atom.IsInRingSize(3) else 0.0,
        1.0 if atom.IsInRingSize(4) else 0.0,
        1.0 if atom.IsInRingSize(5) else 0.0,
        1.0 if atom.IsInRingSize(6) else 0.0,
        float(q[site_atom_idx]),
        float(crippen[site_atom_idx][0]),
        float(crippen[site_atom_idx][1]),
        float(tpsa_c[site_atom_idx]),
        float(n_same_sites),
        float(n_other_sites),
        float(cls_idx),
    ]

    shell_feats = []
    atoms = list(mol.GetAtoms())
    for d in (1, 2, 3, 4):
        idx_d = [j for j, dist in enumerate(dists) if int(round(dist)) == d]
        if not idx_d:
            shell_feats.extend([0.0] * 14)
            continue
        qd = q[idx_d]
        n_f = sum(1 for j in idx_d if atoms[j].GetAtomicNum() == 9)
        n_hal = sum(1 for j in idx_d if atoms[j].GetAtomicNum() in (17, 35, 53))
        n_o = sum(1 for j in idx_d if atoms[j].GetAtomicNum() == 8)
        n_n = sum(1 for j in idx_d if atoms[j].GetAtomicNum() == 7)
        n_s = sum(1 for j in idx_d if atoms[j].GetAtomicNum() == 16)
        n_arom = sum(1 for j in idx_d if atoms[j].GetIsAromatic())
        n_carb = sum(1 for j in idx_d if j in ctx["carb_atoms"])
        n_sulf = sum(1 for j in idx_d if j in ctx["sulf_atoms"])
        n_nitro = sum(1 for j in idx_d if j in ctx["nitro_atoms"])
        n_cyano = sum(1 for j in idx_d if j in ctx["cyano_atoms"])
        mean_lp = float(np.mean([crippen[j][0] for j in idx_d]))
        shell_feats.extend(
            [
                float(len(idx_d)),
                float(np.mean(qd)),
                float(np.min(qd)),
                float(np.max(qd)),
                float(n_f),
                float(n_hal),
                float(n_o),
                float(n_n),
                float(n_s),
                float(n_arom),
                float(n_carb),
                float(n_sulf),
                float(n_nitro + n_cyano),
                mean_lp,
            ]
        )

    fp_r1 = np.log1p(_MFGEN_R1.GetCountFingerprintAsNumPy(mol, fromAtoms=[site_atom_idx]).astype(np.float32))
    fp_r2 = np.log1p(_MFGEN_R2.GetCountFingerprintAsNumPy(mol, fromAtoms=[site_atom_idx]).astype(np.float32))
    fp_r3 = np.log1p(_MFGEN_R3.GetCountFingerprintAsNumPy(mol, fromAtoms=[site_atom_idx]).astype(np.float32))

    vec = np.concatenate(
        [
            cls_oh,
            np.array(atom_feats + shell_feats, dtype=np.float32),
            ctx["mol_desc"],
            fp_r1,
            fp_r2,
            fp_r3,
            ctx["maccs"],
            ctx["mol_fp"],
        ]
    )
    return np.nan_to_num(vec, nan=0.0, posinf=0.0, neginf=0.0)


def _scale_dense(X_dense: np.ndarray, model_dict: dict) -> np.ndarray:
    if "scaler_mean" in model_dict and "scaler_scale" in model_dict:
        out = np.array(X_dense, dtype=np.float32, copy=True)
        out -= model_dict["scaler_mean"].astype(np.float32)
        out /= model_dict["scaler_scale"].astype(np.float32)
        return out
    return model_dict["dense_scaler"].transform(X_dense)


def _compute_site_kernel_blocks(X_a: np.ndarray, X_b: np.ndarray, n_cls: int, model_dict: dict) -> np.ndarray:
    n_dense = n_cls + 106
    da = np.clip(_scale_dense(X_a[:, :n_dense], model_dict), -6.0, 6.0).astype(np.float32)
    db = np.clip(_scale_dense(X_b[:, :n_dense], model_dict), -6.0, 6.0).astype(np.float32)
    w_d = np.ones(n_dense, dtype=np.float32)
    w_d[:n_cls] = 2.0
    w_d[n_cls : n_cls + 32] = 1.5
    da = da * w_d[None, :]
    db = db * w_d[None, :]

    dist_d = euclidean_distances(da, db, squared=False)
    k_dense = 0.55 * np.exp(-dist_d / 18.0) + 0.45 * np.exp(-(dist_d ** 2) / (2.0 * 18.0 ** 2))

    ra = X_a[:, n_dense : n_dense + 640]
    rb = X_b[:, n_dense : n_dense + 640]
    ra_n = ra / (np.linalg.norm(ra, axis=1, keepdims=True) + 1e-8)
    rb_n = rb / (np.linalg.norm(rb, axis=1, keepdims=True) + 1e-8)
    sim_root = np.clip(ra_n @ rb_n.T, 0.0, 1.0)
    k_root = 0.5 * np.exp(-2.2 * (1.0 - sim_root)) + 0.5 * np.power(sim_root, 2.0)

    ma = X_a[:, n_dense + 640 :]
    mb = X_b[:, n_dense + 640 :]
    ma_n = ma / (np.linalg.norm(ma, axis=1, keepdims=True) + 1e-8)
    mb_n = mb / (np.linalg.norm(mb, axis=1, keepdims=True) + 1e-8)
    sim_mol = np.clip(ma_n @ mb_n.T, 0.0, 1.0)
    k_mol = np.exp(-2.0 * (1.0 - sim_mol))

    return (0.42 * k_dense + 0.43 * k_root + 0.15 * k_mol).astype(np.float64)


def _get_x_tr_dense(model_dict: dict) -> np.ndarray:
    cached = model_dict.get("_X_tr_dense_cache")
    if cached is not None:
        return cached
    if "X_tr_csr_data" in model_dict:
        xs = sp.csr_matrix(
            (model_dict["X_tr_csr_data"], model_dict["X_tr_csr_indices"], model_dict["X_tr_csr_indptr"]),
            shape=tuple(model_dict["X_tr_shape"]),
        )
        dense = xs.toarray().astype(np.float32)
    else:
        dense = model_dict["X_tr_sparse"].toarray().astype(np.float32)
    model_dict["_X_tr_dense_cache"] = dense
    return dense


def _predict_site_ensemble(model_dict: dict, X: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    X = np.asarray(X, dtype=np.float32)
    X_tr_ref = _get_x_tr_dense(model_dict)
    K_te = _compute_site_kernel_blocks(X, X_tr_ref, model_dict["n_cls"], model_dict)
    p_krr = K_te @ model_dict["krr_alpha"] + float(model_dict["y_mean"])
    p_krr = np.clip(p_krr, float(model_dict["y_min"]) - 1.0, float(model_dict["y_max"]) + 1.0)

    Xs = sp.csr_matrix(X)
    if "ridge_coef" in model_dict:
        raw_lin = np.asarray(Xs @ model_dict["ridge_coef"], dtype=np.float64).ravel() + float(model_dict["ridge_intercept"])
    else:
        raw_lin = model_dict["ridge"].predict(Xs)
    p_lin = np.clip(
        raw_lin,
        float(model_dict["y_min"]) - 1.0,
        float(model_dict["y_max"]) + 1.0,
    )
    if model_dict.get("lgb") is not None:
        p_lgb = model_dict["lgb"].predict(Xs)
        pred = 0.55 * p_krr + 0.35 * p_lgb + 0.10 * p_lin
        unc = np.std(np.vstack([p_krr, p_lgb, p_lin]), axis=0)
    else:
        pred = 0.85 * p_krr + 0.15 * p_lin
        unc = np.std(np.vstack([p_krr, p_lin]), axis=0)
    return pred, unc


def _aggregate_macro_pkas(acid_pkas: List[float], base_pkas: List[float], n_quat: int = 0) -> Dict[str, float]:
    if acid_pkas:
        clipped_a = [float(np.clip(x, -2.0, 15.0)) for x in acid_pkas]
        min_a = min(clipped_a)
        pred_pka_acid = float(np.clip(min_a - math.log10(sum(10.0 ** (min_a - x) for x in clipped_a)), -2.0, 14.5))
    else:
        pred_pka_acid = 14.0

    if n_quat > 0:
        pred_pka_base = 14.0
    elif base_pkas:
        clipped_b = [float(np.clip(x, -2.0, 14.5)) for x in base_pkas]
        max_b = max(clipped_b)
        pred_pka_base = float(np.clip(max_b + math.log10(sum(10.0 ** (x - max_b) for x in clipped_b)), -2.0, 14.0))
    else:
        pred_pka_base = 0.0

    return {
        "pred_pka_acid": round(pred_pka_acid, 4),
        "pred_pka_base": round(pred_pka_base, 4),
        "n_quat_sites": int(n_quat),
    }


def predict_micro_pka_packaged(
    smiles: Union[str, List[str]],
    bundle_path: Optional[Union[str, Path]] = None,
) -> Union[Dict[str, float], List[Dict[str, float]]]:
    """Predict site-aware macro acidic/basic pKa using the packaged pure-sklearn micro-pKa bundle."""
    global _CACHED_PKA_BUNDLE, _CACHED_PKA_PATH
    path = Path(bundle_path) if bundle_path is not None else PACKAGED_PKA_BUNDLE
    if not path.exists():
        raise FileNotFoundError(f"Packaged micro-pKa bundle not found at {path}")
    if _CACHED_PKA_BUNDLE is None or _CACHED_PKA_PATH != str(path):
        _CACHED_PKA_BUNDLE = joblib.load(path)
        _CACHED_PKA_PATH = str(path)

    models = _CACHED_PKA_BUNDLE["full_corpus"]
    single = isinstance(smiles, str)
    items = [smiles] if single else list(smiles)

    mol_sites = []
    acid_X, acid_map = [], []
    base_X, base_map = [], []

    for i, smi in enumerate(items):
        std = _standardize_smiles(smi)
        if std is None:
            mol_sites.append({"ok": False, "n_quat": 0})
            continue
        can_smi = std[0]
        mol = Chem.MolFromSmiles(can_smi)
        sites = _detect_ionizable_sites(mol)
        ctx = _mol_context_cache(mol)
        n_a = len(sites["acid_sites"])
        n_b = len(sites["base_sites"])
        mol_sites.append({"ok": True, "n_quat": sites["n_quat"], "acid_pkas": [], "base_pkas": []})
        for atom_idx, cls_idx, _ in sites["acid_sites"]:
            acid_X.append(_featurize_site(mol, atom_idx, cls_idx, "acid", n_a, n_b, ctx))
            acid_map.append(i)
        for atom_idx, cls_idx, _ in sites["base_sites"]:
            base_X.append(_featurize_site(mol, atom_idx, cls_idx, "base", n_b, n_a, ctx))
            base_map.append(i)

    if acid_X:
        pa, _ = _predict_site_ensemble(models["acid"], np.vstack(acid_X))
        for k, mol_i in enumerate(acid_map):
            mol_sites[mol_i]["acid_pkas"].append(float(pa[k]))

    if base_X:
        pb, _ = _predict_site_ensemble(models["base"], np.vstack(base_X))
        for k, mol_i in enumerate(base_map):
            mol_sites[mol_i]["base_pkas"].append(float(pb[k]))

    out = []
    for info in mol_sites:
        if not info["ok"]:
            out.append(_aggregate_macro_pkas([], [], n_quat=0))
        else:
            out.append(_aggregate_macro_pkas(info["acid_pkas"], info["base_pkas"], n_quat=info["n_quat"]))
    return out[0] if single else out
