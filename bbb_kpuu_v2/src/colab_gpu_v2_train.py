#!/usr/bin/env python3
"""Colab T4 GPU v2 Pipeline for bbb-kpuu-efflux-scaffold:
1. Pretrained Zero-Experimental-Label Foundation Models:
   - CheMeleon (MIT Chemprop v2 D-MPNN pretrained purely on deterministic 2D Mordred descriptors)
   - Uni-Mol v1 (512d) & Uni-Mol v2 84M (768d) (self-supervised 3D SE(3) molecular transformers on 209M conformations)
   - MoLFormer-XL (768d), ChemBERTa-77M-MLM (384d), ChemBERTa-zinc (768d) (self-supervised MLM)
2. Strict Double-Excluded (ECFP4 Tanimoto <= 0.40) 21-Task ADME/Efflux/fu_brain/fu_plasma/Permeability
   Multimodal Foundation Network across all 31,134 unique molecules!
3. Fold-Isolated BBB-Transport-Adapted CheMeleon D-MPNN Fine-Tuning (strict Tanimoto <= 0.40 per fold),
   evaluated BOTH Rat-only AND Rat+Mouse Multi-Species!
4. CUDA Multimodal Physics + 3D Uni-Mol + CheMeleon + ADME-Bottleneck Residual Network (Rat-only & Multi-Species).

Zero PII, zero hardcoded local paths, zero B3DB/logBB, strict Tanimoto <= 0.40 isolation.
"""
import json
import math
import os
import subprocess
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F

# Ensure required packages on Colab VM
def ensure_pkg(import_name, pip_spec=None):
    try:
        __import__(import_name)
    except ImportError:
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", pip_spec or import_name], check=True)

ensure_pkg("rdkit", "rdkit")
ensure_pkg("transformers", "transformers")
ensure_pkg("sklearn", "scikit-learn")
ensure_pkg("chemprop", "chemprop>=2.2.0")
# unimol_tools for 3D SE(3) foundation embeddings
try:
    import unimol_tools  # noqa: F401
except ImportError:
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "unimol-tools"], check=False)

from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.preprocessing import RobustScaler, StandardScaler

RDLogger.DisableLog("rdApp.*")

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
WORK = Path("/content/bbb_v2_work")
OUT = Path("/content/bbb_v2_out")
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

t_global = time.time()
print(f"=== COLAB GPU V2 PIPELINE START | device={DEVICE} | torch={torch.__version__} ===", flush=True)
if torch.cuda.is_available():
    p = torch.cuda.get_device_properties(0)
    print(f"GPU: {p.name} | VRAM: {p.total_memory / 1e9:.2f} GB", flush=True)

with tarfile.open("/content/colab_v2_bundle.tar.gz", "r:gz") as tar:
    tar.extractall(WORK)

tiers_df = pd.read_csv(WORK / "kpuu_tiers.csv")
ms_df = pd.read_csv(WORK / "kpuu_multispecies_aligned.csv")
sato_df = pd.read_csv(WORK / "sato2021_multispecies.csv")
alzh_df = pd.read_csv(WORK / "alzh_map_small_molecules.csv")
aux_df = pd.read_csv(WORK / "aux_multitask_v2.csv")
f3d_df = pd.read_csv(WORK / "kpuu_3d.csv")
fxtb_df = pd.read_csv(WORK / "kpuu_xtb.csv")
fxtb74_df = pd.read_csv(WORK / "kpuu_xtb74.csv")
foct_df = pd.read_csv(WORK / "kpuu_xtb_oct_esp.csv")
fsolv_df = pd.read_csv(WORK / "kpuu_xtb_solvato.csv") if (WORK / "kpuu_xtb_solvato.csv").exists() else None
fdock_df = pd.read_csv(WORK / "kpuu_docking.csv") if (WORK / "kpuu_docking.csv").exists() else None

n_kpuu = len(tiers_df)
n_sato = len(sato_df)
n_alzh = len(alzh_df)
n_aux = len(aux_df)
folds = tiers_df["fold"].values.astype(int)

kpuu_smis = tiers_df["canonical_smiles"].tolist()
sato_smis = sato_df["canonical_smiles"].tolist()
alzh_smis = alzh_df["canonical_smiles"].tolist()
aux_smis = aux_df["canonical_smiles"].tolist()

# Slice offsets in combined SMILES list
i_kpuu = (0, n_kpuu)
i_sato = (n_kpuu, n_kpuu + n_sato)
i_alzh = (n_kpuu + n_sato, n_kpuu + n_sato + n_alzh)
i_aux = (n_kpuu + n_sato + n_alzh, n_kpuu + n_sato + n_alzh + n_aux)
all_smis = kpuu_smis + sato_smis + alzh_smis + aux_smis
target_smis = kpuu_smis + sato_smis + alzh_smis

print(f"Loaded counts: kpuu={n_kpuu}, sato={n_sato}, alzh={n_alzh}, aux_v2={n_aux} (total={len(all_smis)})", flush=True)


def calc_metrics(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    return {
        "n": int(len(y_true)),
        "r2": round(float(r2_score(y_true, y_pred)), 4),
        "rmse": round(float(math.sqrt(mean_squared_error(y_true, y_pred))), 4),
        "mae": round(float(mean_absolute_error(y_true, y_pred)), 4),
        "pearson_r": round(float(pearsonr(y_true, y_pred)[0]), 4) if np.std(y_pred) > 1e-12 else 0.0,
        "spearman_rho": round(float(spearmanr(y_true, y_pred)[0]), 4) if np.std(y_pred) > 1e-12 else 0.0,
    }


def sanitize(arr):
    return np.nan_to_num(np.asarray(arr, dtype=np.float32), nan=0.0, posinf=0.0, neginf=0.0)


# ==============================================================================
# PART 1: FAST 2D PHYSICOCHEMICAL BASELINE FEATURES FOR ALL 32,357 MOLECULES
# ==============================================================================
def quick_rdkit_2d(smiles_list):
    rows = []
    for smi in smiles_list:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            rows.append([0.0] * 30)
            continue
        mw = float(Descriptors.MolWt(m))
        clogp = float(Crippen.MolLogP(m))
        tpsa = float(rdMolDescriptors.CalcTPSA(m))
        hbd = float(Lipinski.NumHDonors(m))
        hba = float(Lipinski.NumHAcceptors(m))
        nh = max(1.0, float(m.GetNumHeavyAtoms()))
        rows.append([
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
            float(Descriptors.Chi0v(m)), float(Descriptors.Chi1v(m)),
            float(Descriptors.Kappa1(m)), float(Descriptors.Kappa2(m)),
            float(Descriptors.Kappa3(m)), float(QED.qed(m)),
            tpsa / max(1.0, mw), clogp - tpsa / 50.0,
        ])
    return sanitize(np.array(rows, dtype=np.float32))

print("\n[Part 1] Computing 30 fast 2D RDKit descriptors across all 32,357 molecules...", flush=True)
t0 = time.time()
X2d_all = quick_rdkit_2d(all_smis)
print(f"  Done quick 2D RDKit: shape={X2d_all.shape} in {time.time()-t0:.1f}s", flush=True)


# ==============================================================================
# PART 2: PRETRAINED ZERO-LABEL FOUNDATION REPRESENTATIONS
#   2A: CheMeleon (MIT Chemprop v2 D-MPNN pretrained on deterministic Mordred descriptors)
#   2B: Self-Supervised Transformers (MoLFormer-XL, ChemBERTa-77M-MLM, ChemBERTa-zinc)
#   2C: Self-Supervised 3D SE(3) Transformers (Uni-Mol v1 & Uni-Mol v2 84M)
# ==============================================================================
foundation_status = {}
emb_all_blocks = []

# --- 2A: CheMeleon (2048d pretrained D-MPNN) ---
chemeleon_ckpt_path = Path("/content/chemeleon_mp.pt")
chemeleon_ok = False
chemeleon_hp = None
chemeleon_sd = None
try:
    t0 = time.time()
    print("\n[Part 2A] Loading CheMeleon (MIT Chemprop v2 Mordred-pretrained D-MPNN)...", flush=True)
    if not chemeleon_ckpt_path.exists():
        urllib.request.urlretrieve("https://zenodo.org/records/15460715/files/chemeleon_mp.pt", chemeleon_ckpt_path)
    from chemprop import featurizers as cp_feat
    from chemprop import nn as cp_nn
    from chemprop.data import BatchMolGraph

    ckpt = torch.load(chemeleon_ckpt_path, map_location="cpu", weights_only=True)
    chemeleon_hp = ckpt["hyper_parameters"]
    chemeleon_sd = ckpt["state_dict"]
    mp_enc = cp_nn.BondMessagePassing(**chemeleon_hp)
    mp_enc.load_state_dict(chemeleon_sd)
    agg = cp_nn.MeanAggregation()
    mp_enc = mp_enc.to(DEVICE).eval()
    featurizer = cp_feat.SimpleMoleculeMolGraphFeaturizer()

    print(f"  Featurizing {len(all_smis)} molecular graphs for CheMeleon...", flush=True)
    mgraphs = []
    for smi in all_smis:
        m = Chem.MolFromSmiles(smi)
        mgraphs.append(featurizer(m))

    embs_cm = []
    bs_cm = 512
    with torch.no_grad():
        for i in range(0, len(mgraphs), bs_cm):
            bmg = BatchMolGraph(mgraphs[i : i + bs_cm])
            bmg.to(device=DEVICE)
            h_atoms = mp_enc(bmg)
            h_mol = agg(h_atoms, bmg.batch)
            embs_cm.append(h_mol.float().cpu().numpy())
    E_cm_all = sanitize(np.vstack(embs_cm))
    np.save(OUT / "kpuu_chemeleon.npy", E_cm_all[i_kpuu[0]:i_kpuu[1]])
    np.save(OUT / "sato_chemeleon.npy", E_cm_all[i_sato[0]:i_sato[1]])
    np.save(OUT / "alzh_chemeleon.npy", E_cm_all[i_alzh[0]:i_alzh[1]])
    emb_all_blocks.append(E_cm_all)
    chemeleon_ok = True
    foundation_status["chemeleon"] = {"ok": True, "dim": int(E_cm_all.shape[1]), "sec": round(time.time() - t0, 1)}
    print(f"  Extracted CheMeleon: shape={E_cm_all.shape}, std={E_cm_all.std():.4f} in {time.time()-t0:.1f}s", flush=True)
    # Keep kpuu & aux mgraphs separated for Part 4 fine-tuning; free GPU cache
    kpuu_mgraphs = mgraphs[i_kpuu[0]:i_kpuu[1]]
    sato_mgraphs = mgraphs[i_sato[0]:i_sato[1]]
    aux_mgraphs = mgraphs[i_aux[0]:i_aux[1]]
    del mgraphs, mp_enc
    torch.cuda.empty_cache()
except Exception as e:
    print(f"  WARN CheMeleon failed: {e}", flush=True)
    foundation_status["chemeleon"] = {"ok": False, "err": str(e)[:200]}

# --- 2B: Self-Supervised Transformers (MoLFormer-XL, ChemBERTa-77M-MLM, ChemBERTa-zinc) ---
def extract_hf_embeddings(model_name: str, smiles_list: list, batch_size: int = 256, max_len: int = 202, trust_remote: bool = False):
    from transformers import AutoModel, AutoTokenizer
    t0 = time.time()
    print(f"  Extracting {model_name} (FP32) on {len(smiles_list)} molecules...", flush=True)
    tok = AutoTokenizer.from_pretrained(model_name, trust_remote_code=trust_remote)
    mod = AutoModel.from_pretrained(model_name, trust_remote_code=trust_remote, deterministic_eval=True) if trust_remote else AutoModel.from_pretrained(model_name)
    mod = mod.to(DEVICE).float().eval()
    embs = []
    with torch.no_grad():
        for i in range(0, len(smiles_list), batch_size):
            batch = smiles_list[i : i + batch_size]
            enc = tok(batch, padding=True, truncation=True, max_length=max_len, return_tensors="pt").to(DEVICE)
            out = mod(**enc)
            hs = out.last_hidden_state.float()
            mask = enc["attention_mask"].unsqueeze(-1).float()
            pooled = (hs * mask).sum(dim=1) / mask.sum(dim=1).clamp(min=1e-6)
            embs.append(pooled.cpu().numpy())
    arr = sanitize(np.vstack(embs))
    del mod, tok
    torch.cuda.empty_cache()
    print(f"    Done {model_name}: shape={arr.shape}, std={arr.std():.4f} in {time.time()-t0:.1f}s", flush=True)
    return arr

print("\n[Part 2B] Extracting self-supervised SMILES transformer embeddings...", flush=True)
for tag, mname, trust in [
    ("chemberta_mlm", "DeepChem/ChemBERTa-77M-MLM", False),
    ("chemberta_zinc", "seyonec/ChemBERTa-zinc-base-v1", False),
    ("molformer_xl", "ibm/MoLFormer-XL-both-10pct", True),
]:
    try:
        t0 = time.time()
        arr = extract_hf_embeddings(mname, all_smis, batch_size=256, max_len=202, trust_remote=trust)
        np.save(OUT / f"kpuu_{tag}.npy", arr[i_kpuu[0]:i_kpuu[1]])
        np.save(OUT / f"sato_{tag}.npy", arr[i_sato[0]:i_sato[1]])
        np.save(OUT / f"alzh_{tag}.npy", arr[i_alzh[0]:i_alzh[1]])
        emb_all_blocks.append(arr)
        foundation_status[tag] = {"ok": True, "dim": int(arr.shape[1]), "sec": round(time.time() - t0, 1)}
    except Exception as e:
        print(f"  WARN {mname} failed: {e}", flush=True)
        foundation_status[tag] = {"ok": False, "err": str(e)[:200]}

# --- 2C: Self-Supervised 3D SE(3) Molecular Foundation Models (Uni-Mol v1 & Uni-Mol v2 84M) ---
print("\n[Part 2C] Extracting 3D SE(3) Uni-Mol representations on target/Sato/Alzh molecules...", flush=True)
E_unimol_kpuu_list = []
E_unimol_sato_list = []
E_unimol_alzh_list = []
try:
    from unimol_tools import UniMolRepr
    for tag, mname, msize in [
        ("unimolv1", "unimolv1", None),
        ("unimolv2_84m", "unimolv2", "84m"),
    ]:
        try:
            t0 = time.time()
            kwargs = dict(data_type="molecule", remove_hs=False, model_name=mname, use_cuda=torch.cuda.is_available())
            if msize is not None:
                kwargs["model_size"] = msize
            clf = UniMolRepr(**kwargs)
            rep = clf.get_repr(target_smis, return_atomic_reprs=False)
            raw_cls = rep["cls_repr"] if isinstance(rep, dict) else rep
            arr_u = sanitize(np.array(raw_cls, dtype=np.float32))
            ek = arr_u[i_kpuu[0]:i_kpuu[1]]
            es = arr_u[i_sato[0]:i_sato[1]]
            ea = arr_u[i_alzh[0]:i_alzh[1]]
            np.save(OUT / f"kpuu_{tag}.npy", ek)
            np.save(OUT / f"sato_{tag}.npy", es)
            np.save(OUT / f"alzh_{tag}.npy", ea)
            E_unimol_kpuu_list.append(ek)
            E_unimol_sato_list.append(es)
            E_unimol_alzh_list.append(ea)
            foundation_status[tag] = {"ok": True, "dim": int(ek.shape[1]), "sec": round(time.time() - t0, 1)}
            print(f"  Extracted {tag}: shape={arr_u.shape}, std={arr_u.std():.4f} in {time.time()-t0:.1f}s", flush=True)
            del clf
            torch.cuda.empty_cache()
        except Exception as e:
            print(f"  WARN {tag} failed: {e}", flush=True)
            foundation_status[tag] = {"ok": False, "err": str(e)[:200]}
except Exception as e:
    print(f"  WARN unimol_tools unavailable: {e}", flush=True)
    foundation_status["unimol_tools"] = {"ok": False, "err": str(e)[:200]}


# Assemble full multimodal foundation matrix for ALL 32,357 molecules
X_found_all = np.hstack(emb_all_blocks + [X2d_all]).astype(np.float32)
X_found_kpuu = X_found_all[i_kpuu[0]:i_kpuu[1]]
X_found_sato = X_found_all[i_sato[0]:i_sato[1]]
X_found_alzh = X_found_all[i_alzh[0]:i_alzh[1]]
X_found_aux = X_found_all[i_aux[0]:i_aux[1]]
print(f"\nCombined Multimodal Foundation+2D Matrix: dim={X_found_all.shape[1]}", flush=True)


# ==============================================================================
# PART 3: STRICT DOUBLE-EXCLUDED (ECFP4 TANIMOTO <= 0.40) 21-TASK ADME/EFFLUX/fu_brain NETWORK
# ==============================================================================
MT_TASKS = [
    ("t_unified_mdr1_er", "reg", 2.2),
    ("t_unified_mdr1_er_bin", "clf", 1.8),
    ("t_chembl_mdr1_er", "reg", 1.8),
    ("t_biogen_mdr1_er", "reg", 2.0),
    ("t_chembl_bcrp_er", "reg", 2.0),
    ("t_exprx_caco2_er", "reg", 2.0),
    ("t_exprx_caco2_er_bin", "clf", 1.6),
    ("t_exprx_caco2_papp", "reg", 2.0),
    ("t_asap_mdr1_mdck", "reg", 1.8),
    ("t_tdc_pgp", "clf", 1.2),
    ("t_tdc_caco2", "reg", 1.8),
    ("t_tdc_pampa", "clf", 1.4),
    ("t_tdc_freesolv", "reg", 1.8),
    ("t_exprx_log_fu_brain", "reg", 2.0),
    ("t_log_fu_plasma", "reg", 1.4),
    ("t_exprx_log_fub_over_fup", "reg", 1.8),
    ("t_unified_logd", "reg", 1.3),
    ("t_exprx_ksol", "reg", 1.0),
    ("t_iupac_pka_acid", "reg", 1.3),
    ("t_iupac_pka_base", "reg", 1.3),
    ("t_hlm_clint", "reg", 0.8),
]
n_mt = len(MT_TASKS)
task_names = [t[0] for t in MT_TASKS]
is_clf = np.array([t[1] == "clf" for t in MT_TASKS], dtype=bool)
task_weights_t = torch.tensor([t[2] for t in MT_TASKS], dtype=torch.float32, device=DEVICE)

Y_aux_all = np.column_stack([aux_df[c].values for c in task_names]).astype(np.float32)
M_aux_all = (~np.isnan(Y_aux_all)).astype(np.float32)
keep_masks = {f: aux_df[f"keep_f{f}"].values.astype(bool) for f in range(5)}
fold_idxs = {f: np.where(folds == f)[0] for f in range(5)}


class MultiTaskResADMENet(nn.Module):
    def __init__(self, in_dim, hid=512, bottle=128, out_dim=21, dropout=0.30):
        super().__init__()
        self.in_proj = nn.Sequential(nn.Linear(in_dim, hid), nn.LayerNorm(hid), nn.SiLU(), nn.Dropout(dropout))
        self.block1 = nn.Sequential(
            nn.Linear(hid, hid), nn.LayerNorm(hid), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hid, hid), nn.LayerNorm(hid),
        )
        self.to_bottle = nn.Sequential(nn.Linear(hid, bottle), nn.LayerNorm(bottle), nn.SiLU())
        self.head = nn.Linear(bottle, out_dim)

    def forward(self, x):
        h = self.in_proj(x)
        h = F.silu(h + self.block1(h))
        z = self.to_bottle(h)
        return self.head(z), z


def train_mt_adme_net(X_tr, Y_tr, M_tr, X_q_list, seed=42, epochs=32):
    torch.manual_seed(seed)
    np.random.seed(seed)
    sc = StandardScaler()
    X_tr_s = np.clip(sanitize(sc.fit_transform(X_tr)), -6.0, 6.0)
    X_qs_s = [np.clip(sanitize(sc.transform(Xq)), -6.0, 6.0) for Xq in X_q_list]

    y_means = np.zeros(n_mt, dtype=np.float32)
    y_stds = np.ones(n_mt, dtype=np.float32)
    Y_norm = Y_tr.copy()
    for j in range(n_mt):
        v = M_tr[:, j] > 0.5
        if not is_clf[j] and v.sum() > 5:
            y_means[j] = float(Y_tr[v, j].mean())
            y_stds[j] = float(max(1e-3, Y_tr[v, j].std()))
            Y_norm[v, j] = (Y_tr[v, j] - y_means[j]) / y_stds[j]
    Y_norm = np.nan_to_num(Y_norm, nan=0.0)

    Xt = torch.tensor(X_tr_s, device=DEVICE)
    Yt = torch.tensor(Y_norm, device=DEVICE)
    Mt = torch.tensor(M_tr, device=DEVICE)
    reg_idx = [j for j in range(n_mt) if not is_clf[j]]
    clf_idx = [j for j in range(n_mt) if is_clf[j]]

    model = MultiTaskResADMENet(X_tr_s.shape[1], hid=512, bottle=128, out_dim=n_mt, dropout=0.30).to(DEVICE)
    opt = torch.optim.AdamW(model.parameters(), lr=1.2e-3, weight_decay=2.5e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    bs = 1024
    n_tr = len(Xt)
    reg_t = torch.tensor(reg_idx, dtype=torch.long, device=DEVICE)
    clf_t = torch.tensor(clf_idx, dtype=torch.long, device=DEVICE)
    w_reg = task_weights_t[reg_t]
    w_clf = task_weights_t[clf_t]

    model.train()
    for ep in range(epochs):
        perm = torch.randperm(n_tr, device=DEVICE)
        for i in range(0, n_tr, bs):
            idx = perm[i : i + bs]
            pred, _ = model(Xt[idx])
            mb = Mt[idx]
            yb = Yt[idx]
            # Fully vectorized multi-task masked loss (8x faster than Python loop!)
            m_r = mb[:, reg_t]
            l_r = F.smooth_l1_loss(pred[:, reg_t], yb[:, reg_t], reduction="none") * m_r
            cnt_r = m_r.sum(dim=0).clamp(min=1.0)
            has_r = (m_r.sum(dim=0) > 0).float()
            loss_r = ((l_r.sum(dim=0) / cnt_r) * w_reg * has_r).sum()

            m_c = mb[:, clf_t]
            l_c = F.binary_cross_entropy_with_logits(pred[:, clf_t], yb[:, clf_t], reduction="none") * m_c
            cnt_c = m_c.sum(dim=0).clamp(min=1.0)
            has_c = (m_c.sum(dim=0) > 0).float()
            loss_c = ((l_c.sum(dim=0) / cnt_c) * w_clf * has_c).sum()

            loss = loss_r + loss_c
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
            opt.step()
        sched.step()

    model.eval()
    outs_p, outs_z = [], []
    with torch.no_grad():
        for Xqs in X_qs_s:
            pq, zq = model(torch.tensor(Xqs, device=DEVICE))
            pnp = pq.cpu().numpy()
            znp = zq.cpu().numpy()
            for j in range(n_mt):
                if is_clf[j]:
                    pnp[:, j] = 1.0 / (1.0 + np.exp(-np.clip(pnp[:, j], -20.0, 20.0)))
                else:
                    pnp[:, j] = pnp[:, j] * y_stds[j] + y_means[j]
            outs_p.append(pnp)
            outs_z.append(znp)
    return outs_p, outs_z


print("\n[Part 3] Training Strict Double-Excluded 21-Task ADME/Efflux/fu_brain Foundation Network (5 folds)...", flush=True)
t_mt = time.time()
gpu_aux_preds_by_fold = {}
gpu_aux_bottle_by_fold = {}
sato_aux_preds_by_fold = {}
sato_bottle_by_fold = {}
alzh_aux_preds_accum = np.zeros((n_alzh, n_mt), dtype=np.float32)
alzh_bottle_accum = np.zeros((n_alzh, 128), dtype=np.float32)

for f in range(5):
    preds_f = np.zeros((n_kpuu, n_mt), dtype=np.float32)
    bottle_f = np.zeros((n_kpuu, 128), dtype=np.float32)
    km_f = keep_masks[f]
    te = fold_idxs[f]

    # Outer Test_f + Sato + Alzh: 3-seed ensemble trained strictly on keep_masks[f] (max Tanimoto <= 0.40 to Test_f!)
    sp_te, sz_te = [], []
    sp_sa, sz_sa = [], []
    sp_al, sz_al = [], []
    for sd in (42, 142, 242):
        ps, zs = train_mt_adme_net(
            X_found_aux[km_f], Y_aux_all[km_f], M_aux_all[km_f],
            [X_found_kpuu[te], X_found_sato, X_found_alzh],
            seed=sd + f, epochs=32,
        )
        sp_te.append(ps[0]); sz_te.append(zs[0])
        sp_sa.append(ps[1]); sz_sa.append(zs[1])
        sp_al.append(ps[2]); sz_al.append(zs[2])

    preds_f[te] = np.mean(sp_te, axis=0)
    bottle_f[te] = np.mean(sz_te, axis=0)
    sato_aux_preds_by_fold[f] = np.mean(sp_sa, axis=0)
    sato_bottle_by_fold[f] = np.mean(sz_sa, axis=0)
    alzh_aux_preds_accum += np.mean(sp_al, axis=0) / 5.0
    alzh_bottle_accum += np.mean(sz_al, axis=0) / 5.0

    # Inner Train sub-folds g != f: STRICT DOUBLE-EXCLUDED keep_masks[f] & keep_masks[g] (2-seed ensemble!)
    for g in range(5):
        if g == f:
            continue
        km_fg = km_f & keep_masks[g]
        gi = fold_idxs[g]
        p1, z1 = train_mt_adme_net(X_found_aux[km_fg], Y_aux_all[km_fg], M_aux_all[km_fg], [X_found_kpuu[gi]], seed=300 + 10 * f + g, epochs=30)
        p2, z2 = train_mt_adme_net(X_found_aux[km_fg], Y_aux_all[km_fg], M_aux_all[km_fg], [X_found_kpuu[gi]], seed=400 + 10 * f + g, epochs=30)
        preds_f[gi] = 0.5 * (p1[0] + p2[0])
        bottle_f[gi] = 0.5 * (z1[0] + z2[0])

    gpu_aux_preds_by_fold[f] = preds_f
    gpu_aux_bottle_by_fold[f] = bottle_f

    df_gp = pd.DataFrame(preds_f, columns=[f"gpu2_{c}" for c in task_names])
    df_gp.insert(0, "ik14", tiers_df["ik14"].values)
    df_gp.to_csv(OUT / f"gpu_v2_aux_fold_{f}.csv", index=False)
    np.save(OUT / f"gpu_v2_bottle_fold_{f}.npy", bottle_f)

    df_sa = pd.DataFrame(sato_aux_preds_by_fold[f], columns=[f"gpu2_{c}" for c in task_names])
    df_sa.insert(0, "ik14", sato_df["ik14"].values)
    df_sa.to_csv(OUT / f"sato_gpu_v2_aux_fold_{f}.csv", index=False)
    np.save(OUT / f"sato_gpu_v2_bottle_fold_{f}.npy", sato_bottle_by_fold[f])
    print(f"  Fold {f} double-excluded 21-task ADME done ({time.time()-t_mt:.1f}s)", flush=True)

df_al = pd.DataFrame(alzh_aux_preds_accum, columns=[f"gpu2_{c}" for c in task_names])
df_al.insert(0, "ik14", alzh_df["ik14"].values)
df_al.to_csv(OUT / "alzh_gpu_v2_aux_avg.csv", index=False)
np.save(OUT / "alzh_gpu_v2_bottle_avg.npy", alzh_bottle_accum)

# Diagnostic strict OOF correlation of every predicted ADME/Efflux/fu_brain task vs WT Rat log10(Kp,uu)!
y_rat = tiers_df["y_wt_rat"].values
v_rat = ~np.isnan(y_rat)
oof_gp = np.zeros((n_kpuu, n_mt), dtype=np.float32)
for f in range(5):
    oof_gp[fold_idxs[f]] = gpu_aux_preds_by_fold[f][fold_idxs[f]]
aux_oof_corrs = {}
print(f"\n21-Task GPU ADME Foundation Strict-OOF Correlations vs WT Rat log10(Kp,uu) (N={int(v_rat.sum())}):", flush=True)
for j, cname in enumerate(task_names):
    r = float(np.corrcoef(oof_gp[v_rat, j], y_rat[v_rat])[0, 1])
    aux_oof_corrs[cname] = round(r, 4)
    print(f"  gpu2_{cname:26s}: r={r:+.4f}", flush=True)


# ==============================================================================
# PART 4: FOLD-ISOLATED BBB-TRANSPORT-ADAPTED CHEMELEON END-TO-END FINE-TUNING!
#   Stage 4A: Adapt pretrained CheMeleon BondMessagePassing on keep_f{f} 21-task ADME (8 epochs)
#   Stage 4B: Fine-tune end-to-end on Kp,uu (BOTH Rat-only AND Rat+Mouse Multi-Species) + physical fusion!
# ==============================================================================
phys_parts = [
    f3d_df.drop(columns=["ik14"]).values,
    fxtb_df.drop(columns=["ik14", "xtb_ok"], errors="ignore").values,
    fxtb74_df.drop(columns=["ik14"]).values,
    foct_df.drop(columns=["ik14", "xtb_v2_ok"], errors="ignore").values,
]
if fsolv_df is not None:
    phys_parts.append(fsolv_df.drop(columns=["ik14"]).values)
if fdock_df is not None:
    phys_parts.append(fdock_df.drop(columns=["ik14", "vina_ok"], errors="ignore").values)
phys_base = sanitize(np.hstack(phys_parts))
E_uni_kpuu = np.hstack(E_unimol_kpuu_list) if E_unimol_kpuu_list else np.zeros((n_kpuu, 1), dtype=np.float32)

y_mouse = ms_df["y_wt_mouse"].values
v_mouse = ~np.isnan(y_mouse)

gpu_model_oofs = {}
gpu_model_metrics = {}

if chemeleon_ok:
    print("\n[Part 4] Fold-Isolated BBB-Transport-Adapted CheMeleon D-MPNN End-to-End Fine-Tuning...", flush=True)
    from chemprop import nn as cp_nn
    from chemprop.data import BatchMolGraph

    class AdaptedCheMeleonMultiTask(nn.Module):
        def __init__(self, mp_hp, mp_sd, extra_dim=0, out_dim=2, dropout=0.25):
            super().__init__()
            self.mp = cp_nn.BondMessagePassing(**mp_hp)
            self.mp.load_state_dict(mp_sd)
            self.agg = cp_nn.MeanAggregation()
            mp_dim = self.mp.output_dim
            self.mp_proj = nn.Sequential(nn.Linear(mp_dim, 256), nn.LayerNorm(256), nn.SiLU(), nn.Dropout(dropout))
            self.extra_dim = extra_dim
            if extra_dim > 0:
                self.ex_net = nn.Sequential(
                    nn.Linear(extra_dim, 256), nn.LayerNorm(256), nn.SiLU(), nn.Dropout(dropout),
                    nn.Linear(256, 128), nn.LayerNorm(128), nn.SiLU(),
                )
                in_h = 256 + 128
            else:
                in_h = 256
            self.head = nn.Sequential(
                nn.Linear(in_h, 128), nn.LayerNorm(128), nn.SiLU(), nn.Dropout(dropout),
                nn.Linear(128, out_dim),
            )

        def forward(self, bmg, extra=None):
            h = self.agg(self.mp(bmg), bmg.batch)
            z = self.mp_proj(h)
            if self.extra_dim > 0 and extra is not None:
                z = torch.cat([z, self.ex_net(extra)], dim=-1)
            return self.head(z), h

    oof_cm_rat = np.full(n_kpuu, np.nan, dtype=np.float64)
    oof_cm_ms = np.full(n_kpuu, np.nan, dtype=np.float64)
    oof_cm_pure_graph = np.full(n_kpuu, np.nan, dtype=np.float64)

    # Focus CheMeleon graph adaptation on core BBB efflux/permeability/brain-binding/solvation aux subset (~14k molecules -> 3x faster & sharper!)
    core_transport_cols = [
        "t_unified_mdr1_er", "t_chembl_bcrp_er", "t_exprx_caco2_er", "t_exprx_caco2_papp",
        "t_asap_mdr1_mdck", "t_tdc_caco2", "t_tdc_pampa", "t_tdc_freesolv",
        "t_exprx_log_fu_brain", "t_exprx_log_fub_over_fup",
    ]
    core_idx_cols = [task_names.index(c) for c in core_transport_cols]
    has_core_transport = M_aux_all[:, core_idx_cols].sum(axis=1) > 0.5

    for f in range(5):
        t_f = time.time()
        km = np.where(keep_masks[f] & has_core_transport)[0]
        print(f"  [Fold {f}] Pre-adapting CheMeleon MP on {len(km)} core BBB transport aux molecules (4 epochs)...", flush=True)
        # --- Stage 4A: Pre-adapt CheMeleon MP on strictly keep_f{f} core BBB transport aux (4 epochs, vectorized) ---
        torch.manual_seed(42 + f)
        np.random.seed(42 + f)
        adme_mp = cp_nn.BondMessagePassing(**chemeleon_hp).to(DEVICE)
        adme_mp.load_state_dict(chemeleon_sd)
        adme_agg = cp_nn.MeanAggregation()
        adme_head = nn.Sequential(
            nn.Linear(adme_mp.output_dim, 256), nn.LayerNorm(256), nn.SiLU(), nn.Dropout(0.20),
            nn.Linear(256, n_mt),
        ).to(DEVICE)

        Y_tr_a = Y_aux_all[km]
        M_tr_a = M_aux_all[km]
        Y_norm_a = Y_tr_a.copy()
        for j in range(n_mt):
            vj = M_tr_a[:, j] > 0.5
            if not is_clf[j] and vj.sum() > 5:
                Y_norm_a[vj, j] = (Y_tr_a[vj, j] - Y_tr_a[vj, j].mean()) / max(1e-3, Y_tr_a[vj, j].std())
        Y_norm_a = np.nan_to_num(Y_norm_a, nan=0.0)
        reg_t = torch.tensor([j for j in range(n_mt) if not is_clf[j]], dtype=torch.long, device=DEVICE)
        clf_t = torch.tensor([j for j in range(n_mt) if is_clf[j]], dtype=torch.long, device=DEVICE)
        w_reg = task_weights_t[reg_t]
        w_clf = task_weights_t[clf_t]

        opt_a = torch.optim.AdamW([
            {"params": adme_mp.parameters(), "lr": 1.5e-4},
            {"params": adme_head.parameters(), "lr": 1.0e-3},
        ], weight_decay=2e-2)
        sched_a = torch.optim.lr_scheduler.CosineAnnealingLR(opt_a, T_max=4)
        adme_mp.train(); adme_head.train()
        for ep in range(4):
            perm = np.random.permutation(len(km))
            for i in range(0, len(perm), 384):
                li = perm[i : i + 384]
                bmg = BatchMolGraph([aux_mgraphs[km[idx]] for idx in li])
                bmg.to(device=DEVICE)
                pred = adme_head(adme_agg(adme_mp(bmg), bmg.batch))
                yb = torch.tensor(Y_norm_a[li], device=DEVICE)
                mb = torch.tensor(M_tr_a[li], device=DEVICE)
                m_r = mb[:, reg_t]
                loss_r = (((F.smooth_l1_loss(pred[:, reg_t], yb[:, reg_t], reduction="none") * m_r).sum(dim=0) / m_r.sum(dim=0).clamp(min=1.0)) * w_reg * (m_r.sum(dim=0) > 0).float()).sum()
                m_c = mb[:, clf_t]
                loss_c = (((F.binary_cross_entropy_with_logits(pred[:, clf_t], yb[:, clf_t], reduction="none") * m_c).sum(dim=0) / m_c.sum(dim=0).clamp(min=1.0)) * w_clf * (m_c.sum(dim=0) > 0).float()).sum()
                loss = loss_r + loss_c
                opt_a.zero_grad(); loss.backward()
                torch.nn.utils.clip_grad_norm_(list(adme_mp.parameters()) + list(adme_head.parameters()), 2.0)
                opt_a.step()
            sched_a.step()
            print(f"    Fold {f} Stage 4A ep {ep+1}/4 ({time.time()-t_f:.1f}s)", flush=True)

        adapted_sd = {k: v.detach().cpu().clone() for k, v in adme_mp.state_dict().items()}
        # Extract & save fold-isolated ADME-adapted CheMeleon embeddings for kpuu & sato!
        adme_mp.eval()
        with torch.no_grad():
            bmg_k = BatchMolGraph(kpuu_mgraphs); bmg_k.to(device=DEVICE)
            emb_k = adme_agg(adme_mp(bmg_k), bmg_k.batch).float().cpu().numpy()
            bmg_s = BatchMolGraph(sato_mgraphs); bmg_s.to(device=DEVICE)
            emb_s = adme_agg(adme_mp(bmg_s), bmg_s.batch).float().cpu().numpy()
        np.save(OUT / f"kpuu_chemeleon_adme_f{f}.npy", sanitize(emb_k))
        np.save(OUT / f"sato_chemeleon_adme_f{f}.npy", sanitize(emb_s))
        del adme_mp, adme_head
        torch.cuda.empty_cache()

        # --- Stage 4B: End-to-End Fine-Tuning on Kp,uu (strictly fold != f) ---
        te_rat = np.where((folds == f) & v_rat)[0]
        tr_rat = np.where((folds != f) & v_rat)[0]
        tr_union = np.where((folds != f) & (v_rat | v_mouse))[0]

        X_ex = np.hstack([phys_base, gpu_aux_preds_by_fold[f], gpu_aux_bottle_by_fold[f], E_uni_kpuu])
        sc_ex = RobustScaler()
        X_ex_tr_r = np.clip(sanitize(sc_ex.fit_transform(X_ex[tr_rat])), -6.0, 6.0)
        X_ex_te_r = np.clip(sanitize(sc_ex.transform(X_ex[te_rat])), -6.0, 6.0)

        sc_ex_u = RobustScaler()
        X_ex_tr_u = np.clip(sanitize(sc_ex_u.fit_transform(X_ex[tr_union])), -6.0, 6.0)
        X_ex_te_u = np.clip(sanitize(sc_ex_u.transform(X_ex[te_rat])), -6.0, 6.0)

        ym_r, ys_r = float(y_rat[tr_rat].mean()), float(y_rat[tr_rat].std())
        ym_m = float(y_mouse[folds != f][~np.isnan(y_mouse[folds != f])].mean())
        ys_m = float(max(0.2, y_mouse[folds != f][~np.isnan(y_mouse[folds != f])].std()))

        bmg_te = BatchMolGraph([kpuu_mgraphs[i] for i in te_rat]); bmg_te.to(device=DEVICE)
        ex_te_r_t = torch.tensor(X_ex_te_r, device=DEVICE)
        ex_te_u_t = torch.tensor(X_ex_te_u, device=DEVICE)

        # (i) Pure ADME-Adapted CheMeleon Graph Only (no tabular fusion) - 2 seeds
        preds_pg = []
        for sd in (42, 142):
            torch.manual_seed(sd + f); np.random.seed(sd + f)
            mod = AdaptedCheMeleonMultiTask(chemeleon_hp, adapted_sd, extra_dim=0, out_dim=1, dropout=0.25).to(DEVICE)
            opt = torch.optim.AdamW([
                {"params": mod.mp.parameters(), "lr": 1.2e-4},
                {"params": list(mod.mp_proj.parameters()) + list(mod.head.parameters()), "lr": 1.0e-3},
            ], weight_decay=3e-2)
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=28)
            mod.train()
            for ep in range(28):
                perm = np.random.permutation(len(tr_rat))
                for i in range(0, len(perm), 48):
                    bi = tr_rat[perm[i : i + 48]]
                    bt = BatchMolGraph([kpuu_mgraphs[idx] for idx in bi]); bt.to(device=DEVICE)
                    yt = torch.tensor((y_rat[bi] - ym_r) / ys_r, dtype=torch.float32, device=DEVICE).unsqueeze(-1)
                    p, _ = mod(bt)
                    loss = F.smooth_l1_loss(p, yt)
                    opt.zero_grad(); loss.backward()
                    torch.nn.utils.clip_grad_norm_(mod.parameters(), 2.0)
                    opt.step()
                sched.step()
            mod.eval()
            with torch.no_grad():
                p, _ = mod(bmg_te)
                preds_pg.append(p.squeeze(-1).cpu().numpy() * ys_r + ym_r)
        oof_cm_pure_graph[te_rat] = np.mean(preds_pg, axis=0)

        # (ii) Fused ADME-Adapted CheMeleon + Physics/Quantum/UniMol (Rat-Only) - 3 seeds
        preds_r = []
        for sd in (42, 142, 242):
            torch.manual_seed(sd + f); np.random.seed(sd + f)
            mod = AdaptedCheMeleonMultiTask(chemeleon_hp, adapted_sd, extra_dim=X_ex_tr_r.shape[1], out_dim=1, dropout=0.30).to(DEVICE)
            opt = torch.optim.AdamW([
                {"params": mod.mp.parameters(), "lr": 1.0e-4},
                {"params": list(mod.mp_proj.parameters()) + list(mod.ex_net.parameters()) + list(mod.head.parameters()), "lr": 1.0e-3},
            ], weight_decay=4e-2)
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=32)
            mod.train()
            for ep in range(32):
                perm = np.random.permutation(len(tr_rat))
                for i in range(0, len(perm), 48):
                    li = perm[i : i + 48]
                    bi = tr_rat[li]
                    bt = BatchMolGraph([kpuu_mgraphs[idx] for idx in bi]); bt.to(device=DEVICE)
                    exb = torch.tensor(X_ex_tr_r[li], device=DEVICE)
                    yt = torch.tensor((y_rat[bi] - ym_r) / ys_r, dtype=torch.float32, device=DEVICE).unsqueeze(-1)
                    p, _ = mod(bt, exb)
                    loss = F.smooth_l1_loss(p, yt)
                    opt.zero_grad(); loss.backward()
                    torch.nn.utils.clip_grad_norm_(mod.parameters(), 2.0)
                    opt.step()
                sched.step()
            mod.eval()
            with torch.no_grad():
                p, _ = mod(bmg_te, ex_te_r_t)
                preds_r.append(p.squeeze(-1).cpu().numpy() * ys_r + ym_r)
        oof_cm_rat[te_rat] = np.mean(preds_r, axis=0)

        # (iii) Fused ADME-Adapted CheMeleon + Physics/Quantum/UniMol (Multi-Species Rat + Mouse Heads!) - 3 seeds
        preds_ms = []
        for sd in (42, 142, 242):
            torch.manual_seed(sd + 50 + f); np.random.seed(sd + 50 + f)
            mod = AdaptedCheMeleonMultiTask(chemeleon_hp, adapted_sd, extra_dim=X_ex_tr_u.shape[1], out_dim=2, dropout=0.30).to(DEVICE)
            opt = torch.optim.AdamW([
                {"params": mod.mp.parameters(), "lr": 1.0e-4},
                {"params": list(mod.mp_proj.parameters()) + list(mod.ex_net.parameters()) + list(mod.head.parameters()), "lr": 1.0e-3},
            ], weight_decay=4e-2)
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=34)
            mod.train()
            for ep in range(34):
                perm = np.random.permutation(len(tr_union))
                for i in range(0, len(perm), 48):
                    li = perm[i : i + 48]
                    bi = tr_union[li]
                    bt = BatchMolGraph([kpuu_mgraphs[idx] for idx in bi]); bt.to(device=DEVICE)
                    exb = torch.tensor(X_ex_tr_u[li], device=DEVICE)
                    p, _ = mod(bt, exb)
                    mr = v_rat[bi]
                    mm = v_mouse[bi]
                    loss = 0.0
                    if mr.any():
                        yr_t = torch.tensor((y_rat[bi[mr]] - ym_r) / ys_r, dtype=torch.float32, device=DEVICE)
                        loss = loss + F.smooth_l1_loss(p[mr, 0], yr_t)
                    if mm.any():
                        ym_t = torch.tensor((y_mouse[bi[mm]] - ym_m) / ys_m, dtype=torch.float32, device=DEVICE)
                        loss = loss + 0.50 * F.smooth_l1_loss(p[mm, 1], ym_t)
                    opt.zero_grad(); loss.backward()
                    torch.nn.utils.clip_grad_norm_(mod.parameters(), 2.0)
                    opt.step()
                sched.step()
            mod.eval()
            with torch.no_grad():
                p, _ = mod(bmg_te, ex_te_u_t)
                preds_ms.append(p[:, 0].cpu().numpy() * ys_r + ym_r)
        oof_cm_ms[te_rat] = np.mean(preds_ms, axis=0)
        print(f"  Fold {f} CheMeleon fine-tuning complete ({time.time()-t_f:.1f}s)", flush=True)

    for nm, arr in [
        ("CheMeleon_ADME_PureGraph_FT", oof_cm_pure_graph),
        ("CheMeleon_ADME_PhysUniMol_RatOnly", oof_cm_rat),
        ("CheMeleon_ADME_PhysUniMol_MultiSpecies", oof_cm_ms),
    ]:
        m = calc_metrics(y_rat[v_rat], arr[v_rat])
        gpu_model_oofs[nm] = arr
        gpu_model_metrics[nm] = m
        print(f"  [{nm:40s}] R2={m['r2']:.4f}, RMSE={m['rmse']:.4f}, rho={m['spearman_rho']:.4f}", flush=True)


# ==============================================================================
# PART 5: CUDA MULTIMODAL RESIDUAL NETWORK (Physics + 3D UniMol + ADME Bottle + Foundation)
#   Trained both Rat-Only and Multi-Species (Rat+Mouse) strictly per fold!
# ==============================================================================
class MultimodalResNetV2(nn.Module):
    def __init__(self, in_dim, hid=320, out_dim=2, dropout=0.35):
        super().__init__()
        self.in_proj = nn.Sequential(nn.Linear(in_dim, hid), nn.LayerNorm(hid), nn.SiLU())
        self.b1 = nn.Sequential(nn.Dropout(dropout), nn.Linear(hid, hid), nn.LayerNorm(hid), nn.SiLU(), nn.Dropout(dropout), nn.Linear(hid, hid), nn.LayerNorm(hid))
        self.b2 = nn.Sequential(nn.Dropout(dropout), nn.Linear(hid, hid), nn.LayerNorm(hid), nn.SiLU(), nn.Dropout(dropout), nn.Linear(hid, hid), nn.LayerNorm(hid))
        self.head = nn.Linear(hid, out_dim)

    def forward(self, x):
        h = self.in_proj(x)
        h = F.silu(h + self.b1(h))
        h = F.silu(h + self.b2(h))
        return self.head(h)

print("\n[Part 5] Training CUDA MultimodalResNetV2 (Rat-Only & Multi-Species)...", flush=True)
oof_rn_rat = np.full(n_kpuu, np.nan, dtype=np.float64)
oof_rn_ms = np.full(n_kpuu, np.nan, dtype=np.float64)

for f in range(5):
    te_rat = np.where((folds == f) & v_rat)[0]
    tr_rat = np.where((folds != f) & v_rat)[0]
    tr_union = np.where((folds != f) & (v_rat | v_mouse))[0]

    X_f = np.hstack([phys_base, gpu_aux_preds_by_fold[f], gpu_aux_bottle_by_fold[f], E_uni_kpuu])
    ym_r, ys_r = float(y_rat[tr_rat].mean()), float(y_rat[tr_rat].std())
    ym_m = float(y_mouse[folds != f][~np.isnan(y_mouse[folds != f])].mean())
    ys_m = float(max(0.2, y_mouse[folds != f][~np.isnan(y_mouse[folds != f])].std()))

    # Rat-only 5-seed
    sc = RobustScaler()
    Xtr = torch.tensor(np.clip(sanitize(sc.fit_transform(X_f[tr_rat])), -6.0, 6.0), device=DEVICE)
    Xte = torch.tensor(np.clip(sanitize(sc.transform(X_f[te_rat])), -6.0, 6.0), device=DEVICE)
    Ytr = torch.tensor((y_rat[tr_rat] - ym_r) / ys_r, dtype=torch.float32, device=DEVICE)
    pr_list = []
    for sd in (42, 101, 202, 303, 404):
        torch.manual_seed(sd + f)
        rn = MultimodalResNetV2(Xtr.shape[1], hid=320, out_dim=1, dropout=0.38).to(DEVICE)
        opt = torch.optim.AdamW(rn.parameters(), lr=8e-4, weight_decay=6e-2)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=80)
        rn.train()
        for ep in range(80):
            perm = torch.randperm(len(Xtr), device=DEVICE)
            for i in range(0, len(Xtr), 48):
                idx = perm[i : i + 48]
                loss = F.smooth_l1_loss(rn(Xtr[idx]).squeeze(-1), Ytr[idx])
                opt.zero_grad(); loss.backward()
                torch.nn.utils.clip_grad_norm_(rn.parameters(), 2.0)
                opt.step()
            sched.step()
        rn.eval()
        with torch.no_grad():
            pr_list.append(rn(Xte).squeeze(-1).cpu().numpy() * ys_r + ym_r)
    oof_rn_rat[te_rat] = np.mean(pr_list, axis=0)

    # Multi-species (Rat + Mouse) 5-seed
    sc_u = RobustScaler()
    Xtr_u = torch.tensor(np.clip(sanitize(sc_u.fit_transform(X_f[tr_union])), -6.0, 6.0), device=DEVICE)
    Xte_u = torch.tensor(np.clip(sanitize(sc_u.transform(X_f[te_rat])), -6.0, 6.0), device=DEVICE)
    mr_u = v_rat[tr_union]
    mm_u = v_mouse[tr_union]
    yr_u = torch.tensor(np.nan_to_num((y_rat[tr_union] - ym_r) / ys_r, nan=0.0), dtype=torch.float32, device=DEVICE)
    ym_u = torch.tensor(np.nan_to_num((y_mouse[tr_union] - ym_m) / ys_m, nan=0.0), dtype=torch.float32, device=DEVICE)
    mr_t = torch.tensor(mr_u, device=DEVICE)
    mm_t = torch.tensor(mm_u, device=DEVICE)

    pms_list = []
    for sd in (42, 101, 202, 303, 404):
        torch.manual_seed(sd + 77 + f)
        rn = MultimodalResNetV2(Xtr_u.shape[1], hid=320, out_dim=2, dropout=0.38).to(DEVICE)
        opt = torch.optim.AdamW(rn.parameters(), lr=8e-4, weight_decay=6e-2)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=85)
        rn.train()
        for ep in range(85):
            perm = torch.randperm(len(Xtr_u), device=DEVICE)
            for i in range(0, len(Xtr_u), 48):
                idx = perm[i : i + 48]
                p = rn(Xtr_u[idx])
                mrb = mr_t[idx]; mmb = mm_t[idx]
                loss = 0.0
                if mrb.any():
                    loss = loss + F.smooth_l1_loss(p[mrb, 0], yr_u[idx][mrb])
                if mmb.any():
                    loss = loss + 0.50 * F.smooth_l1_loss(p[mmb, 1], ym_u[idx][mmb])
                opt.zero_grad(); loss.backward()
                torch.nn.utils.clip_grad_norm_(rn.parameters(), 2.0)
                opt.step()
            sched.step()
        rn.eval()
        with torch.no_grad():
            pms_list.append(rn(Xte_u)[:, 0].cpu().numpy() * ys_r + ym_r)
    oof_rn_ms[te_rat] = np.mean(pms_list, axis=0)

for nm, arr in [
    ("MultimodalResNetV2_RatOnly", oof_rn_rat),
    ("MultimodalResNetV2_MultiSpecies", oof_rn_ms),
]:
    m = calc_metrics(y_rat[v_rat], arr[v_rat])
    gpu_model_oofs[nm] = arr
    gpu_model_metrics[nm] = m
    print(f"  [{nm:40s}] R2={m['r2']:.4f}, RMSE={m['rmse']:.4f}, rho={m['spearman_rho']:.4f}", flush=True)

# Export OOF predictions + metadata
oof_df = tiers_df[["ik14", "fold", "y_wt_rat"]].copy()
for k, arr in gpu_model_oofs.items():
    oof_df[k] = arr
oof_df.to_csv(OUT / "colab_gpu_v2_oof.csv", index=False)

summary = {
    "device": str(DEVICE),
    "runtime_sec": round(time.time() - t_global, 1),
    "foundation_models": foundation_status,
    "aux_21task_oof_r_vs_wt_rat": aux_oof_corrs,
    "gpu_v2_models_wt_rat": gpu_model_metrics,
}
(OUT / "colab_gpu_v2_metrics.json").write_text(json.dumps(summary, indent=2))

out_tar = Path("/content/bbb_v2_gpu_results.tar.gz")
with tarfile.open(out_tar, "w:gz") as tar:
    for p in sorted(OUT.iterdir()):
        tar.add(p, arcname=p.name)
print(f"\n=== COLAB GPU V2 PIPELINE COMPLETE in {time.time()-t_global:.1f}s! Packed {out_tar} ({out_tar.stat().st_size/1e6:.2f} MB) ===", flush=True)
