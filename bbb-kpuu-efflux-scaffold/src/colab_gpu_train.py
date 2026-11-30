#!/usr/bin/env python3
"""Colab GPU Pipeline:
1. Authentic 2D D-MPNN (Chemprop-style PyTorch CUDA baseline)
2. Zero-label-leakage pretrained chemical foundation embeddings (MoLFormer-XL + ChemBERTa-77M-MLM)
3. Strict double-excluded (Tanimoto <= 0.40) Multi-Task Transport/Efflux Transfer Network on 17,500+ aux molecules
4. Physics-Informed Multi-Task D-MPNN + GFN2-xTB Quantum Solvation + 3D Chameleonicity + Efflux Residual Network
All strictly isolated per outer fold (max ECFP4 Tanimoto <= 0.40) with zero PII or local paths.
"""
import json
import math
import os
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F

# Ensure required packages on Colab VM
def ensure_pkg(import_name, pip_name=None):
    try:
        __import__(import_name)
    except ImportError:
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", pip_name or import_name], check=True)

ensure_pkg("rdkit", "rdkit")
ensure_pkg("transformers", "transformers")
ensure_pkg("catboost", "catboost")
ensure_pkg("sklearn", "scikit-learn")

from catboost import CatBoostRegressor
from rdkit import Chem, RDLogger
from scipy.stats import pearsonr, spearmanr
from sklearn.decomposition import PCA
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.preprocessing import RobustScaler, StandardScaler

RDLogger.DisableLog("rdApp.*")

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
WORK = Path("/content/bbb_work")
OUT = Path("/content/bbb_out")
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

print(f"=== COLAB GPU PIPELINE START | device={DEVICE} | torch={torch.__version__} ===", flush=True)
if torch.cuda.is_available():
    props = torch.cuda.get_device_properties(0)
    print(f"GPU: {props.name} | VRAM: {props.total_memory / 1e9:.2f} GB", flush=True)

# Unpack sanitized bundle uploaded to /content/colab_bundle.tar.gz
with tarfile.open("/content/colab_bundle.tar.gz", "r:gz") as tar:
    tar.extractall(WORK)

tiers_df = pd.read_csv(WORK / "kpuu_tiers.csv")
f3d_df = pd.read_csv(WORK / "kpuu_3d.csv")
fxtb_df = pd.read_csv(WORK / "kpuu_xtb.csv")
aux_mt_df = pd.read_csv(WORK / "aux_multitask.csv")
aux_folds = {f: pd.read_csv(WORK / f"aux_fold_{f}.csv") for f in range(5)}

n_kpuu = len(tiers_df)
folds = tiers_df["fold"].values.astype(int)
kpuu_smis = tiers_df["canonical_smiles"].tolist()
aux_smis = aux_mt_df["canonical_smiles"].tolist()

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


# ==============================================================================
# PART 1: PRETRAINED SELF-SUPERVISED CHEMICAL FOUNDATION EMBEDDINGS (ZERO LABEL LEAKAGE)
# ==============================================================================
def extract_hf_embeddings(model_name: str, smiles_list: list, batch_size: int = 192, max_len: int = 202, trust_remote: bool = False):
    from transformers import AutoModel, AutoTokenizer
    t0 = time.time()
    print(f"Loading self-supervised foundation model (FP32): {model_name}...", flush=True)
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
    arr = np.vstack(embs).astype(np.float32)
    n_bad = int((~np.isfinite(arr)).sum())
    if n_bad > 0:
        print(f"  WARN: {model_name} had {n_bad} non-finite values; sanitizing to 0.0", flush=True)
        arr = np.nan_to_num(arr, nan=0.0, posinf=0.0, neginf=0.0)
    del mod, tok
    if DEVICE.type == "cuda":
        torch.cuda.empty_cache()
    print(f"  Extracted {model_name}: shape={arr.shape}, finite={np.isfinite(arr).all()}, std={arr.std():.4f} in {time.time()-t0:.1f}s", flush=True)
    return arr

all_smis_union = kpuu_smis + aux_smis
emb_blocks_kpuu = []
emb_blocks_aux = []
foundation_status = {}

for tag, mname, trust in [
    ("chemberta_mlm", "DeepChem/ChemBERTa-77M-MLM", False),
    ("chemberta_zinc", "seyonec/ChemBERTa-zinc-base-v1", False),
    ("molformer_xl", "ibm/MoLFormer-XL-both-10pct", True),
]:
    try:
        arr_all = extract_hf_embeddings(mname, all_smis_union, batch_size=192, max_len=202, trust_remote=trust)
        ek = arr_all[:n_kpuu]
        ea = arr_all[n_kpuu:]
        np.save(OUT / f"kpuu_{tag}.npy", ek)
        emb_blocks_kpuu.append(ek)
        emb_blocks_aux.append(ea)
        foundation_status[tag] = {"ok": True, "dim": int(ek.shape[1])}
    except Exception as e:
        print(f"  WARN: {mname} failed ({e}); skipping cleanly.", flush=True)
        foundation_status[tag] = {"ok": False, "err": str(e)[:150]}

E_kpuu = np.hstack(emb_blocks_kpuu) if emb_blocks_kpuu else np.zeros((n_kpuu, 1), dtype=np.float32)
E_aux = np.hstack(emb_blocks_aux) if emb_blocks_aux else np.zeros((len(aux_smis), 1), dtype=np.float32)


# ==============================================================================
# PART 2: STRICT DOUBLE-EXCLUDED MULTI-TASK GPU ADME/EFFLUX TRANSFER ON FOUNDATION EMBEDDINGS
# ==============================================================================
MT_TASKS = [
    ("t_chembl_mdr1_er", "reg"),
    ("t_chembl_mdr1_er_bin", "clf"),
    ("t_chembl_bcrp_er", "reg"),
    ("t_tdc_logd", "reg"),
    ("t_tdc_freesolv", "reg"),
    ("t_tdc_caco2", "reg"),
    ("t_tdc_pampa", "clf"),
    ("t_tdc_ppbr", "reg"),
    ("t_iupac_pka_acid", "reg"),
    ("t_iupac_pka_base", "reg"),
]
n_mt = len(MT_TASKS)

class MultiTaskAuxNet(nn.Module):
    def __init__(self, in_dim, hid=384, bottle=64, out_dim=10):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, hid),
            nn.LayerNorm(hid),
            nn.SiLU(),
            nn.Dropout(0.25),
            nn.Linear(hid, hid // 2),
            nn.LayerNorm(hid // 2),
            nn.SiLU(),
            nn.Dropout(0.20),
            nn.Linear(hid // 2, bottle),
            nn.LayerNorm(bottle),
            nn.SiLU(),
        )
        self.head = nn.Linear(bottle, out_dim)

    def forward(self, x):
        z = self.net(x)
        return self.head(z), z


def train_mt_aux_model(X_tr, Y_tr, M_tr, X_q, seed=42, epochs=28):
    """Train Multi-Task Efflux/ADME/pKa network on strictly Tanimoto<=0.40 filtered aux molecules."""
    torch.manual_seed(seed)
    np.random.seed(seed)
    X_tr_clean = np.nan_to_num(X_tr, nan=0.0, posinf=0.0, neginf=0.0)
    X_q_clean = np.nan_to_num(X_q, nan=0.0, posinf=0.0, neginf=0.0)
    scaler = StandardScaler()
    X_tr_s = np.clip(scaler.fit_transform(X_tr_clean), -6.0, 6.0).astype(np.float32)
    X_q_s = np.clip(scaler.transform(X_q_clean), -6.0, 6.0).astype(np.float32)
    X_tr_s = np.nan_to_num(X_tr_s, nan=0.0, posinf=0.0, neginf=0.0)
    X_q_s = np.nan_to_num(X_q_s, nan=0.0, posinf=0.0, neginf=0.0)

    # Standardize regression targets on training set ONLY!
    y_means = np.zeros(n_mt, dtype=np.float32)
    y_stds = np.ones(n_mt, dtype=np.float32)
    Y_norm = Y_tr.copy().astype(np.float32)
    is_clf = np.array([k == "clf" for _, k in MT_TASKS], dtype=bool)
    for j in range(n_mt):
        valid = M_tr[:, j] > 0.5
        if not is_clf[j] and valid.sum() > 5:
            y_means[j] = float(Y_tr[valid, j].mean())
            y_stds[j] = float(max(1e-3, Y_tr[valid, j].std()))
            Y_norm[valid, j] = (Y_tr[valid, j] - y_means[j]) / y_stds[j]
    Y_norm = np.nan_to_num(Y_norm, nan=0.0)

    Xt = torch.tensor(X_tr_s, device=DEVICE)
    Yt = torch.tensor(Y_norm, device=DEVICE)
    Mt = torch.tensor(M_tr.astype(np.float32), device=DEVICE)
    Xq = torch.tensor(X_q_s, device=DEVICE)
    clf_idx = [j for j in range(n_mt) if is_clf[j]]
    reg_idx = [j for j in range(n_mt) if not is_clf[j]]

    # Upweight MDR1 ER, BCRP ER, FreeSolv, Caco2 slightly since they are core BBB transport physics
    task_w = torch.tensor([1.8, 1.5, 1.8, 1.2, 1.8, 1.8, 1.2, 0.8, 1.2, 1.2], device=DEVICE)

    model = MultiTaskAuxNet(X_tr_s.shape[1], hid=384, bottle=64, out_dim=n_mt).to(DEVICE)
    opt = torch.optim.AdamW(model.parameters(), lr=1.5e-3, weight_decay=2e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    n_tr = len(Xt)
    bs = 512

    model.train()
    for ep in range(epochs):
        perm = torch.randperm(n_tr, device=DEVICE)
        for i in range(0, n_tr, bs):
            idx = perm[i : i + bs]
            pred, _ = model(Xt[idx])
            m_b = Mt[idx]
            y_b = Yt[idx]
            loss = 0.0
            for j in reg_idx:
                mj = m_b[:, j]
                if mj.sum() > 0:
                    loss = loss + task_w[j] * (F.smooth_l1_loss(pred[:, j], y_b[:, j], reduction="none") * mj).sum() / mj.sum()
            for j in clf_idx:
                mj = m_b[:, j]
                if mj.sum() > 0:
                    loss = loss + task_w[j] * (F.binary_cross_entropy_with_logits(pred[:, j], y_b[:, j], reduction="none") * mj).sum() / mj.sum()
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
            opt.step()
        sched.step()

    model.eval()
    with torch.no_grad():
        pred_q, z_q = model(Xq)
        pred_np = pred_q.cpu().numpy()
        z_np = z_q.cpu().numpy()
    for j in range(n_mt):
        if is_clf[j]:
            pred_np[:, j] = 1.0 / (1.0 + np.exp(-np.clip(pred_np[:, j], -20, 20)))
        else:
            pred_np[:, j] = pred_np[:, j] * y_stds[j] + y_means[j]
    return pred_np, z_np


Y_aux_all = np.column_stack([aux_mt_df[c].values for c, _ in MT_TASKS]).astype(np.float32)
M_aux_all = (~np.isnan(Y_aux_all)).astype(np.float32)
keep_masks = {f: aux_mt_df[f"keep_f{f}"].values.astype(bool) for f in range(5)}
fold_idxs = {f: np.where(folds == f)[0] for f in range(5)}

gpu_aux_preds_by_fold = {}
gpu_aux_bottle_by_fold = {}

if E_kpuu.shape[1] > 10:
    print("\n=== Training Strict Double-Excluded Multi-Task Foundation Aux Models (5 folds) ===", flush=True)
    t_mt = time.time()
    for f in range(5):
        preds_f = np.zeros((n_kpuu, n_mt), dtype=np.float32)
        bottle_f = np.zeros((n_kpuu, 64), dtype=np.float32)
        # Test fold f: trained on keep_masks[f] (max Tanimoto <= 0.40 to Test_f)
        km_f = keep_masks[f]
        te = fold_idxs[f]
        # 2-seed average for stability
        p1, z1 = train_mt_aux_model(E_aux[km_f], Y_aux_all[km_f], M_aux_all[km_f], E_kpuu[te], seed=42 + f)
        p2, z2 = train_mt_aux_model(E_aux[km_f], Y_aux_all[km_f], M_aux_all[km_f], E_kpuu[te], seed=142 + f)
        preds_f[te] = 0.5 * (p1 + p2)
        bottle_f[te] = 0.5 * (z1 + z2)

        # Train sub-folds g != f: DOUBLE-EXCLUDED keep_masks[f] & keep_masks[g]
        for g in range(5):
            if g == f:
                continue
            km_fg = km_f & keep_masks[g]
            gi = fold_idxs[g]
            pg, zg = train_mt_aux_model(E_aux[km_fg], Y_aux_all[km_fg], M_aux_all[km_fg], E_kpuu[gi], seed=200 + 10 * f + g)
            preds_f[gi] = pg
            bottle_f[gi] = zg

        gpu_aux_preds_by_fold[f] = preds_f
        gpu_aux_bottle_by_fold[f] = bottle_f
        df_gp = pd.DataFrame(preds_f, columns=[f"gpu_mt_{c}" for c, _ in MT_TASKS])
        df_gp.insert(0, "ik14", tiers_df["ik14"].values)
        df_gp.to_csv(OUT / f"gpu_aux_fold_{f}.csv", index=False)

    # Diagnostic strict OOF correlations of GPU multi-task foundation aux predictions vs y_wt_rat!
    y_rat = tiers_df["y_wt_rat"].values
    rat_mask = ~np.isnan(y_rat)
    oof_gp = np.zeros((n_kpuu, n_mt), dtype=np.float32)
    for f in range(5):
        oof_gp[fold_idxs[f]] = gpu_aux_preds_by_fold[f][fold_idxs[f]]
    print(f"Multi-Task Foundation Aux done in {time.time()-t_mt:.1f}s! Strict OOF r with WT Rat log10_kpuu (N={rat_mask.sum()}):", flush=True)
    for j, (cname, _) in enumerate(MT_TASKS):
        r = float(np.corrcoef(oof_gp[rat_mask, j], y_rat[rat_mask])[0, 1])
        print(f"  gpu_mt_{cname:22s}: r={r:+.4f}", flush=True)


# ==============================================================================
# PART 3: AUTHENTIC 2D DIRECTED MESSAGE-PASSING NEURAL NETWORK (D-MPNN / Chemprop-style)
# ==============================================================================
ATOM_LIST = [5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53]

def atom_features(atom):
    z = atom.GetAtomicNum()
    one_hot_z = [1.0 if z == a else 0.0 for a in ATOM_LIST] + [1.0 if z not in ATOM_LIST else 0.0]
    deg = [1.0 if atom.GetTotalDegree() == d else 0.0 for d in range(6)]
    hyb = [1.0 if atom.GetHybridization() == h else 0.0 for h in [
        Chem.rdchem.HybridizationType.SP, Chem.rdchem.HybridizationType.SP2,
        Chem.rdchem.HybridizationType.SP3, Chem.rdchem.HybridizationType.SP3D,
    ]]
    return one_hot_z + deg + hyb + [
        float(atom.GetFormalCharge()),
        float(atom.GetTotalNumHs()) / 4.0,
        float(atom.GetIsAromatic()),
        float(atom.IsInRing()),
        float(atom.GetMass()) / 100.0,
    ]

def bond_features(bond):
    bt = bond.GetBondType()
    return [
        1.0 if bt == Chem.rdchem.BondType.SINGLE else 0.0,
        1.0 if bt == Chem.rdchem.BondType.DOUBLE else 0.0,
        1.0 if bt == Chem.rdchem.BondType.TRIPLE else 0.0,
        1.0 if bt == Chem.rdchem.BondType.AROMATIC else 0.0,
        float(bond.GetIsConjugated()),
        float(bond.IsInRing()),
    ]

def smiles_to_dgraph(smi: str):
    m = Chem.MolFromSmiles(smi)
    af = np.array([atom_features(a) for a in m.GetAtoms()], dtype=np.float32)
    src, dst, ef, rev_edge = [], [], [], []
    for b in m.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        bf = bond_features(b)
        e1 = len(src)
        src.append(u); dst.append(v); ef.append(bf)
        e2 = len(src)
        src.append(v); dst.append(u); ef.append(bf)
        rev_edge.extend([e2, e1])
    if not src:
        src, dst, ef, rev_edge = [0], [0], [[0.0]*6], [0]
    return {
        "af": af,
        "ef": np.array(ef, dtype=np.float32),
        "src": np.array(src, dtype=np.int64),
        "dst": np.array(dst, dtype=np.int64),
        "rev": np.array(rev_edge, dtype=np.int64),
        "n_atoms": len(af),
    }

def collate_dgraphs(graphs):
    afs, efs, srcs, dsts, revs, batch_idx = [], [], [], [], [], []
    a_off = 0
    e_off = 0
    for b_i, g in enumerate(graphs):
        na = g["n_atoms"]
        ne = len(g["src"])
        afs.append(g["af"])
        efs.append(g["ef"])
        srcs.append(g["src"] + a_off)
        dsts.append(g["dst"] + a_off)
        revs.append(g["rev"] + e_off)
        batch_idx.append(np.full(na, b_i, dtype=np.int64))
        a_off += na
        e_off += ne
    return (
        torch.tensor(np.vstack(afs), device=DEVICE),
        torch.tensor(np.vstack(efs), device=DEVICE),
        torch.tensor(np.concatenate(srcs), device=DEVICE),
        torch.tensor(np.concatenate(dsts), device=DEVICE),
        torch.tensor(np.concatenate(revs), device=DEVICE),
        torch.tensor(np.concatenate(batch_idx), device=DEVICE),
        len(graphs),
    )

class DMPNN(nn.Module):
    def __init__(self, atom_dim=27, bond_dim=6, hid=160, steps=3, extra_dim=0, out_dim=1, dropout=0.20):
        super().__init__()
        self.steps = steps
        self.w_init = nn.Linear(atom_dim + bond_dim, hid)
        self.w_msg = nn.Linear(hid, hid)
        self.w_atom = nn.Linear(atom_dim + hid, hid)
        self.ln_a = nn.LayerNorm(hid)
        self.drop = nn.Dropout(dropout)
        self.extra_dim = extra_dim
        if extra_dim > 0:
            self.extra_net = nn.Sequential(
                nn.Linear(extra_dim, 160),
                nn.LayerNorm(160),
                nn.SiLU(),
                nn.Dropout(0.25),
                nn.Linear(160, 96),
                nn.LayerNorm(96),
                nn.SiLU(),
            )
            head_in = hid * 2 + 96
        else:
            head_in = hid * 2
        self.head = nn.Sequential(
            nn.Linear(head_in, 128),
            nn.LayerNorm(128),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(128, out_dim),
        )

    def encode_graph(self, af, ef, src, dst, rev, batch_idx, n_mols):
        n_atoms = af.size(0)
        h0 = F.silu(self.w_init(torch.cat([af[src], ef], dim=-1)))
        h = h0
        for _ in range(self.steps - 1):
            # Sum incoming directed edges into each atom v = dst
            m_atom = torch.zeros((n_atoms, h.size(1)), device=h.device, dtype=h.dtype)
            m_atom.index_add_(0, dst, h)
            # For edge u -> v, message is sum_{k -> u} h_{k->u} - h_{v->u}
            m_edge = m_atom[src] - h[rev]
            h = F.silu(h0 + self.w_msg(m_edge))
            h = self.drop(h)
        m_atom = torch.zeros((n_atoms, h.size(1)), device=h.device, dtype=h.dtype)
        m_atom.index_add_(0, dst, h)
        ha = self.ln_a(F.silu(self.w_atom(torch.cat([af, m_atom], dim=-1))))
        # Mean + Sum/sqrt(N) pooling per molecule
        g_sum = torch.zeros((n_mols, ha.size(1)), device=ha.device, dtype=ha.dtype)
        g_cnt = torch.zeros((n_mols, 1), device=ha.device, dtype=ha.dtype)
        g_sum.index_add_(0, batch_idx, ha)
        g_cnt.index_add_(0, batch_idx, torch.ones((n_atoms, 1), device=ha.device, dtype=ha.dtype))
        g_mean = g_sum / g_cnt.clamp(min=1.0)
        g_s = g_sum / torch.sqrt(g_cnt.clamp(min=1.0))
        return torch.cat([g_mean, g_s], dim=-1)

    def forward(self, batch_tuple, extra=None):
        g_emb = self.encode_graph(*batch_tuple)
        if self.extra_dim > 0 and extra is not None:
            e_emb = self.extra_net(extra)
            return self.head(torch.cat([g_emb, e_emb], dim=-1))
        return self.head(g_emb)


print("\nBuilding directed molecular graphs for Kp,uu (932) and Aux (MT pretraining)...", flush=True)
kpuu_graphs = [smiles_to_dgraph(s) for s in kpuu_smis]
aux_graphs = [smiles_to_dgraph(s) for s in aux_smis]


def run_2d_dmpnn_baseline(tier_col: str, seeds=(42, 100, 2026), epochs=65):
    y_all = tiers_df[tier_col].values
    valid_mask = ~np.isnan(y_all)
    oof = np.full(n_kpuu, np.nan, dtype=np.float64)
    for f in range(5):
        te = np.where((folds == f) & valid_mask)[0]
        tr = np.where((folds != f) & valid_mask)[0]
        if len(te) == 0:
            continue
        ym, ys = float(y_all[tr].mean()), float(y_all[tr].std())
        preds_seeds = []
        te_batch = collate_dgraphs([kpuu_graphs[i] for i in te])
        for sd in seeds:
            torch.manual_seed(sd + f)
            np.random.seed(sd + f)
            model = DMPNN(hid=160, steps=3, extra_dim=0, out_dim=1, dropout=0.20).to(DEVICE)
            opt = torch.optim.AdamW(model.parameters(), lr=1.2e-3, weight_decay=2e-2)
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
            model.train()
            for ep in range(epochs):
                perm = np.random.permutation(tr)
                for i in range(0, len(perm), 48):
                    bi = perm[i : i + 48]
                    bt = collate_dgraphs([kpuu_graphs[idx] for idx in bi])
                    yt = torch.tensor((y_all[bi] - ym) / ys, dtype=torch.float32, device=DEVICE).unsqueeze(-1)
                    pred = model(bt)
                    loss = F.smooth_l1_loss(pred, yt)
                    opt.zero_grad(); loss.backward()
                    torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
                    opt.step()
                sched.step()
            model.eval()
            with torch.no_grad():
                p = model(te_batch).squeeze(-1).cpu().numpy() * ys + ym
            preds_seeds.append(p)
        oof[te] = np.mean(preds_seeds, axis=0)
    m = calc_metrics(y_all[valid_mask], oof[valid_mask])
    print(f"  [2D D-MPNN Baseline] {tier_col:10s} (N={m['n']:3d}): R2={m['r2']:.4f}, RMSE={m['rmse']:.4f}, rho={m['spearman_rho']:.4f}", flush=True)
    return oof, m


# ==============================================================================
# PART 4: MULTI-TASK PRETRAINED D-MPNN + QUANTUM xTB + 3D CHAMELEONICITY + EFFLUX + FOUNDATION MODELS
# ==============================================================================
# Assemble clean mechanistic physical feature matrix (3D + pH7.4 + CryoEM + GFN2-xTB)
phys_cols_3d = [c for c in f3d_df.columns if c != "ik14"]
phys_cols_xtb = [c for c in fxtb_df.columns if c != "ik14"]
X_phys_base = np.hstack([
    f3d_df[phys_cols_3d].values.astype(np.float32),
    fxtb_df[phys_cols_xtb].values.astype(np.float32),
])

def get_fold_phys_matrix(f: int):
    # Fold-isolated zero-leakage aux (local LGB/Ridge + GPU Multi-Task Foundation Aux!)
    a_loc = aux_folds[f].drop(columns=["ik14"]).values.astype(np.float32)
    parts = [X_phys_base, a_loc]
    if f in gpu_aux_preds_by_fold:
        parts.append(gpu_aux_preds_by_fold[f])
    return np.nan_to_num(np.hstack(parts), nan=0.0, posinf=0.0, neginf=0.0)


def pretrain_mt_dmpnn_for_fold(f: int, epochs=28):
    """Pretrain D-MPNN encoder strictly on keep_masks[f] (max Tanimoto <= 0.40 to Test_f) across 10 ADME/Efflux/pKa tasks!"""
    km = np.where(keep_masks[f])[0]
    Y_tr = Y_aux_all[km]
    M_tr = M_aux_all[km]
    is_clf = np.array([k == "clf" for _, k in MT_TASKS], dtype=bool)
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

    torch.manual_seed(42 + f)
    np.random.seed(42 + f)
    enc = DMPNN(hid=160, steps=3, extra_dim=0, out_dim=n_mt, dropout=0.15).to(DEVICE)
    opt = torch.optim.AdamW(enc.parameters(), lr=1.5e-3, weight_decay=1e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    reg_idx = [j for j in range(n_mt) if not is_clf[j]]
    clf_idx = [j for j in range(n_mt) if is_clf[j]]
    task_w = torch.tensor([1.8, 1.5, 1.8, 1.2, 1.8, 1.8, 1.2, 0.8, 1.2, 1.2], device=DEVICE)

    enc.train()
    for ep in range(epochs):
        perm = np.random.permutation(len(km))
        for i in range(0, len(perm), 128):
            li = perm[i : i + 128]
            bt = collate_dgraphs([aux_graphs[km[idx]] for idx in li])
            yb = torch.tensor(Y_norm[li], device=DEVICE)
            mb = torch.tensor(M_tr[li], device=DEVICE)
            pred = enc(bt)
            loss = 0.0
            for j in reg_idx:
                mj = mb[:, j]
                if mj.sum() > 0:
                    loss = loss + task_w[j] * (F.smooth_l1_loss(pred[:, j], yb[:, j], reduction="none") * mj).sum() / mj.sum()
            for j in clf_idx:
                mj = mb[:, j]
                if mj.sum() > 0:
                    loss = loss + task_w[j] * (F.binary_cross_entropy_with_logits(pred[:, j], yb[:, j], reduction="none") * mj).sum() / mj.sum()
            opt.zero_grad(); loss.backward()
            torch.nn.utils.clip_grad_norm_(enc.parameters(), 2.0)
            opt.step()
        sched.step()
    return enc


# Pretrain 5 fold-isolated MT-DMPNN encoders (each strictly excludes Test_f at Tanimoto <= 0.40!)
print("\n=== Pretraining 5 Fold-Isolated Multi-Task Transport D-MPNNs (Tanimoto <= 0.40) ===", flush=True)
t_pre = time.time()
mt_gnn_embs_by_fold = {}
mt_gnn_preds_by_fold = {}
mt_gnn_state_by_fold = {}
kpuu_full_batch = collate_dgraphs(kpuu_graphs)
for f in range(5):
    enc = pretrain_mt_dmpnn_for_fold(f, epochs=26)
    enc.eval()
    mt_gnn_state_by_fold[f] = {
        "w_init": {k: v.detach().cpu().clone() for k, v in enc.w_init.state_dict().items()},
        "w_msg": {k: v.detach().cpu().clone() for k, v in enc.w_msg.state_dict().items()},
        "w_atom": {k: v.detach().cpu().clone() for k, v in enc.w_atom.state_dict().items()},
        "ln_a": {k: v.detach().cpu().clone() for k, v in enc.ln_a.state_dict().items()},
    }
    with torch.no_grad():
        g_emb = enc.encode_graph(*kpuu_full_batch).cpu().numpy()
        g_pred = enc(kpuu_full_batch).cpu().numpy()
    mt_gnn_embs_by_fold[f] = g_emb.astype(np.float32)
    mt_gnn_preds_by_fold[f] = g_pred.astype(np.float32)
    np.save(OUT / f"kpuu_mt_dmpnn_emb_f{f}.npy", g_emb.astype(np.float32))
    np.save(OUT / f"kpuu_mt_dmpnn_pred_f{f}.npy", g_pred.astype(np.float32))
    print(f"  Fold {f} MT-DMPNN pretrained on {int(keep_masks[f].sum())} aux molecules ({time.time()-t_pre:.1f}s)", flush=True)


class PhysChemResNet(nn.Module):
    def __init__(self, in_dim, hid=256, dropout=0.30):
        super().__init__()
        self.in_proj = nn.Sequential(nn.Linear(in_dim, hid), nn.LayerNorm(hid), nn.SiLU())
        self.block1 = nn.Sequential(nn.Dropout(dropout), nn.Linear(hid, hid), nn.LayerNorm(hid), nn.SiLU(), nn.Dropout(dropout), nn.Linear(hid, hid), nn.LayerNorm(hid))
        self.block2 = nn.Sequential(nn.Dropout(dropout), nn.Linear(hid, hid), nn.LayerNorm(hid), nn.SiLU(), nn.Dropout(dropout), nn.Linear(hid, hid), nn.LayerNorm(hid))
        self.head = nn.Linear(hid, 1)

    def forward(self, x):
        h = self.in_proj(x)
        h = F.silu(h + self.block1(h))
        h = F.silu(h + self.block2(h))
        return self.head(h).squeeze(-1)


def eval_gpu_models_on_tier(tier_col: str):
    print(f"\n================ COLAB GPU EVALUATION: {tier_col} ================", flush=True)
    y_all = tiers_df[tier_col].values
    valid = ~np.isnan(y_all)
    tier_res = {}
    oof_dict = {}

    # 1. Authentic 2D D-MPNN baseline
    oof_2d, m_2d = run_2d_dmpnn_baseline(tier_col, seeds=(42, 100, 2026), epochs=65)
    tier_res["2D_DMPNN_Baseline"] = m_2d
    oof_dict["2D_DMPNN_Baseline"] = oof_2d

    # Also save GPU MT-DMPNN fine-tuned end-to-end physics model!
    oof_cb = np.full(n_kpuu, np.nan)
    oof_resnet = np.full(n_kpuu, np.nan)
    oof_cb_phys = np.full(n_kpuu, np.nan)
    oof_mt_gnn_ft = np.full(n_kpuu, np.nan)

    for f in range(5):
        te = np.where((folds == f) & valid)[0]
        tr = np.where((folds != f) & valid)[0]
        if len(te) == 0:
            continue

        X_phys = get_fold_phys_matrix(f)
        # Fit PCA strictly on Train_f ONLY for foundation embeddings & MT-DMPNN embeddings (zero leakage!)
        n_pca_f = min(48, len(tr) // 6)
        n_pca_g = min(24, len(tr) // 8)
        E_clean = np.nan_to_num(E_kpuu, nan=0.0, posinf=0.0, neginf=0.0)
        pca_f = PCA(n_components=n_pca_f, random_state=42)
        Ef_tr = pca_f.fit_transform(E_clean[tr])
        Ef_te = pca_f.transform(E_clean[te])

        G_clean = np.nan_to_num(mt_gnn_embs_by_fold[f], nan=0.0, posinf=0.0, neginf=0.0)
        pca_g = PCA(n_components=n_pca_g, random_state=42)
        Eg_tr = pca_g.fit_transform(G_clean[tr])
        Eg_te = pca_g.transform(G_clean[te])

        # Note: strictly omit raw mt_gnn_preds_by_fold[f] to avoid train/test distribution mismatch; use double-excluded gpu_aux_preds_by_fold[f] inside X_phys!
        X_tr_full = np.hstack([X_phys[tr], Ef_tr, Eg_tr])
        X_te_full = np.hstack([X_phys[te], Ef_te, Eg_te])

        # 2a. CatBoost on Pure Physics + Quantum xTB + Zero-Leakage Double-Excluded Aux
        cb_p = CatBoostRegressor(
            iterations=900, learning_rate=0.03, depth=5, l2_leaf_reg=8.0,
            random_strength=1.5, subsample=0.8, random_seed=42 + f, verbose=0,
        )
        cb_p.fit(X_phys[tr], y_all[tr])
        oof_cb_phys[te] = cb_p.predict(X_phys[te])

        # 2b. CatBoost on Full Multimodal (Physics + xTB + Double-Excluded Aux + Foundation/MT-GNN PCA)
        cb = CatBoostRegressor(
            iterations=1000, learning_rate=0.03, depth=5, l2_leaf_reg=10.0,
            random_strength=1.5, subsample=0.8, random_seed=42 + f, verbose=0,
        )
        cb.fit(X_tr_full, y_all[tr])
        oof_cb[te] = cb.predict(X_te_full)

        # 3. PyTorch CUDA PhysChemResNet (5-seed cosine-annealed ensemble!)
        sc = RobustScaler()
        Xtr_n = np.clip(np.nan_to_num(sc.fit_transform(X_tr_full), nan=0.0, posinf=0.0, neginf=0.0), -6.0, 6.0).astype(np.float32)
        Xte_n = np.clip(np.nan_to_num(sc.transform(X_te_full), nan=0.0, posinf=0.0, neginf=0.0), -6.0, 6.0).astype(np.float32)
        ym, ys = float(y_all[tr].mean()), float(y_all[tr].std())
        Xt_t = torch.tensor(Xtr_n, device=DEVICE)
        Yt_t = torch.tensor((y_all[tr] - ym) / ys, dtype=torch.float32, device=DEVICE)
        Xte_t = torch.tensor(Xte_n, device=DEVICE)

        preds_rn = []
        for sd in (42, 101, 202, 303, 404):
            torch.manual_seed(sd + f)
            rn = PhysChemResNet(Xtr_n.shape[1], hid=256, dropout=0.35).to(DEVICE)
            opt = torch.optim.AdamW(rn.parameters(), lr=1e-3, weight_decay=5e-2)
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=75)
            rn.train()
            for ep in range(75):
                perm = torch.randperm(len(Xt_t), device=DEVICE)
                for i in range(0, len(Xt_t), 48):
                    idx = perm[i : i + 48]
                    loss = F.smooth_l1_loss(rn(Xt_t[idx]), Yt_t[idx])
                    opt.zero_grad(); loss.backward()
                    torch.nn.utils.clip_grad_norm_(rn.parameters(), 2.0)
                    opt.step()
                sched.step()
            rn.eval()
            with torch.no_grad():
                preds_rn.append(rn(Xte_t).cpu().numpy() * ys + ym)
        oof_resnet[te] = np.mean(preds_rn, axis=0)

        # 4. End-to-End Fine-Tuned Physics-Informed MT-DMPNN (graph + quantum/3D/efflux fusion, 2 seeds)
        sc_p = RobustScaler()
        Xp_tr_n = np.clip(np.nan_to_num(sc_p.fit_transform(X_phys[tr]), nan=0.0, posinf=0.0, neginf=0.0), -6.0, 6.0).astype(np.float32)
        Xp_te_n = np.clip(np.nan_to_num(sc_p.transform(X_phys[te]), nan=0.0, posinf=0.0, neginf=0.0), -6.0, 6.0).astype(np.float32)
        te_gbatch = collate_dgraphs([kpuu_graphs[i] for i in te])
        te_extra_t = torch.tensor(Xp_te_n, device=DEVICE)
        preds_ft = []
        for sd in (42, 142):
            torch.manual_seed(sd + f)
            np.random.seed(sd + f)
            ft = DMPNN(hid=160, steps=3, extra_dim=Xp_tr_n.shape[1], out_dim=1, dropout=0.25).to(DEVICE)
            # Transfer pretrained message-passing encoder weights from fold-isolated MT-DMPNN!
            ft.w_init.load_state_dict(mt_gnn_state_by_fold[f]["w_init"])
            ft.w_msg.load_state_dict(mt_gnn_state_by_fold[f]["w_msg"])
            ft.w_atom.load_state_dict(mt_gnn_state_by_fold[f]["w_atom"])
            ft.ln_a.load_state_dict(mt_gnn_state_by_fold[f]["ln_a"])
            opt = torch.optim.AdamW([
                {"params": list(ft.w_init.parameters()) + list(ft.w_msg.parameters()) + list(ft.w_atom.parameters()) + list(ft.ln_a.parameters()), "lr": 3e-4},
                {"params": list(ft.extra_net.parameters()) + list(ft.head.parameters()), "lr": 1.2e-3},
            ], weight_decay=3e-2)
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=55)
            ft.train()
            for ep in range(55):
                perm = np.random.permutation(len(tr))
                for i in range(0, len(perm), 48):
                    li = perm[i : i + 48]
                    bi = tr[li]
                    bt = collate_dgraphs([kpuu_graphs[idx] for idx in bi])
                    ex_b = torch.tensor(Xp_tr_n[li], device=DEVICE)
                    yb = torch.tensor((y_all[bi] - ym) / ys, dtype=torch.float32, device=DEVICE).unsqueeze(-1)
                    loss = F.smooth_l1_loss(ft(bt, ex_b), yb)
                    opt.zero_grad(); loss.backward()
                    torch.nn.utils.clip_grad_norm_(ft.parameters(), 2.0)
                    opt.step()
                sched.step()
            ft.eval()
            with torch.no_grad():
                preds_ft.append(ft(te_gbatch, te_extra_t).squeeze(-1).cpu().numpy() * ys + ym)
        oof_mt_gnn_ft[te] = np.mean(preds_ft, axis=0)

    for name, arr in [
        ("CatBoost_Quantum_3D_Efflux", oof_cb_phys),
        ("CatBoost_Full_Multimodal_GPU", oof_cb),
        ("PhysChemResNet_Multimodal_CUDA", oof_resnet),
        ("MT_PhysGNN_FineTuned_CUDA", oof_mt_gnn_ft),
        ("GPU_Blend_CB_ResNet_PhysGNN", 0.40 * oof_cb + 0.30 * oof_resnet + 0.30 * oof_mt_gnn_ft),
    ]:
        m = calc_metrics(y_all[valid], arr[valid])
        tier_res[name] = m
        oof_dict[name] = arr
        print(f"  [{name:32s}] (N={m['n']:3d}): R2={m['r2']:.4f}, RMSE={m['rmse']:.4f}, rho={m['spearman_rho']:.4f}", flush=True)

    return tier_res, oof_dict


all_gpu_metrics = {"device": str(DEVICE), "foundation_models": foundation_status, "tiers": {}}
oof_export = tiers_df[["ik14", "fold"]].copy()

for tier in ["y_wt_rat", "y_wt_all", "y_lit_rat", "y_all932"]:
    t_res, t_oofs = eval_gpu_models_on_tier(tier)
    all_gpu_metrics["tiers"][tier] = t_res
    for k, arr in t_oofs.items():
        oof_export[f"{tier}__{k}"] = arr

oof_export.to_csv(OUT / "colab_gpu_oof_predictions.csv", index=False)
(OUT / "colab_gpu_metrics.json").write_text(json.dumps(all_gpu_metrics, indent=2))

# Pack outputs into a single compact tarball for fast download!
out_tar = Path("/content/bbb_gpu_results.tar.gz")
with tarfile.open(out_tar, "w:gz") as tar:
    for p in sorted(OUT.iterdir()):
        tar.add(p, arcname=p.name)
print(f"\n=== COLAB GPU PIPELINE COMPLETE! Packed {out_tar} ({out_tar.stat().st_size / 1e6:.2f} MB) ===", flush=True)
