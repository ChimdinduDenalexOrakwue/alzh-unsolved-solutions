"""Version-independent pure-NumPy model serialization and inference for `bbb-kpuu`.

Eliminates scikit-learn Cython pickle ABI fragility, NumPy 2.x `numpy._core` globals,
and NumPy 2.x `PCG64` `BitGenerator` state so that packaged `.joblib` bundles load cleanly
with zero warnings and exact numerical parity across BOTH NumPy 1.26.x and NumPy 2.x
(as well as across scikit-learn versions without LightGBM).
"""

from __future__ import annotations

import io
from pathlib import Path
from typing import Any, Sequence

import joblib
import numpy as np

PORTABLE_ENSEMBLE_FORMAT = "bbb_kpuu_portable_ensemble_v1"
PORTABLE_PKA_FORMAT = "bbb_kpuu_portable_micro_pka_v1"

FORBIDDEN_PICKLE_TOKENS = (
    b"PCG64",
    b"MT19937",
    b"numpy._core",
    b"bit_generator",
    b"__generator_ctor",
    b"__randomstate_ctor",
    b"sklearn",
)


def export_portable_voting_ensemble(
    voting_model: Any,
    *,
    feature_mode: str,
    phys_keys: Sequence[str],
    pi90_half_width: float,
    tobit_censor_floor_log10: float,
    version: str,
    trained_n_wt_rat: int,
) -> dict[str, Any]:
    """Convert fitted `VotingRegressor(ridge, et, hgb)` into a pure-NumPy/Python dict."""
    named = voting_model.named_estimators_
    ridge_pipe = named["ridge"]
    sc = ridge_pipe.named_steps["sc"]
    rd = ridge_pipe.named_steps["rd"]
    et = named["et"]
    hgb = named["hgb"]

    # Pack ExtraTreesRegressor trees into flat contiguous arrays
    et_offsets = [0]
    et_cl: list[np.ndarray] = []
    et_cr: list[np.ndarray] = []
    et_feat: list[np.ndarray] = []
    et_thr: list[np.ndarray] = []
    et_val: list[np.ndarray] = []
    for est in et.estimators_:
        t = est.tree_
        et_cl.append(np.asarray(t.children_left, dtype=np.int32))
        et_cr.append(np.asarray(t.children_right, dtype=np.int32))
        et_feat.append(np.asarray(t.feature, dtype=np.int32))
        et_thr.append(np.asarray(t.threshold, dtype=np.float64))
        et_val.append(np.asarray(t.value[:, 0, 0], dtype=np.float64))
        et_offsets.append(et_offsets[-1] + int(t.node_count))

    # Pack HistGradientBoostingRegressor trees into flat contiguous arrays
    hgb_offsets = [0]
    h_leaf: list[np.ndarray] = []
    h_feat: list[np.ndarray] = []
    h_thr: list[np.ndarray] = []
    h_mgl: list[np.ndarray] = []
    h_l: list[np.ndarray] = []
    h_r: list[np.ndarray] = []
    h_val: list[np.ndarray] = []
    for pred_list in hgb._predictors:
        if len(pred_list) != 1:
            raise ValueError(f"Expected 1-output HistGB predictor, got {len(pred_list)}")
        nodes = pred_list[0].nodes
        if np.any(nodes["is_categorical"]):
            raise ValueError("Categorical splits are not supported in portable HGB export")
        h_leaf.append(np.asarray(nodes["is_leaf"], dtype=np.uint8))
        h_feat.append(np.asarray(nodes["feature_idx"], dtype=np.int32))
        h_thr.append(np.asarray(nodes["num_threshold"], dtype=np.float64))
        h_mgl.append(np.asarray(nodes["missing_go_to_left"], dtype=np.uint8))
        h_l.append(np.asarray(nodes["left"], dtype=np.int32))
        h_r.append(np.asarray(nodes["right"], dtype=np.int32))
        h_val.append(np.asarray(nodes["value"], dtype=np.float64))
        hgb_offsets.append(hgb_offsets[-1] + int(len(nodes)))

    weights = [float(w) for w in (voting_model.weights if voting_model.weights is not None else [1.0, 1.0, 1.0])]
    return {
        "portable_format": PORTABLE_ENSEMBLE_FORMAT,
        "feature_mode": str(feature_mode),
        "phys_keys": [str(k) for k in phys_keys],
        "pi90_half_width": float(pi90_half_width),
        "tobit_censor_floor_log10": float(tobit_censor_floor_log10),
        "version": str(version),
        "trained_n_wt_rat": int(trained_n_wt_rat),
        "weights": weights,
        "ridge": {
            "mean": np.asarray(sc.mean_, dtype=np.float64).copy(),
            "scale": np.asarray(sc.scale_, dtype=np.float64).copy(),
            "coef": np.asarray(rd.coef_, dtype=np.float64).ravel().copy(),
            "intercept": float(np.asarray(rd.intercept_).ravel()[0]),
        },
        "extra_trees": {
            "tree_offsets": np.asarray(et_offsets, dtype=np.int32),
            "children_left": np.concatenate(et_cl),
            "children_right": np.concatenate(et_cr),
            "feature": np.concatenate(et_feat),
            "threshold": np.concatenate(et_thr),
            "value": np.concatenate(et_val),
        },
        "hist_gb": {
            "baseline": float(np.asarray(hgb._baseline_prediction).ravel()[0]),
            "tree_offsets": np.asarray(hgb_offsets, dtype=np.int32),
            "is_leaf": np.concatenate(h_leaf),
            "feature_idx": np.concatenate(h_feat),
            "num_threshold": np.concatenate(h_thr),
            "missing_go_to_left": np.concatenate(h_mgl),
            "left": np.concatenate(h_l),
            "right": np.concatenate(h_r),
            "value": np.concatenate(h_val),
        },
    }


def predict_portable_ensemble(bundle: dict[str, Any], X: np.ndarray) -> np.ndarray:
    """Evaluate a pure-NumPy portable ensemble with exact parity to sklearn VotingRegressor."""
    X64 = np.asarray(X, dtype=np.float64)
    if X64.ndim == 1:
        X64 = X64.reshape(1, -1)
    n = int(X64.shape[0])

    # 1. StandardScaler + Ridge
    rd = bundle["ridge"]
    p_ridge = ((X64 - rd["mean"]) / rd["scale"]) @ rd["coef"] + float(rd["intercept"])

    # 2. ExtraTreesRegressor (sklearn BaseDecisionTree casts features to float32 before <= threshold)
    X32 = X64.astype(np.float32)
    etd = bundle["extra_trees"]
    offs = etd["tree_offsets"]
    n_et = int(len(offs) - 1)
    cl = etd["children_left"]
    cr = etd["children_right"]
    feat = etd["feature"]
    thr = etd["threshold"]
    val = etd["value"]
    p_et = np.zeros(n, dtype=np.float64)
    for t in range(n_et):
        base = int(offs[t])
        nodes = np.full(n, base, dtype=np.int32)
        while True:
            left = cl[nodes]
            active = left != -1
            if not np.any(active):
                break
            act_idx = np.nonzero(active)[0]
            act_nodes = nodes[act_idx]
            go_left = X32[act_idx, feat[act_nodes]] <= thr[act_nodes]
            nodes[act_idx] = base + np.where(go_left, cl[act_nodes], cr[act_nodes])
        p_et += val[nodes]
    p_et /= float(n_et)

    # 3. HistGradientBoostingRegressor (float64 thresholds + explicit missing_go_to_left)
    hd = bundle["hist_gb"]
    hoffs = hd["tree_offsets"]
    n_h = int(len(hoffs) - 1)
    is_leaf = hd["is_leaf"]
    hfeat = hd["feature_idx"]
    hthr = hd["num_threshold"]
    hmgl = hd["missing_go_to_left"]
    hl = hd["left"]
    hr = hd["right"]
    hval = hd["value"]
    p_hgb = np.full(n, float(hd["baseline"]), dtype=np.float64)
    for t in range(n_h):
        base = int(hoffs[t])
        nodes = np.full(n, base, dtype=np.int32)
        while True:
            active = is_leaf[nodes] == 0
            if not np.any(active):
                break
            act_idx = np.nonzero(active)[0]
            act_nodes = nodes[act_idx]
            xv = X64[act_idx, hfeat[act_nodes]]
            is_nan = np.isnan(xv)
            go_left = np.where(is_nan, hmgl[act_nodes] != 0, xv <= hthr[act_nodes])
            nodes[act_idx] = base + np.where(go_left, hl[act_nodes], hr[act_nodes])
        p_hgb += hval[nodes]

    w = [float(wi) for wi in bundle["weights"]]
    wsum = float(sum(w))
    return (w[0] * p_ridge + w[1] * p_et + w[2] * p_hgb) / wsum


def export_portable_micro_pka_bundle(raw_bundle: dict[str, Any]) -> dict[str, Any]:
    """Convert micro-pKa bundle to pure-NumPy/Python dicts (zero sklearn/scipy pickled objects)."""
    out_fc: dict[str, Any] = {}
    for kind, md in raw_bundle["full_corpus"].items():
        if "scaler_mean" in md and "ridge_coef" in md:
            out_fc[str(kind)] = {
                "n_cls": int(md["n_cls"]),
                "scaler_mean": np.asarray(md["scaler_mean"], dtype=np.float64).copy(),
                "scaler_scale": np.asarray(md["scaler_scale"], dtype=np.float64).copy(),
                "X_tr_csr_data": np.asarray(md["X_tr_csr_data"], dtype=np.float32).copy(),
                "X_tr_csr_indices": np.asarray(md["X_tr_csr_indices"], dtype=np.int32).copy(),
                "X_tr_csr_indptr": np.asarray(md["X_tr_csr_indptr"], dtype=np.int32).copy(),
                "X_tr_shape": [int(md["X_tr_shape"][0]), int(md["X_tr_shape"][1])],
                "krr_alpha": np.asarray(md["krr_alpha"], dtype=np.float64).copy(),
                "y_mean": float(md["y_mean"]),
                "ridge_coef": np.asarray(md["ridge_coef"], dtype=np.float32).ravel().copy(),
                "ridge_intercept": float(md["ridge_intercept"]),
                "y_min": float(md["y_min"]),
                "y_max": float(md["y_max"]),
                "n_train": int(md["n_train"]),
            }
            continue

        sc = md["dense_scaler"]
        rd = md["ridge"]
        xs = md["X_tr_sparse"].tocsr()
        out_fc[str(kind)] = {
            "n_cls": int(md["n_cls"]),
            "scaler_mean": np.asarray(sc.mean_, dtype=np.float64).copy(),
            "scaler_scale": np.asarray(sc.scale_, dtype=np.float64).copy(),
            "X_tr_csr_data": np.asarray(xs.data, dtype=np.float32).copy(),
            "X_tr_csr_indices": np.asarray(xs.indices, dtype=np.int32).copy(),
            "X_tr_csr_indptr": np.asarray(xs.indptr, dtype=np.int32).copy(),
            "X_tr_shape": [int(xs.shape[0]), int(xs.shape[1])],
            "krr_alpha": np.asarray(md["krr_alpha"], dtype=np.float64).copy(),
            "y_mean": float(md["y_mean"]),
            "ridge_coef": np.asarray(rd.coef_, dtype=np.float32).ravel().copy(),
            "ridge_intercept": float(np.asarray(rd.intercept_).ravel()[0]),
            "y_min": float(md["y_min"]),
            "y_max": float(md["y_max"]),
            "n_train": int(md["n_train"]),
        }
    return {
        "generated_utc": str(raw_bundle.get("generated_utc", "")),
        "model_type": "pure_numpy_portable_site_micro_pka_v3",
        "portable_format": PORTABLE_PKA_FORMAT,
        "full_corpus": out_fc,
    }


def verify_portable_joblib_bytes(path: str | Path) -> dict[str, int]:
    """Assert that a saved joblib bundle contains zero NumPy-2.x/sklearn pickle globals."""
    obj = joblib.load(path)
    buf = io.BytesIO()
    joblib.dump(obj, buf)
    raw = buf.getvalue()
    counts = {tok.decode("ascii"): int(raw.count(tok)) for tok in FORBIDDEN_PICKLE_TOKENS}
    bad = {k: v for k, v in counts.items() if v > 0}
    if bad:
        raise ValueError(f"Bundle {path} contains non-portable pickle tokens: {bad}")
    return counts
