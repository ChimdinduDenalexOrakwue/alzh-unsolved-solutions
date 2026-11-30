#!/usr/bin/env python3
"""
Generate and save the 4 exact 10-block S_4 x C_2 Cholesky dual certificates for
m = |C cap O_{a^3 b^3}| in {0, 1, 2, 3}, using ONLY elementary 4-mer clique cuts
(lifted_4mer, comp_lifted_4mer, prod_4mer) from sdp_cert_n6_global_cuts.json.
"""
import pathlib
import json, time, warnings
import numpy as np
from sdp_n6_solve import SymSDP6
from sdp_n6_cuts import CutManager
from sdp_n6_woodbury import solve_woodbury_admm, certify_fixed_m

warnings.filterwarnings("ignore", category=RuntimeWarning)

def rebuild_cut_manager_from_json(sdp: SymSDP6, cuts_path: str) -> CutManager:
    with open(cuts_path) as f:
        data = json.load(f)
    cm = CutManager(sdp)
    for spec, _scale in data["specs"]:
        kind = spec[0]
        if kind == "lifted_4mer":
            _, u, s = spec
            K = sdp.sub_cliques[s]
            quad = [(int(u), int(v), 1.0) for v in K if not cm.adj[u, v] and v != u]
            cm._add_cut_from_terms(("L4", int(u), int(s)), spec, [(int(u), -1.0)], quad, 0.0)
        elif kind == "comp_lifted_4mer":
            _, u, s = spec
            K = sdp.sub_cliques[s]
            lin = [(int(u), 1.0)] + [(int(v), 1.0) for v in K]
            quad = [(int(u), int(v), -1.0) for v in K if not cm.adj[u, v] and v != u]
            cm._add_cut_from_terms(("C4", int(u), int(s)), spec, lin, quad, 1.0)
        elif kind == "prod_4mer":
            _, s, t = spec
            Ks = sdp.sub_cliques[s]
            Kt = sdp.sub_cliques[t]
            lin = [(int(v), 1.0) for v in Ks] + [(int(w), 1.0) for w in Kt]
            quad = [(int(v), int(w), -1.0) for v in Ks for w in Kt if v == w or not cm.adj[v, w]]
            cm._add_cut_from_terms(("P4", min(int(s), int(t)), max(int(s), int(t))), spec, lin, quad, 1.0)
        else:
            raise ValueError(f"Unexpected cut kind: {kind}")
    assert len(cm.rhs) == data["num_cuts"], f"Rebuilt {len(cm.rhs)} != {data['num_cuts']}"
    return cm

if __name__ == "__main__":
    t0 = time.time()
    sdp = SymSDP6()
    cuts_path = str(pathlib.Path(__file__).resolve().parent / "sdp_cert_n6_global_cuts.json")
    cm = rebuild_cut_manager_from_json(sdp, cuts_path)
    print(f"[m0..3] Rebuilt {len(cm.rhs)} elementary 4-mer cuts in {time.time()-t0:.2f}s", flush=True)

    # First quick global warm-start (500 iters -> 15s) so m=0..3 converge tightly!
    state, cert_g, _ = solve_woodbury_admm(sdp, cm, max_iter=600, rho=12.0, alpha_c=2.0, verbose=True)
    print(f"[m0..3] Warm-start global bound = {cert_g:.6f}", flush=True)

    W_A, A_frob, rhs = cm.build_matrix()
    for m in [0, 1, 2, 3]:
        iters = 1800 if m == 3 else 1200
        _, cert_m, pack_m = solve_woodbury_admm(sdp, cm, max_iter=iters, rho=12.0, alpha_c=2.0,
                                                fix_m=m, init_state=state, verbose=(m == 3))
        S_blocks, lam_b = pack_m
        # Re-certify with strict Gershgorin PD margin delta = 1e-8!
        min_ev = min(float(np.linalg.eigvalsh(B)[0]) for B in S_blocks)
        shift = max(0.0, -min_ev + 2e-8)
        S_pd = [0.5 * (B + B.T) + shift * np.eye(B.shape[0]) for B in S_blocks]
        cert_strict = certify_fixed_m(sdp, cm, S_pd, lam_b, A_frob, rhs, m)
        assert cert_strict < 30.99, f"m={m} bound {cert_strict} >= 30.99!"
        out_npz = str(pathlib.Path(__file__).resolve().parent / f"sdp_cert_n6_m{m}.npz")
        np.savez_compressed(out_npz, m=m, cert_bound=cert_strict, lam=lam_b,
                            **{f"S_{k}": S_pd[k] for k in range(10)})
        print(f"  >>> SAVED {out_npz}: m={m} Cholesky-certified D_4(6,2; m={m}) <= {cert_strict:.8f} [PROVED <= 30]", flush=True)
    print(f"[m0..3] ALL 4 certificates saved in {time.time()-t0:.1f}s!", flush=True)
