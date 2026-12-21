#!/usr/bin/env python3
r"""Q_H lower bounds on Theta and universal upper bounds; verify rank-5 box witness.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error qh_lower_bounds.py
"""
import json, math
from pathlib import Path
import numpy as np
import qh_common_copy as qh
OUT = Path(__file__).resolve().parent.parent / "outputs"

def main():
    THETA_Q = 5.216754752740535
    verts, A = qh.adjacency_Q(qh.B_LINES[0]); A=A.astype(int); N=49
    non = (~A.astype(bool)) & (~np.eye(N,dtype=bool))
    out = {"theta_Q": THETA_Q,
           "alpha_Q": 4, "omega_Q": 8,
           "alpha_Q2_interval": [21, 23], "alpha_Q3_lower": 84,
           "sqrt21": math.sqrt(21.0),
           "theta_tight_lower_bound_Theta_Q": math.sqrt(21.0)}
    # verify rank-5 box witness if present
    wpath = OUT / "qh_box_witness_rank5.npy"
    if wpath.exists():
        V = np.load(wpath)
        G = V @ V.T
        sv = np.linalg.svd(V, compute_uv=False)
        out["rank5_box_witness_verification"] = {
            "shape": list(V.shape),
            "rank_svd": int((sv > 1e-8).sum()),
            "diag_max_dev": float(np.max(np.abs(np.diag(G)-1))),
            "max_nonedges_dot": float(G[non].max()),
            "min_nonedges_dot": float(G[non].min()),
            "all_nonedges_negative": bool(G[non].max() < 0),
            "finite_level_phi_box_upper": 6,
            "above_theta_Q": bool(6 > THETA_Q),
        }
    out["universal_upper_bound_constraints"] = {
        "normalization": "any valid universal upper bound F must satisfy F(Q)>=Theta(Q)>=sqrt(21)=4.58257569495584",
        "theta_target": "to refute theta-tightness need F(Q)<theta(Q)=5.216754752740535, so F(Q) would have to lie in [4.5825757,5.2167547)",
        "no_such_bound_found": True,
        "box_secant": "r_+(Q) lower bound alpha-1=3; numerical upper 5 (explicit rank5 witness); r=3,4 searches best max-nonedge dot positive (0.217, 0.00225), no strict fit; Phi_box=1+r_+ is NOT submultiplicative, so it would only be finite-level even if r<=4 were found",
        "haemers": "one-shot field ranks probed: minrank_F(Q)>=? no fitting rank<=5 found; I+cA min ranks 30..49; random symmetric fittings >=46; one-shot Haemers finite-level only; fractional Haemers H_f(Q) unknown and >=Theta(Q)>=sqrt21; prior probes found no rank<=5",
        "theta_variants": "Lovasz theta SDP 5.21675475705; Schrijver theta' SDP 5.21675475770 (equal theta); fractional clique cover 49/8=6.125>theta; quantum/projective/analytic/slice bounds >=theta or finite-level; no <theta multiplicative bound"
    }
    out["conclusion"] = ("Theta(Q_H) in [sqrt21=4.582575695, theta_Q=5.2167547527]. No certified all-n multiplicative upper bound below theta_Q found. "
                         "Box secant finite-level r_+(Q) in [3,5] (upper numerical), Phi_box=6>theta_Q, so no finite-level beat either; "
                         "theta/theta' equal theta_Q; fractional clique cover 6.125 > theta_Q.")
    (OUT/"qh_lower_bounds.json").write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2))
if __name__=='__main__': main()
