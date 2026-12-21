#!/usr/bin/env python3
"""Independent replay of the feasible certificates stored in outputs/01_marton_lambda.json."""
import json
import os
import sys
import importlib.util
import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
sys.path.insert(0, os.path.join(HERE, 'scripts'))
spec = importlib.util.spec_from_file_location('ml', os.path.join(HERE, 'scripts', '01_marton_lambda.py'))
ml = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ml)


def verify_point(rec):
    P = np.array(rec['P'], float)
    H = ml.entropy(P)
    # ---- upper certificate: feasible orthonormal representation + handle ----
    th, ph, al, be = rec['rep_params_upper']
    U = ml.rep(th, ph)
    c = ml.cvec(al, be)[0]
    norms = np.linalg.norm(U, axis=1)
    # nonedges of C5: |i-j| == 2 mod 5
    nonedge_max = 0.0
    for i in range(5):
        for j in range(5):
            if i != j and ((i - j) % 5 in (2, 3)):
                nonedge_max = max(nonedge_max, abs(U[i] @ U[j]))
    overlap = U @ c
    lam_rep = float(-2.0 * np.sum(P * np.log(np.abs(overlap))))
    # ---- lower certificate: feasible point x in TH_edges(C5) ----
    thl, phl, all_, bel = rec['lower_params']
    Ul = ml.rep(thl, phl)
    idx = np.array([0, 2, 4, 1, 3])
    V = Ul[idx]
    cl = ml.cvec(all_, bel)[0]
    t = V @ cl
    x = t ** 2
    # build Y as Gram of (c, z_i), z_i = sqrt(x_i)*v_i*sign(c.v_i)
    z = (np.sqrt(x) * np.sign(t))[:, None] * V
    Y = np.zeros((6, 6))
    Y[0, 0] = 1.0
    Y[0, 1:] = Y[1:, 0] = x
    Y[1:, 1:] = z @ z.T
    edge_max = 0.0
    for i in range(5):
        j = (i + 1) % 5
        edge_max = max(edge_max, abs(Y[1 + i, 1 + j]))
    mineig = float(np.linalg.eigvalsh(Y)[0])
    lam_primal = float(H + np.sum(P * np.log(x)))
    return dict(
        H=H, rep_norm_error=float(np.max(np.abs(norms - 1))),
        rep_nonedge_orthogonality_error=float(nonedge_max),
        rep_lambda=lam_rep, stored_upper=float(rec['explicit_rep_upper']),
        upper_residual=float(lam_rep - rec['explicit_rep_upper']),
        theta_edge_leak=edge_max, theta_mineig=mineig,
        theta_lambda=lam_primal, stored_lower=float(rec['explicit_theta_lower']),
        lower_residual=float(lam_primal - rec['explicit_theta_lower']),
        split_residual=float(rec['split_residual']),
    )


def main():
    with open(os.path.join(OUT, '01_marton_lambda.json')) as f:
        d = json.load(f)
    res = {'points': {}}
    for name in ['U', 'P2', 'pstar', 'qtype']:
        res['points'][name] = verify_point(d['points'][name])
    # weighted theta replay
    q = np.array(d['weighted_theta']['q'], float)
    th, p, Xw, status = ml.weighted_theta(q, 'CLARABEL')
    res['weighted_theta'] = dict(theta_w=float(th), status=status,
                                 theta_match_abs=float(abs(th - d['weighted_theta']['theta_w'])),
                                 p_star=[float(z) for z in p],
                                 p_star_max_abs_vs_json=float(np.max(np.abs(p - np.array(d['weighted_theta']['p_star'])))),
                                 logtheta_identity_residual=float(np.log(th) - (d['points']['pstar']['explicit_rep_upper'] + np.sum(np.array(d['weighted_theta']['p_star']) * np.log(q)))))
    # family endpoint consistency
    fam = d['family_to_pstar']
    res['family_endpoints'] = dict(
        t0_lambda=fam[0]['explicit_rep_upper'], t1_lambda=fam[-1]['explicit_rep_upper'],
        t0_matches_P2=float(fam[0]['explicit_rep_upper'] - d['points']['P2']['explicit_rep_upper']),
        t1_matches_pstar=float(fam[-1]['explicit_rep_upper'] - d['points']['pstar']['explicit_rep_upper']))
    with open(os.path.join(OUT, '03_verification.json'), 'w') as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == '__main__':
    main()
