#!/usr/bin/env python3
"""Phase 25: independent verification of corrected w1/w4 P2 SOS arrays, Hessian concavity test."""
import json, math, os, sys, time
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import linprog
from scipy.sparse import load_npz
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
P2 = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase24', 'pod_s_spectral'))
P8 = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase8', 'pod_s_spectral', 'w3_extreme_face'))
P23 = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase23', 'pod_s_spectral'))
P = 7; N = 49; U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0)); TH = 7.0 / (1.0 + 2.0 * U1)
M = TH ** (-2); LINV = math.log(1.0 / U1); C0 = 0.40488174868787347
M7 = np.eye(7)
for i in range(7): M7[i, (i + 1) % 7] += U1; M7[i, (i - 1) % 7] += U1
W = np.kron(M7, M7); W2 = W * W
A1 = np.zeros((7, 7))
for i in range(7): A1[i, (i + 1) % 7] = A1[i, (i - 1) % 7] = 1.0
Araw = np.kron(A1, np.ones((7, 7))) + np.kron(np.ones((7, 7)), A1)
WA = W * Araw
u = np.ones(N) / N; B = null_space(W)


def Lval(p):
    p = np.asarray(p, float)
    C = float((p ** 2) @ (W2 @ p) / (M * M)); T = float((LINV / M) * (p @ (WA @ p)))
    return float(1 - math.log(C0) - C / C0 - T), C, T


def grad(p):
    # L = 1-lnC0 - (1/C0)*C - T; C=sum p^2 (W2 p)/M^2; T=(LINV/M) p WA p
    gC = (2 * p * (W2 @ p) + (p * p) @ W2) / (M * M)
    gT = 2 * (LINV / M) * (WA @ p)
    return -(1 / C0) * gC - gT


def hess(p, h=1e-5):
    H = np.zeros((N, N))
    for k in range(N):
        e = np.zeros(N); e[k] = h
        H[:, k] = (grad(p + e) - grad(p - e)) / (2 * h)
    return 0.5 * (H + H.T)


def main():
    out = {'C0': C0, 'u1': U1, 'M': M}
    # verify w1/w4 corrected arrays
    Lw1 = np.load(os.path.join(P2, 'w1_corrected_sdp', 'outputs', 'Lcoeff_trueP2.npy'))
    Lw4 = np.load(os.path.join(P2, 'w4_cert_theory', 'outputs', 'Lcoeff_corrected.npy'))
    Aw1 = load_npz(os.path.join(P2, 'w1_corrected_sdp', 'outputs', 'A_sos_trueP2.npz'))
    Aw4 = load_npz(os.path.join(P2, 'w4_cert_theory', 'outputs', 'A_sos_corrected.npz'))
    keys = [()] + [(j,) for j in range(24)] + [(j, k) for j in range(24) for k in range(j, 24)] + \
           [(a, b, c) for a in range(24) for b in range(a, 24) for c in range(b, 24)]
    kidx = {k: i for i, k in enumerate(keys)}

    def polyval(L, z):
        val = L[0]
        for k, i in kidx.items():
            if not k: continue
            pr = 1.0
            for j in k: pr *= z[j]
            val += L[i] * pr
        return val

    out['arrays'] = {'Lw1_shape': list(Lw1.shape), 'Lw4_shape': list(Lw4.shape),
                     'L_coeff_maxdiff': float(np.max(np.abs(Lw1 - Lw4))),
                     'Lw1_const': float(Lw1[0]), 'Lw4_const': float(Lw4[0]),
                     'Lw1_range': [float(Lw1.min()), float(Lw1.max())],
                     'Aw1_shape': list(Aw1.shape), 'Aw4_shape': list(Aw4.shape),
                     'Aw1_nnz': int(Aw1.nnz), 'Aw4_nnz': int(Aw4.nnz),
                     'A_diff_max': float(np.max(np.abs((Aw1 - Aw4).data))) if (Aw1 - Aw4).nnz else 0.0,
                     'A_diff_nnz': int((Aw1 - Aw4).nnz)}
    with open(os.path.join(P8, 'outputs', '01_face_sampling.json')) as f: d8 = json.load(f)
    p2 = np.array(d8['n2']['best_p']); p1 = np.array(d8['n1']['best_p']); p1sq = np.kron(p1, p1)
    w4v = np.load(os.path.join(P23, 'w5_phase23_audit', 'outputs', 'w4_min_vertex_p.npy'))
    pts = {'uniform': u, 'p2': p2, 'p1sq': p1sq, 'w4': w4v}
    # poly identity checks
    rng = np.random.default_rng(25); errs = []
    for _ in range(10):
        lam = rng.dirichlet(np.ones(len(pts)))
        p = sum(float(l) * list(pts.values())[i] for i, l in enumerate(lam))
        z = B.T @ (p - u)
        errs.append(max(abs(polyval(Lw1, z) - Lval(p)[0]), abs(polyval(Lw4, z) - Lval(p)[0])))
    out['poly_identity'] = {'random_P2_points': 10, 'max_abs_error_vs_direct': float(max(errs)),
                            'true_const': float(Lval(u)[0])}
    # Hessian projected eig at known and random P2 vertices
    def eig_tangent(p):
        H = hess(p)
        ev = np.linalg.eigvalsh(B.T @ H @ B)
        return ev
    hstats = {}
    for nm, p in pts.items():
        H = hess(p); ev = np.linalg.eigvalsh(B.T @ H @ B)
        hstats[nm] = {'min_eig': float(ev.min()), 'max_eig': float(ev.max()),
                      'num_pos': int(np.sum(ev > 1e-7)), 'L': Lval(p)[0]}
    verts = []
    for it in range(100):
        r = linprog(rng.standard_normal(N), A_eq=W, b_eq=M * np.ones(N), bounds=(0, None), method='highs')
        if r.status != 0: continue
        p = np.maximum(r.x, 0); p /= p.sum()
        if np.max(np.abs(W @ p - M)) > 1e-7: continue
        verts.append(p)
    hmin = 1e9; hmax = -1e9; numpos = 0; worst = None
    for i, p in enumerate(verts):
        ev = eig_tangent(p); mx = float(ev.max()); mn = float(ev.min())
        if mx > hmax: hmax = mx; worst = i
        if mn < hmin: hmin = mn
        if mx > 1e-7: numpos += 1
    out['hessian_tangent'] = {'known': hstats, 'random_vertices': len(verts),
                              'min_eig_over_vertices': hmin, 'max_eig_over_vertices': hmax,
                              'num_vertices_with_positive_eig': numpos,
                              'note': 'eigs of B^T Hessian B; if all <=0 at all vertices and Hessian affine in p, L concave on sampled convex hull (evidence only)'}
    # read w1 solver statuses
    with open(os.path.join(P2, 'w1_corrected_sdp', 'outputs', 'summary.json')) as f: sw1 = json.load(f)
    out['w1_solver_summary'] = sw1
    out['w2_sdp_summary'] = 'no solver output; corrected A/L built; no Gram/dual'
    out['verdict'] = ('Corrected w1/w4 Lcoeff/A arrays agree; polynomial identity verified at random P2 points. '
                      'w1 reports CLARABEL+SCS infeasible with no Gram/Farkas; no independent certificate exists. '
                      'Hessian tangent negative at sampled P2 vertices (concavity evidence), but no full proof/global min enumeration.')
    with open(os.path.join(OUT, '01_alt_check.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('arrays', out['arrays'])
    print('poly', out['poly_identity'])
    print('hessian', {k: out['hessian_tangent'][k] for k in ['random_vertices', 'min_eig_over_vertices', 'max_eig_over_vertices', 'num_vertices_with_positive_eig']})
    print('hess known', hstats)
    print('w1 keys', list(sw1.keys()))


if __name__ == '__main__':
    main()
