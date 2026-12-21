#!/usr/bin/env python3
"""Phase 4: block-diagonal similarity orbit of structured PSD d=2 representations of Q_H.
M0 = M1 (clique-orbit PSD, d=1) tensor I_2 => d=2 representation.  D block-diagonal 2x2
per vertex; A = D M0 D^{-1} is still a d=2 d-representation with the same eigenvalues.
Minimize ||A||_p^p / 2 by analytic-gradient L-BFGS over real/imag D blocks."""
import json, sys, os, math
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qh_common_min import verts2, S0

V = verts2(); idx = {v:i for i,v in enumerate(V)}
Cverts = [(0,0),(0,1),(1,0),(1,1),(2,3),(2,4),(3,3),(3,4)]

def build_M1():
    # M1 = (1/8) sum_shifts 1_{C+shift} 1_{C+shift}^T
    M = np.zeros((49,49))
    for sh in V:
        ind = np.zeros(49)
        for c in Cverts:
            y = ((c[0]+sh[0])%7,(c[1]+sh[1])%7)
            ind[idx[y]] = 1.0
        M += np.outer(ind,ind)/8.0
    return M

def build_M0(M1, d=2):
    return np.kron(M1, np.eye(d))

def unpack_D(x, nv=49, d=2):
    dd = d*d
    D = np.zeros((nv*d, nv*d), dtype=complex)
    for v in range(nv):
        blk = (x[v*2*dd:(v*2*dd)+dd] + 1j*x[(v*2*dd)+dd:(v+1)*2*dd]).reshape(d,d)
        # alternative layout below; we fix layout via reshape contiguous
        D[v*d:(v+1)*d, v*d:(v+1)*d] = blk
    return D

def pack_D(D, d=2):
    nv = D.shape[0]//d
    arr = np.array([D[v*d:(v+1)*d, v*d:(v+1)*d].ravel() for v in range(nv)])
    return np.concatenate([arr.real.ravel(), arr.imag.ravel()])

def unpack_D2(x, nv=49, d=2):
    dd = d*d
    n = nv*dd
    arr = (x[:n] + 1j*x[n:]).reshape(nv, d, d)
    D = np.zeros((nv*d, nv*d), dtype=complex)
    for v in range(nv):
        D[v*d:(v+1)*d, v*d:(v+1)*d] = arr[v]
    return D

def fg_sim(x, M0, d, p, tau=1e-12):
    nv = M0.shape[0]//d
    D = unpack_D2(x, nv, d)
    try:
        Dinv = np.linalg.inv(D)
    except np.linalg.LinAlgError:
        return 1e9, np.zeros_like(x)
    A = D @ M0 @ Dinv
    U, s, Vh = np.linalg.svd(A, full_matrices=False)
    mask = s > tau
    val = float(np.sum(s[mask]**p)) / d
    w = np.zeros_like(s); w[mask] = p * s[mask]**(p-1.0)
    G = (U * w[None,:]) @ Vh
    # H = G D^{-1*} M0 - A^* G D^{-1*}
    DinvH = Dinv.conj().T
    H = G @ DinvH @ M0 - A.conj().T @ G @ DinvH
    # gradient wrt real/imag entries of D; layout consistent: extract block entries
    n = len(x)//2
    hr = H.real; hi = H.imag
    # dD block (v) entries correspond to D[v*d:(v+1)*d,v*d:(v+1)*d]; gradient wrt Re = Re(H) entries? df=Re tr(H^* dD)=Re sum conj(H_ij)dD_ij -> grad Re=Re H_ij, grad Im=Im H_ij
    # But H is dense; dD only has diagonal blocks -> pick those entries
    gr = np.array([hr[v*d:(v+1)*d, v*d:(v+1)*d].ravel() for v in range(nv)]).ravel()
    gi = np.array([hi[v*d:(v+1)*d, v*d:(v+1)*d].ravel() for v in range(nv)]).ravel()
    return val, np.concatenate([gr, gi]) / d

def main():
    d = 2
    M1 = build_M1(); M0 = build_M0(M1, d)
    ev = np.linalg.eigvalsh(M1)
    out = {"M1_eigen_positive_count": int(np.sum(ev > 1e-9)), "M1_trace": float(np.sum(ev)),
           "M1_min_eig": float(ev.min()), "theta_Q": 5.216754752740535}
    rng = np.random.default_rng(0)
    nv = 49; dd = d*d
    for p in [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9]:
        # starts: identity, random D scaled
        starts = [pack_D(np.eye(nv*d, dtype=complex), d)]
        for _ in range(4):
            arr = []
            for v in range(nv):
                M = np.eye(d) + rng.normal(size=(d,d))*rng.choice([0.1,0.5,1.0]) + 1j*rng.normal(size=(d,d))*rng.choice([0.1,0.5,1.0])
                arr.append(M)
            # pack from arr
            D = np.zeros((nv*d, nv*d), dtype=complex)
            for v in range(nv): D[v*d:(v+1)*d, v*d:(v+1)*d] = arr[v]
            starts.append(pack_D(D, d))
        best = float('inf'); bestx = None
        for x0 in starts:
            res = minimize(lambda x: fg_sim(x, M0, d, p), x0, jac=True, method='L-BFGS-B',
                           options=dict(maxiter=1200, ftol=1e-15, gtol=1e-10))
            v = fg_sim(res.x, M0, d, p)[0]
            if v < best:
                best = v; bestx = res.x.copy()
        out[str(p)] = {"best": best, "theta": out['theta_Q'], "ratio": best/out['theta_Q'], "below_theta": bool(best < out['theta_Q'])}
        print(f"p={p}: best={best:.6f} ratio={best/5.21675475:.5f} below={best<5.21675475}", flush=True)
    json.dump(out, open(sys.argv[1] if len(sys.argv)>1 else 'outputs/similarity_d2.json','w'), indent=1)

if __name__ == '__main__':
    main()
