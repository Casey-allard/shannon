#!/usr/bin/env python3
"""Phase 4: Z7^2-translation-symmetric (block-circulant) G_p representations of Q_H.

Q_H = Cay(Z7^2, S0\\{0}), S0 from B=(1,2,3) (27 elements, 26-regular, 637 edges).
A translation-invariant d-representation has M_{(u,a),(v,b)} = B_{v-u}[a,b], with
B_0=I_d, B_s=0 for s not in S0\\{0}; B_s free (s in S0\\{0}, 26 matrices).
Fourier (dual Z7^2): M ~= (+)_{chi} S_chi, S_chi = I_d + sum_{s in S0\\{0}} chi(s) B_s.
G_p^bc(Q_H) <= (1/d) sum_{chi} ||S_chi||_p^p.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py [d] [time]
"""
import json, math, sys, os
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qh_common_min import S0, verts2

W = np.exp(2j * np.pi / 7.0)
THETA_Q = 5.216754752740535
S = S0((1,2,3))
Sstar = sorted(S - {(0,0)})
VERTS = verts2()
CHARS = np.array([[W ** ((a[0]*s[0] + a[1]*s[1]) % 7) for s in Sstar] for a in VERTS])  # 49 x 26
NS = len(Sstar)  # 26


def symbols(B, d):
    # B: (NS, d, d); return (49,d,d)
    return np.eye(d, dtype=complex)[None, :, :] + np.tensordot(CHARS, B, axes=(1, 0))


def value(B, d, p, tau=1e-12):
    Sx = symbols(B, d)
    tot = 0.0
    for X in Sx:
        s = np.linalg.svd(X, compute_uv=False)
        s = s[s > tau]
        tot += float(np.sum(s ** p))
    return tot / d


def fg(x, d, p, tau=1e-12):
    dd = d * d
    B = (x[:NS * dd] + 1j * x[NS * dd:]).reshape(NS, d, d)
    Sx = symbols(B, d)  # (49,d,d)
    try:
        U, s, Vh = np.linalg.svd(Sx, full_matrices=False)
    except Exception:
        # fallback per matrix
        U = np.zeros_like(Sx); s = np.zeros((49, d)); Vh = np.zeros_like(Sx)
        for ai in range(49):
            u, sv, vh = np.linalg.svd(Sx[ai], full_matrices=False)
            U[ai] = u; s[ai] = sv; Vh[ai] = vh
    mask = s > tau
    tot = float(np.sum(np.where(mask, s ** p, 0.0)))
    w = np.zeros_like(s)
    w[mask] = p * (s[mask] ** (p - 1.0))
    G = (U * w[:, None, :]) @ Vh  # (49,d,d)
    Gs = np.einsum('as,aij->sij', np.conj(CHARS), G) / d
    g = np.concatenate([Gs.real.ravel(), Gs.imag.ravel()])
    return tot / d, g


def check_grad(d=2, p=0.5):
    rng = np.random.default_rng(0)
    x = rng.normal(size=2 * NS * d * d) * 0.3
    v, g = fg(x, d, p)
    eps = 1e-6
    gnum = np.zeros_like(g)
    for i in range(len(x)):
        xp = x.copy(); xm = x.copy(); xp[i] += eps; xm[i] -= eps
        gnum[i] = (fg(xp, d, p)[0] - fg(xm, d, p)[0]) / (2 * eps)
    return float(np.max(np.abs(g - gnum))), float(np.max(np.abs(g)))


def optimize(d, p, nstarts=40, seed=0, maxiter=1500):
    rng = np.random.default_rng(seed)
    nv = 2 * NS * d * d
    starts = [np.zeros(nv)]
    # random
    for _ in range(nstarts):
        sc = rng.choice([0.01, 0.05, 0.15, 0.3, 0.6, 1.0, 2.0])
        starts.append(rng.normal(size=nv) * sc)
    # a few sparse/one-block seeds and Fourier-clique-like seeds
    for _ in range(max(2, nstarts // 8)):
        k = rng.integers(1, 6)
        idx = rng.choice(NS, size=k, replace=False)
        full = np.zeros((NS, d, d), dtype=complex)
        full[idx] = rng.normal(size=(k, d, d)) + 1j * rng.normal(size=(k, d, d))
        starts.append(np.concatenate([full.real.ravel(), full.imag.ravel()]))
    best = (float("inf"), None, None)
    for si, x0 in enumerate(starts):
        res = minimize(lambda x: fg(x, d, p), x0, jac=True, method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-15, gtol=1e-10))
        B = (res.x[:NS * d * d] + 1j * res.x[NS * d * d:]).reshape(NS, d, d)
        v = value(B, d, p)
        if v < best[0]:
            best = (v, res.x.copy(), B.copy())
    return best


def main():
    # CLI: d p nstarts time? Simple JSON output to stdout.
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    out = {"theta_Q": THETA_Q, "d": d, "degree": int(np.sum(CHARS[0] != 0))}
    out["grad_check"] = check_grad(d, 0.5)
    ps = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9]
    res = {}
    for p in ps:
        v, x, B = optimize(d, p, nstarts=int(sys.argv[2]) if len(sys.argv) > 2 else 30, seed=int(1000*p) + 17*d)
        res[str(p)] = {"best": float(v), "theta_Q": THETA_Q, "ratio": float(v/THETA_Q), "below_theta": bool(v < THETA_Q)}
        print(f"d={d} p={p}: best={v:.8f} theta={THETA_Q:.8f} ratio={v/THETA_Q:.6f} below={v<THETA_Q}", file=sys.stderr, flush=True)
    out["results"] = res
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
