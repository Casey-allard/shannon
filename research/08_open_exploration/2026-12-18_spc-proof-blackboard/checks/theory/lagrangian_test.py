#!/usr/bin/env python3
"""Theory seat: Lagrangian (weak-duality) bound on the conflict over-dispersion below the product line.

C1 = R - D_o  with  R = 4 Var_p(h) - 2 <u,Ku>_p  (three-point; R >= 2 Var_p(h) >= 0)  and
D_o = Var_q(a) - E_q(a) = L - E^2,  L = E_q[a(a-1)] = s^2 p'W''p / p'Wp,  E = s p'W'p / p'Wp   (two-point).
Lemma (proved, elementary): for lam > 0, e0 real, let M = W - lam (s^2 W'' - 2 e0 s W') (entries s^a [1 - lam a (a - 1 - 2 e0)])
and mu(lam, e0) = min over the simplex of p'Mp.  If mu > 0, every p in the simplex with p'Wp <= T satisfies
      D_o(p) <= B(lam, e0) := (1 - mu/T)/lam + e0^2.
(Proof: p'Mp = m (1 - lam (L - 2 e0 E)) >= mu, m <= T gives L - 2 e0 E <= (1 - mu/T)/lam, and L - E^2 <= L - 2 e0 E + e0^2.)
Here mu is estimated by multistart projected gradient + active-set KKT refinement, so B is a NUMERICAL estimate and, if a lower
mu exists, the true bound is larger. The test asks whether min B lies below the R-floor of known below-T points.
Usage: lagrangian_test.py out.json [s] [lam,lam,...] [e0,e0,...]
"""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'lagrangian_out.json')
s = float(sys.argv[2]) if len(sys.argv) > 2 else 0.6
HERE = Path(__file__).resolve().parent
SPC = HERE.parents[2] / '2026-12-18_subproduct-c1-conjecture' / 'checks'
rng = np.random.default_rng(7)
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W2 = np.kron(W1, W1)
W = np.kron(W1, W2)
ONES = np.ones((7, 7))
ADJ = np.array([np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES), A7 if k == 2 else ONES) for k in range(3)])
AA = ADJ.sum(0) * (W > 0)                                    # conflict count a(x,y) on compatible pairs


def kkt(S, Wm, N=343, maxit=400):
    S = set(S)
    for _ in range(maxit):
        if not S:
            return None
        idx = np.array(sorted(S))
        try:
            z = np.linalg.solve(Wm[np.ix_(idx, idx)], np.ones(len(idx)))
        except np.linalg.LinAlgError:
            return None
        if z.sum() <= 0:
            return None
        ps, m = z / z.sum(), 1 / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(N)
        full[idx] = np.maximum(ps, 0)
        sl = Wm @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, tuple(idx.tolist())
    return None


def m1_value():
    best = np.inf
    for r in range(1, 8):
        for S_ in itertools.combinations(range(7), r):
            r_ = kkt(S_, W1, 7)
            if r_ is not None:
                best = min(best, r_[1])
    return best


S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
T = m1_value() * kkt(S20, W2, 49)[1]


def stats(p):
    S = np.flatnonzero(p > 0)
    ps = p[S]
    Ws = W[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    a = AA[np.ix_(S, S)]
    E = (Q * a).sum()
    L = (Q * a * (a - 1)).sum()
    h = (Ws * a) @ ps / m
    u = h - E
    Vh = (ps * u * u).sum()
    Kuu = (ps * u * ((Ws * ps[None, :] / m) @ u)).sum()
    R = 4 * Vh - 2 * Kuu
    Do = L - E * E
    return {'m_over_T': float(m / T), 'E': float(E), 'L': float(L), 'D_o': float(Do), 'R': float(R), 'C1': float(R - Do), 'k': len(S)}


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(P, M, iters):
    Lc = 2 * np.abs(M).sum(1).max()
    x, y, t = P.copy(), P.copy(), np.ones(len(P))
    fx = ((x @ M) * x).sum(axis=1)
    for _ in range(iters):
        xn = proj(y - (2 / Lc) * (y @ M))
        fn = ((xn @ M) * xn).sum(axis=1)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        bad = fn > fx
        y = np.where(bad[:, None], xn, xn + ((t - 1) / tn)[:, None] * (xn - x))
        t = np.where(bad, 1.0, tn)
        x, fx = xn, fn
    return x


S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
t0 = time.time()
# --- known points: R and D_o
known = {'pstar_S87': kkt(S87, W)[0], 'witness_S62': kkt(S62, W)[0]}
if abs(s - 0.6) < 1e-12:
    for k_, e in enumerate(json.loads((SPC / 'spc2_out.json').read_text())['sub']):
        known['subT_end_%02d' % k_] = kkt(e['end_support'], W)[0]
    ls = HERE / 'lemma_split_s0600.json'
    if ls.exists():
        for k_, e in enumerate(json.loads(ls.read_text())['adv']):
            known['adv_%s_%02d' % (e['key'], k_)] = kkt(e['end_support'], W)[0]
kstats = {k: stats(p) for k, p in known.items()}
below = [v for v in kstats.values() if v['m_over_T'] <= 1]
summary_known = {'n_below': len(below), 'max_D_o_below': max(v['D_o'] for v in below), 'min_R_below': min(v['R'] for v in below),
                 'witness': kstats['witness_S62'], 'pstar': kstats['pstar_S87']}
print('known below-T points: %d, max D_o %.4f, min R %.4f; witness D_o %.4f R %.4f; p* D_o %.4f R %.4f' % (
    len(below), summary_known['max_D_o_below'], summary_known['min_R_below'], kstats['witness_S62']['D_o'],
    kstats['witness_S62']['R'], kstats['pstar_S87']['D_o'], kstats['pstar_S87']['R']), flush=True)

# --- Lagrangian bounds
seeds = [known['pstar_S87'], known['witness_S62']]
grid = []
LAMS = [float(v) for v in sys.argv[3].split(',')] if len(sys.argv) > 3 else [0.05, 0.1, 0.15, 0.2, 0.25]
E0S = [float(v) for v in sys.argv[4].split(',')] if len(sys.argv) > 4 else [0.3, 0.4, 0.5]
for lam in LAMS:
    for e0 in E0S:
        coef = 1 - lam * AA * (AA - 1 - 2 * e0)
        M = W * coef
        starts = [rng.dirichlet(np.ones(343), 384)]
        Rr = np.zeros((384, 343))
        for b in range(384):
            Rr[b, rng.choice(343, rng.integers(40, 141), replace=False)] = 1
        starts.append(Rr / Rr.sum(1, keepdims=True))
        for sd in seeds:
            Kk = sd[None, :] * np.exp(rng.uniform(0.3, 2.0, (256, 1)) * rng.standard_normal((256, 343))) \
                + rng.uniform(0, 3e-3, (256, 1)) * (rng.random((256, 343)) < 0.06)
            starts.append(Kk / Kk.sum(1, keepdims=True))
        P = fista(np.vstack(starts), M, 2500)
        vals = ((P @ M) * P).sum(1)
        best_mu, best_p = np.inf, None
        for i in np.argsort(vals)[:40]:
            r = kkt(np.flatnonzero(P[i] > 1e-9), M)
            if r is not None and r[1] < best_mu:
                best_mu, best_p = r[1], r[0]
        bound = (1 - best_mu / T) / lam + e0 * e0 if best_mu > 0 else float('inf')
        st = stats(best_p)
        rec = {'lam': lam, 'e0': e0, 'mu': float(best_mu), 'mu_over_T': float(best_mu / T), 'bound_D_o': float(bound),
               'argmin_stats': st, 'min_coef': float(coef[W > 0].min())}
        grid.append(rec)
        print('lam=%.2f e0=%.2f: mu/T=%.6f  bound on D_o below T: %.4f   (argmin: m/T=%.4f D_o=%.4f E=%.3f |S|=%d)  %.0fs' % (
            lam, e0, best_mu / T, bound, st['m_over_T'], st['D_o'], st['E'], st['k'], time.time() - t0), flush=True)
best = min(grid, key=lambda r: r['bound_D_o'])
res = {'s': s, 'T': T, 'known_summary': summary_known, 'known': kstats, 'grid': grid, 'best_bound_D_o': best}
OUT.write_text(json.dumps(res, indent=1) + '\n')
print('BEST numerical Lagrangian bound: D_o <= %.4f below T (lam=%.2f, e0=%.2f); known below-T: max D_o %.4f, min R %.4f' % (
    best['bound_D_o'], best['lam'], best['e0'], summary_known['max_D_o_below'], summary_known['min_R_below']), flush=True)
