#!/usr/bin/env python3
# conjecturer check: recompute E, Theta, Phi, C1 at the n=5 plateaus and the n=3 33-code branch.
# (a) confirms lc-proof/m1-lc table values; (b) corrects FP-2 to Phi_n >= E_q[a].
import json, numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parents[2]
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1.0
W = np.eye(7) + 0.60 * A7

def digits(S, n):
    S = np.asarray(S, dtype=np.int64)
    return np.stack([(S // (7 ** i)) % 7 for i in range(n)], axis=1)

def evaluate(S, w, n, s=0.60):
    w = np.asarray(w, dtype=float); w = w / w.sum()
    D = digits(S, n)
    aa = np.zeros((len(S), len(S)))
    wp = np.ones((len(S), len(S)))
    Ws = np.eye(7) + s * A7
    for j in range(n):
        d = D[:, j]
        aa += A7[np.ix_(d, d)]
        wp *= Ws[np.ix_(d, d)]
    m = float(w @ wp @ w)
    q = np.outer(w, w) * wp / m
    E = float((q * aa).sum())
    h = (q * aa).sum(1) / w
    Vh = float(w @ ((h - E) ** 2))
    Var = float((q * (aa - E) ** 2).sum())
    Theta = 2 * Vh - (Var - E)
    K = w[None, :] * wp / m
    sq = np.sqrt(w)
    L = sq[:, None] * K / sq[None, :]; L = (L + L.T) / 2
    ev, V = np.linalg.eigh(L)
    c = V.T @ (sq * (h - E))
    mask = ev > 1e-14
    phi = 2 * float(np.sum(c[mask] ** 2 / ev[mask])) - (Var - E)
    Kuu = float((sq * (h - E)) @ L @ (sq * (h - E)))
    C1 = Theta + 2 * (Vh - Kuu)
    return dict(n=n, s=s, support=int(len(S)), m=m, E=E, Vh=Vh, Var=Var, Theta=Theta,
                Phi=phi, Phi_minus_E=phi - E, C1=C1, C1_over_Theta=C1 / Theta,
                C1_ge_0=bool(C1 >= 0), Phi_ge_E=bool(phi >= E))

def main():
    out = {}
    for name in ['dir1', 'sparse500']:
        b = RESEARCH / '07_mechanism_campaigns/operation_c7_crash' / 'phase3' / 'm1-sp5'
        S = np.load(b / ('sp5_locmin_' + name + '_S.npy'))
        w = np.load(b / ('sp5_locmin_' + name + '.npy'))
        out['n5_' + name] = evaluate(S, w, 5, 0.60)
    p = np.load(HERE / 'rt2_code33_0.600.npy')
    S = np.nonzero(p > 0)[0]
    out['n3_code33_0.600'] = evaluate(S, p[S], 3, 0.600)
    print(json.dumps(out, indent=2))
    (HERE / 'conjecturer_check_out.json').write_text(json.dumps(out, indent=2) + '\n')

if __name__ == '__main__':
    main()