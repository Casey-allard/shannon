"""Exploratory: is the tilted ZONE-graph tail ϑ_{w s^l}(G_a)^{m/a}/s^{L+1} much smaller than the word
Chernoff ϑ(Γ_s)^m/s^{L+1}?  (Valid by Lemma Q + Theorem U2 with level-tilted weights.)
usage: u_tilt_test.py BASE a s1,s2,...   (all levels of G_a, CLARABEL if small else admm2)"""
import sys, math, warnings
from fractions import Fraction
import numpy as np
from u_patterns import base, build, dominate
from u_theta import theta_cvx, theta_admm2

warnings.simplefilter("ignore")
bn, a = sys.argv[1], int(sys.argv[2])
B = base(bn)
pats, wts, A, cnt = build(B, a, a)
k = len(B["let"]); Ab = B["conf"].copy(); np.fill_diagonal(Ab, False)
for s in [float(x) for x in sys.argv[3].split(",")]:
    wt = [w * (Fraction(s).limit_denominator(1000) ** l) for (l, p), w in zip(pats, wts)]
    keep = dominate(wt, A); Ar = A[np.ix_(keep, keep)]; wr = [wt[i] for i in keep]
    wm = max(wr); wn = np.array([float(x / wm) for x in wr])
    if len(wn) <= 120:
        _, th, _, _ = theta_cvx(wn, Ar)
    else:
        th, _, _, _ = theta_admm2(wn, Ar, tol=1e-6, tmax=900)
    za = float(th * wm) ** (1.0 / a)
    wb = np.array([B["w"][i] * (s if i in B["light"] else 1) for i in range(k)], float)
    zb = theta_cvx(wb, Ab)[1]
    print(f"{bn} a={a} s={s}: n={len(wn)} theta_tilt(G_a)^(1/a)={za:.6f}  theta(Gamma_s)={zb:.6f}  ratio={za/zb:.6f}", flush=True)
