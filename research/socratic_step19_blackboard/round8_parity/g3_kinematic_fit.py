"""Seat gamma, check 3: is the code -> Las2 change of the pair function at n=3 the kinematic effect of losing R-mass?
c(D) = y2(D)/y1 = density of partners at difference D seen from a point.  Delta(D) = c_Las2(D) - c_codes(D).
Model K: Delta(D) = -eps * kappa_n(D) + s * c_codes(D),  kappa = kernel of the projector onto R u {0}
          (per coordinate: delta_0 - (2/7) cos(6 pi d/7)); s = uniform rescaling (more points).
Reads g2_y2_vs_flat.json (written by g2_y2_vs_flat.py). numpy only."""
import json, numpy as np
c1 = np.cos(np.pi / 7); th = 7 * c1 / (1 + c1); r1 = th / 7
eta1 = {0: 1.0, 1: 1.0, 2: 1 - (c1 + np.cos(2 * np.pi / 7)) / c1, 3: 1 - (c1 - np.cos(3 * np.pi / 7)) / c1}
kap1 = {d: (1.0 if d == 0 else 0.0) - (2 / 7) * np.cos(6 * np.pi * d / 7) for d in range(4)}
dat = json.loads(__import__("pathlib").Path("g2_y2_vs_flat.json").read_text())
for n, Mc in ((2, 10), (3, 33)):
    N = 7 ** n; rows = dat[str(n)]["rows"]; val = dat[str(n)]["val"]
    T = [tuple(r[0]) for r in rows]; nv = np.array([r[2] for r in rows]); f = np.array([r[3] for r in rows])
    cc = np.array([r[4] for r in rows]) * (Mc / N) * f; cl = np.array([r[5] for r in rows]) * (val / N) * f
    kap = np.array([np.prod([kap1[d] for d in t]) for t in T])
    assert abs((nv * cc).sum() - (Mc - 1)) < 1e-6, (nv * cc).sum()
    print(f"\nn={n}: partners per point  codes {np.dot(nv, cc):.4f} (=M-1)   Las2 {np.dot(nv, cl):.4f} (val-1 = {val-1:.4f})")
    # R-mass share = (5/7)^n (1 + sum kappa c /(5/7)^n ...) : check
    for nm, c, M in (("codes", cc, Mc), ("Las2", cl, val)):
        Rshare = (5 / 7) ** n + np.dot(nv, kap * c)      # = (mass on R u {0}) / (7^n y1)
        print(f"   {nm}: mass share on R u {{0}} = {Rshare:.4f}; zero-freq share = {M/N:.4f}; R share = {Rshare - M/N:.4f}")
    d = cl - cc; w = nv.astype(float)
    A = np.stack([-kap, cc], 1); W = np.sqrt(w)[:, None]
    sol, *_ = np.linalg.lstsq(A * W, d * W[:, 0], rcond=None)
    fit = A @ sol; r2 = 1 - (w * (d - fit) ** 2).sum() / (w * (d - np.average(d, weights=w)) ** 2).sum()
    A0 = cc[:, None]; s0, *_ = np.linalg.lstsq(A0 * W, d * W[:, 0], rcond=None)
    r2_0 = 1 - (w * (d - A0 @ s0) ** 2).sum() / (w * (d - np.average(d, weights=w)) ** 2).sum()
    print(f"   fit Delta = -eps*kappa + s*c_codes : eps={sol[0]:.5f} s={sol[1]:.4f}  weighted R^2={r2:.3f}   (rescaling alone: R^2={r2_0:.3f})")
    print("   type        #vec   kappa_n      Delta        fit       resid/|Delta|")
    for t, k, dd, ff, m in zip(T, kap, d, fit, nv):
        print(f"   {str(t):12s} {int(m):4d}  {k:+.5f}   {dd:+.5f}   {ff:+.5f}   {(dd-ff)/abs(dd) if dd else 0:+.2f}")
