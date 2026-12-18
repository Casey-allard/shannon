#!/usr/bin/env python3
"""Wedge D / D3 : spectral + pair-type tomography of record independent sets in C_7^{⊠d}.

Exact identity (Delsarte/Lovasz dual w = (1, a, a) on {0,±1}, a = 1/(2cos(pi/7)), w_hat(±3)=0):
    1 - |S|/theta^d = sum_{k in {0,±1,±2}^d \\ 0} mu_S(k) * prod_i w_hat(k_i),
    mu_S(k) = |1_S^(k)|^2 / (7^d |S|),   w_hat = (1+1/c, 1+cos(2pi/7)/c, 1+cos(4pi/7)/c, 0),  c = cos(pi/7).
Product extremal (LP optimum): mu* = (p0 delta_0 + (1-p0)/2 (delta_3+delta_-3))^{⊗d}, p0 = c/(1+c);
pair autocorrelation g*(x) = prod g1(x_i), g1 = (1, 0, 0.8019, 0.3568) on |x_i| = 0,1,2,3.
Outputs leakage by Fourier type (n0,n1,n2) [n3 = 0 types], n3-distribution vs Binomial, and pair-type stats.
Run: PYTHONDONTWRITEBYTECODE=1 python3 d3_tomography.py
"""
import json, time, itertools, os
from math import comb, cos, pi
import numpy as np

SEEDS = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/"
FILES = {4: "seed_d4_108.txt", 5: "seed_d5_367.txt", 6: "seed_d6_1109.txt", 7: "seed_d7_3686.txt"}
c = cos(pi / 7)
TH = 7 * c / (1 + c)
WHAT = np.array([1 + 1 / c, 1 + cos(2 * pi / 7) / c, 1 + cos(4 * pi / 7) / c, 0.0])  # by |k| = 0,1,2,3
P0 = c / (1 + c)
G1 = np.array([1.0, 0.0, P0 + (1 - P0) * cos(2 * pi * 3 * 2 / 7), P0 + (1 - P0) * cos(2 * pi * 3 * 3 / 7)])
ABS = np.array([0, 1, 2, 3, 3, 2, 1])


def load(d):
    S = np.loadtxt(os.path.join(SEEDS, FILES[d]), dtype=int).reshape(-1, d) % 7
    return S


def check_independent(S):
    D = (S[:, None, :] - S[None, :, :]) % 7
    close = np.all(np.isin(D, [0, 1, 6]), axis=2)
    np.fill_diagonal(close, False)
    return not close.any(), len({tuple(r) for r in S}) == len(S)


def type_index(d):
    """For every k in Z_7^d (C-order), counts (n0,n1,n2,n3) of |k_i|."""
    grids = np.meshgrid(*[ABS] * d, indexing="ij")
    cnt = np.stack([sum((g == a).astype(np.int8) for g in grids) for a in range(4)], axis=-1)
    return cnt.reshape(-1, 4)


def tomography(S, d):
    n = len(S)
    f = np.zeros((7,) * d)
    f[tuple(S.T)] = 1.0
    F = np.fft.fftn(f)
    P = (np.abs(F) ** 2).reshape(-1)
    mu = P / (7 ** d * n)
    T = type_index(d)
    What = np.prod(WHAT[None, :] ** T, axis=1) if False else np.prod(np.where(T > 0, WHAT[None, :] ** T, 1.0), axis=1)
    nonZ = (T[:, 3] == 0)
    nonZ[0] = False
    leak = float(np.sum(mu[nonZ] * What[nonZ]))
    deficiency = 1 - n / TH ** d
    by_type = {}
    for t in {tuple(x) for x in T[nonZ]}:
        m = np.all(T == np.array(t), axis=1)
        by_type[str(t[:3])] = dict(mass=float(mu[m].sum()), leak=float((mu[m] * What[m]).sum()))
    top = sorted(by_type.items(), key=lambda kv: -kv[1]["leak"])[:6]
    n3 = {j: float(mu[T[:, 3] == j].sum()) for j in range(d + 1)}
    n3_star = {j: comb(d, j) * P0 ** (d - j) * (1 - P0) ** j for j in range(d + 1)}
    # pair autocorrelation g(x) = |S ∩ (S+x)| via inverse FFT, aggregated by difference type
    g = np.real(np.fft.ifftn(np.abs(F) ** 2)).reshape(-1)
    g = np.rint(g).astype(np.int64)
    pairs_total = n * (n - 1)
    defect = int(g[(T[:, 1] > 0)].sum())  # ordered pairs with some coordinate difference ±1
    # per-coordinate marginal of |x_i| over ordered distinct pairs
    marg = np.zeros(4)
    for a in range(4):
        marg[a] = float((g * T[:, a]).sum() - n * d * (a == 0))
    marg /= pairs_total * d
    gstar = G1 * np.array([1, 2, 2, 2])
    gstar_marg = gstar / gstar.sum()
    # ideal product pair distribution is defined with x=0 removed; per-coordinate marginal approx gstar_marg
    return dict(d=d, size=n, ratio=n / TH ** d, deficiency=deficiency, leakage=leak,
                identity_err=abs(deficiency - leak), top_leak_types=top, n3_mass=n3, n3_binomial=n3_star,
                mean_n3=float(sum(j * v for j, v in n3.items()) / sum(n3.values())),
                mean_n3_star=d * (1 - P0), mu0=float(mu[0]),
                pair_defect_frac=defect / pairs_total,
                pair_marg_abs=marg.tolist(), ideal_marg_abs=gstar_marg.tolist(),
                r2_over_r3=float(marg[2] / marg[3]), r2_over_r3_ideal=float(G1[2] / G1[3]))


if __name__ == "__main__":
    t0 = time.time()
    out = []
    for d in sorted(FILES):
        S = load(d)
        ok, distinct = check_independent(S) if d <= 6 else (None, None)
        if d == 7:  # chunked independence check
            ok = True
            for i in range(0, len(S), 256):
                D = (S[i:i + 256, None, :] - S[None, :, :]) % 7
                close = np.all(np.isin(D, [0, 1, 6]), axis=2)
                for a in range(close.shape[0]):
                    close[a, i + a] = False
                ok &= not close.any()
            distinct = len({tuple(r) for r in S}) == len(S)
        res = tomography(S, d)
        res["independent"], res["distinct"] = bool(ok), bool(distinct)
        out.append(res)
        print("d=%d |S|=%d indep=%s ratio |S|/theta^d=%.4f  deficiency=%.6f leakage=%.6f (err %.1e)" % (
            d, res["size"], ok, res["ratio"], res["deficiency"], res["leakage"], res["identity_err"]))
        print("   top leakage types (n0,n1,n2):", [(k, round(v["leak"], 4), round(v["mass"], 5)) for k, v in res["top_leak_types"]])
        print("   mean n3 = %.3f (product extremal %.3f);  pair defect frac (some coord ±1) = %.4f" % (
            res["mean_n3"], res["mean_n3_star"], res["pair_defect_frac"]))
        print("   per-coord |x| marginal over pairs:", np.round(res["pair_marg_abs"], 4), " ideal:", np.round(res["ideal_marg_abs"], 4),
              " r2/r3 = %.3f (ideal %.3f)" % (res["r2_over_r3"], res["r2_over_r3_ideal"]), flush=True)
    with open(__file__.replace(".py", "_out.json"), "w") as fh:
        json.dump(dict(rows=out, elapsed_s=time.time() - t0), fh, indent=1)
    print("elapsed %.1fs" % (time.time() - t0))
