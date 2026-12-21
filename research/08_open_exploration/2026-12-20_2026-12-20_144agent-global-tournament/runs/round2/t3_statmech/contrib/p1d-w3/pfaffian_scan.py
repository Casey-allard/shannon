#!/usr/bin/env python3
"""Pfaffian / fermionic monomer-dimer gadget scan + quadratic spectral determinant scan."""
from __future__ import annotations

import contextlib
import io
import math
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    import explore_r2 as E
import monomer_dimer as MD

NVERT = {k: len(E.SPEC[k]) for k in E.KEYS}
ADJ_ALL = {k: MD.build_adj(k) for k in E.KEYS}


def pfaffian_logabs(k, s):
    """log |Pf(S)| of the 2n x 2n duplicated gadget: dimer pairs (v0,v1) weight 1,
    for each edge u<v: (u0,v0) and (u1,v1) weight s.  Kbar_m gives Pf=1."""
    A = ADJ_ALL[k]
    n = A.shape[0]
    if n == 0:
        return 0.0
    S = np.zeros((2 * n, 2 * n), dtype=float)
    for v in range(n):
        S[2 * v, 2 * v + 1] = 1.0
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v]:
                S[2 * u, 2 * v] = s
                S[2 * u + 1, 2 * v + 1] = s
    S = S - S.T
    sign, logabsdet = np.linalg.slogdet(S)
    if sign == 0:
        return float("-inf")
    return 0.5 * logabsdet


def summarize(name, records):
    zero = [r for r in records if not r[2]]
    only_c7 = [r for r in records if r[2] == ["gate3.C7"]]
    c7_below = [r for r in records if "gate3.C7" not in r[2]]
    print(f"\n=== {name} === total={len(records)} zero_fails={len(zero)} only_C7_fail={len(only_c7)} C7_below_theta={len(c7_below)}")
    if zero:
        for p, v, f in zero[:10]:
            print("  *** ZERO FAILS", p, "C7=%.8f Cbar7=%.8f C5=%.8f" % (v["C7"], v["Cbar7"], v["C5"]))
    if only_c7:
        best = min(only_c7, key=lambda r: r[1]["C7"])
        print("  only-C7-fail min C7=%.6f at %s (theta=%.6f)" % (best[1]["C7"], best[0], E.THETA7))
    for p, v, f in sorted(records, key=lambda r: (len(r[2]), r[1]["C7"]))[:6]:
        print("  fails n=%d %s C7=%.5f Cbar7=%.5f C5=%.5f fails=%s" % (len(f), p, v["C7"], v["Cbar7"], v["C5"], f))


def scan_pfaffian():
    recs = []
    ss = list(np.linspace(0.02, 1.0, 50)) + list(np.linspace(1.0, 4.0, 40)) + list(np.linspace(-1.0, -0.02, 40))
    betas = list(np.linspace(-1.0, 1.0, 81)) + [1.5, 2.0, -1.5, -2.0]
    for s in ss:
        lp = {}
        ok = True
        for k in E.KEYS:
            z = pfaffian_logabs(k, s)
            if not math.isfinite(z):
                ok = False
                break
            lp[k] = z
        if not ok:
            continue
        for beta in betas:
            if abs(beta) < 1e-12:
                continue
            v = {k: NVERT[k] + beta * lp[k] for k in E.KEYS}
            recs.append((f"s={s:.4f},beta={beta:.3f}", v, E.gate_report(v)))
    summarize("Pfaffian duplicated monomer-dimer gadget phi=n+beta ln|Pf|", recs)
    # print sample log abs Pf at s=0.5
    print("sample ln|Pf| at s=0.5:", {k: round(pfaffian_logabs(k, 0.5), 4) for k in E.KEYS})


def scan_quadratic():
    recs = []
    for a in [0.5, 2.0, 3.0, 1.5]:
        for b in [-1.5, -1.0, -0.8, -0.6, -0.4, -0.2, 0.2, 0.4, 0.6, 0.8, 1.0, 1.5]:
            for c in [-0.6, -0.4, -0.3, -0.2, -0.1, 0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.6]:
                def fn(k, a=a, b=b, c=c):
                    vals = a + b * E.SPEC[k] + c * E.SPEC[k] ** 2
                    if np.any(vals <= 1e-14):
                        return float("nan")
                    return float(np.sum(np.log(vals))) / math.log(a)
                v = {}
                ok = True
                for k in E.KEYS:
                    val = fn(k)
                    if not math.isfinite(val):
                        ok = False
                        break
                    v[k] = val
                if ok:
                    recs.append((f"a={a},b={b},c={c}", v, E.gate_report(v)))
    summarize("quadratic spectral determinant sum ln(a+b l+c l^2)/ln a", recs)


if __name__ == "__main__":
    scan_pfaffian()
    scan_quadratic()
