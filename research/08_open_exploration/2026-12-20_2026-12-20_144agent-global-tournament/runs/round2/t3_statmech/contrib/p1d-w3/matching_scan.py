#!/usr/bin/env python3
"""Scan matching-polynomial / signed monomer-dimer functionals for a v6 pass."""
from __future__ import annotations

import contextlib
import io
import math
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    import explore_r2 as E
import monomer_dimer as MD

SMALL = [k for k in MD.KEYS if k not in ("C5_sq", "C7_sq", "C7_x_Cbar7")]
ADJ_SMALL = {k: MD.build_adj(k) for k in SMALL}
NVERT = {k: len(E.SPEC[k]) for k in E.KEYS}


def Mval(k, z):
    if k in ADJ_SMALL:
        return MD.md_direct(ADJ_SMALL[k], z)
    return MD.md_product(k, z)


def gate_report(v):
    return E.gate_report(v)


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
    # cheapest fail count
    bestc = sorted(records, key=lambda r: (len(r[2]), r[1]["C7"]))[:5]
    for p, v, f in bestc:
        print("  fewest fails n=%d %s C7=%.5f Cbar7=%.5f C5=%.5f fails=%s" % (len(f), p, v["C7"], v["Cbar7"], v["C5"], f))


def scan_matching_poly():
    recs = []
    xs = list(np.linspace(1.001, 2.0, 500)) + list(np.linspace(2.0, 15.0, 1300))
    for x in xs:
        z = -1.0 / (x * x)
        v = {}
        ok = True
        for k in E.KEYS:
            m = Mval(k, z)
            mu = (x ** NVERT[k]) * m
            if abs(mu) < 1e-12:
                ok = False
                break
            v[k] = math.log(abs(mu)) / math.log(x)
        if not ok:
            continue
        recs.append((f"x={x:.5f}", v, gate_report(v)))
    summarize("matching polynomial phi=ln|mu_G(x)|/ln x", recs)
    return recs


def scan_signed_md(recs_out=None):
    recs = []
    zs = list(np.linspace(-0.99, -0.01, 120)) + list(np.linspace(-3.0, -1.01, 60)) + list(np.linspace(0.01, 2.0, 60))
    betas = list(np.linspace(-2.0, 2.0, 161))
    for z in zs:
        Mz = {}
        ok = True
        for k in E.KEYS:
            m = Mval(k, z)
            if abs(m) < 1e-14:
                ok = False
                break
            Mz[k] = m
        if not ok:
            continue
        lnabs = {k: math.log(abs(Mz[k])) for k in E.KEYS}
        for beta in betas:
            if abs(beta) < 1e-9:
                # phi = n -> C7=7>theta
                pass
            v = {k: NVERT[k] + beta * lnabs[k] for k in E.KEYS}
            recs.append((f"z={z:.4f},beta={beta:.3f}", v, gate_report(v)))
    summarize("signed monomer-dimer phi=n + beta*ln|M_G(z)|", recs)
    return recs


if __name__ == "__main__":
    r1 = scan_matching_poly()
    r2 = scan_signed_md()
