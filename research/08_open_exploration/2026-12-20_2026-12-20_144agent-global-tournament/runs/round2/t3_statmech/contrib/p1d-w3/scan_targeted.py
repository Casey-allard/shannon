#!/usr/bin/env python3
"""Targeted scan: can any elementary signed/spectral functional pass everything except C7, and is C7 below theta?"""
from __future__ import annotations

import contextlib
import io
import math
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    import explore_r2 as E


def summarize(name, records):
    """records: list of (params_str, v, fails)."""
    only_c7 = [r for r in records if r[2] == ["gate3.C7"]]
    c7_below = [r for r in records if "gate3.C7" not in r[2]]
    zero = [r for r in records if len(r[2]) == 0]
    print(f"\n=== {name} === total={len(records)} zero_fails={len(zero)} only_C7_fail={len(only_c7)} C7_below_theta={len(c7_below)}")
    if only_c7:
        # minimum C7 among those passing every other check
        best = min(only_c7, key=lambda r: r[1]["C7"])
        print("  only-C7-fail: min C7 = %.6f at %s (theta=%.6f, margin_above=%.6f)" % (best[1]["C7"], best[0], E.THETA7, best[1]["C7"] - E.THETA7))
    if c7_below:
        print("  C7<theta cases (other fails):")
        for p, v, fails in c7_below[:10]:
            print("    ", p, "C7=%.6f" % v["C7"], "Cbar7=%.6f" % v["Cbar7"], "C5=%.6f" % v["C5"], "fails=", fails)
    # closest to feasible in the sense of count of fails, then C7 margin
    if zero:
        for p, v, fails in zero:
            print("  *** ZERO FAILS:", p, "C7=%.6f Cbar7=%.6f C5=%.6f" % (v["C7"], v["Cbar7"], v["C5"]))


def eval_spec(fn):
    v = {k: fn(k) for k in E.KEYS}
    if any((not math.isfinite(x)) for x in v.values()):
        return None, None
    return v, E.gate_report(v)


def scan():
    recs = []
    # Family C: det mass
    for s in [1.0, -1.0, 0.5, -0.5, 1.5, -1.5, 2.0, -2.0, 3.0, -3.0, 0.25, -0.25]:
        for x in np.linspace(1.001, 30.0, 6000):
            def fn(k):
                prod = np.prod(x - s * E.SPEC[k])
                if abs(prod) < 1e-300:
                    return float("nan")
                return math.log(abs(prod)) / math.log(x)
            v, fails = eval_spec(fn)
            if v: recs.append((f"s={s},x={x:.5f}", v, fails))
    summarize("det mass phi=ln|det(xI-sA)|/ln x", recs)

    # Family D: ihara
    recs = []
    for t in [0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]:
        umax = 0.995 / math.sqrt(t)
        for u in np.linspace(0.002, umax, 1500):
            if abs(1 - u * u * t) < 1e-9:
                continue
            denom = math.log(abs(1 - u * u * t))
            def fn(k):
                d = E.DEG[k]
                n = len(d)
                if n == 0:
                    return 0.0
                if np.allclose(d, d[0]):
                    gap = 1.0 + u * u * (d[0] - t)
                    vals = gap - u * E.SPEC[k]
                    if np.any(np.abs(vals) < 1e-300):
                        return float("nan")
                    return float(np.sum(np.log(np.abs(vals)))) / denom
                M = np.eye(n) - u * E.ADJ[k] + u * u * np.diag(d - t)
                sign, logdet = np.linalg.slogdet(M)
                return logdet / denom if sign != 0 else float("nan")
            v, fails = eval_spec(fn)
            if v: recs.append((f"t={t},u={u:.5f}", v, fails))
    summarize("generalized Ihara zeta", recs)

    # Family E: vertex + det
    recs = []
    for s in [-0.99, -0.95, -0.9, -0.8, -0.7, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1, 0.1, 0.2, 0.3, 0.5, 0.8, 0.95]:
        for alpha in np.linspace(-5.0, 5.0, 2001):
            if abs(alpha) < 1e-9:
                continue
            def fn(k):
                prod = np.prod(1 + s * E.SPEC[k])
                if abs(prod) < 1e-300 or prod < 0:
                    return float("nan")
                return len(E.SPEC[k]) + alpha * math.log(prod)
            v, fails = eval_spec(fn)
            if v: recs.append((f"s={s},a={alpha:.4f}", v, fails))
    summarize("vertex count + alpha ln det(I+sA)", recs)

    # Family A/B complex and negative fugacity (fast, scan all)
    recs = []
    rs = list(np.linspace(0.005, 3.0, 80)) + list(np.linspace(3.0, 30.0, 30))
    for r in rs:
        for th in np.linspace(0, 2 * math.pi, 72, endpoint=False):
            z = r * complex(math.cos(th), math.sin(th))
            denom = math.log(abs(1 + z))
            if abs(denom) < 1e-8:
                continue
            if abs(1 + z) >= 1 and False:
                pass
            def fn(k):
                val = E.ind_val(E.POLYS[k], z)
                if abs(val) < 1e-300:
                    return float("nan")
                return math.log(abs(val)) / denom
            v, fails = eval_spec(fn)
            if v: recs.append((f"z={r:.4f}*e^(i{th:.3f})", v, fails))
    summarize("complex fugacity independence polynomial", recs)

    # Family F: general quadratic spectral determinant phi = sum ln|a + b lam + c lam^2| / ln|a|
    recs = []
    for b in [-1.0, -0.8, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0]:
        for c in [-0.6, -0.4, -0.3, -0.2, -0.1, 0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.6]:
            a = 1.0
            def fn(k, b=b, c=c, a=a):
                vals = a + b * E.SPEC[k] + c * E.SPEC[k] ** 2
                if np.any(np.abs(vals) < 1e-300) or np.any(vals < 0):
                    return float("nan")
                return float(np.sum(np.log(vals))) / math.log(abs(a))
            v, fails = eval_spec(fn)
            if v: recs.append((f"b={b},c={c}", v, fails))
    summarize("quadratic spectral determinant sum ln(a+b lam+c lam^2)", recs)


if __name__ == "__main__":
    scan()
