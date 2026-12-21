#!/usr/bin/env python3
"""Search for a v6 gate pass by geometrically mixing F_HC with signed determinant/Pfaffian functionals."""
from __future__ import annotations

import contextlib
import io
import math
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    import explore_r2 as E
import monomer_dimer as MD
import pfaffian_scan as PF

KEYS = E.KEYS
NVERT = PF.NVERT
ADJ_ALL = PF.ADJ_ALL
LN = math.log
THETA = {
    "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0, "P3": 2.0, "C4": 2.0, "P6": 3.0,
    "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
    "Pet": 4.0, "C5": math.sqrt(5.0), "C7": E.THETA7, "Cbar7": E.THETA7B,
    "C5_sq": 5.0, "C7_sq": E.THETA7 ** 2, "C7_x_Cbar7": 7.0,
}
TLOG = {k: LN(THETA[k]) for k in KEYS}


def fhc(k, lam=500):
    poly = E.POLYS[k]
    out = 0
    for c in reversed(poly):
        out = out * lam + c
    return math.log(out) / math.log(1 + lam)


FLOG = {k: LN(fhc(k)) for k in KEYS}
FVAL = {k: fhc(k) for k in KEYS}
print("F_HC defects:",
      LN(FVAL["C5_sq"]) - 2 * LN(FVAL["C5"]),
      LN(FVAL["C7_sq"]) - 2 * LN(FVAL["C7"]),
      LN(FVAL["C7_x_Cbar7"]) - LN(FVAL["C7"]) - LN(FVAL["Cbar7"]))


def make_pool():
    pool = []
    # (a) det mass
    for s in [-2.0, -1.0, -0.5, 0.5, 1.0, 2.0]:
        for x in [1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 25.0]:
            def f(k, s=s, x=x):
                prod = np.prod(x - s * E.SPEC[k])
                return math.log(abs(prod)) / math.log(x) if abs(prod) > 0 else float("nan")
            pool.append((f"detmass s={s} x={x}", f))
    # (b) Ihara
    for t in [0.25, 0.5, 1.0, 2.0, 3.0]:
        umax = 0.95 / math.sqrt(t)
        for u in np.linspace(0.02, umax, 8):
            def f(k, t=t, u=u):
                d = E.DEG[k]
                n = len(d)
                if n == 0:
                    return 0.0
                if np.allclose(d, d[0]):
                    vals = 1.0 + u * u * (d[0] - t) - u * E.SPEC[k]
                    if np.any(vals <= 0):
                        return float("nan")
                    return float(np.sum(np.log(vals))) / math.log(abs(1 - u * u * t))
                M = np.eye(n) - u * E.ADJ[k] + u * u * np.diag(d - t)
                sign, logdet = np.linalg.slogdet(M)
                return logdet / math.log(abs(1 - u * u * t)) if sign != 0 else float("nan")
            pool.append((f"ihara t={t} u={u:.4f}", f))
    # (c) vertex + det
    for s in [-0.9, -0.7, -0.5, -0.3, 0.3, 0.5, 0.7, 0.9]:
        for alpha in [-2.0, -1.0, -0.5, 0.5, 1.0, 2.0]:
            def f(k, s=s, alpha=alpha):
                prod = np.prod(1 + s * E.SPEC[k])
                if prod <= 0 or abs(prod) < 1e-300:
                    return float("nan")
                return NVERT[k] + alpha * math.log(prod)
            pool.append((f"vdet s={s} a={alpha}", f))
    # (d) matching polynomial at selected x
    for x in [1.3, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0]:
        z = -1.0 / (x * x)
        vals = {}
        ok = True
        for k in KEYS:
            m = MD.md_product(k, z) if k in ('C5_sq', 'C7_sq', 'C7_x_Cbar7') else MD.md_direct(ADJ_ALL[k], z)
            mu = (x ** NVERT[k]) * m
            if abs(mu) < 1e-12:
                ok = False
                break
            vals[k] = math.log(abs(mu)) / math.log(x)
        if ok:
            pool.append((f"matching x={x}", lambda k, vals=vals: vals[k]))
    # (e) Pfaffian gadget
    for s in [0.2, 0.4, 0.5, 0.7, 1.0]:
        lp = {k: PF.pfaffian_logabs(k, s) for k in KEYS}
        for beta in [-1.0, -0.5, 0.5, 1.0, 2.0]:
            pool.append((f"pfaff s={s} beta={beta}",
                         lambda k, lp=lp, beta=beta: NVERT[k] + beta * lp[k]))
    # (f) complex fugacity grid subset
    for r in [0.2, 0.4, 0.7, 1.0, 1.5]:
        for th in np.linspace(0, 2 * math.pi, 16, endpoint=False):
            z = r * complex(math.cos(th), math.sin(th))
            denom = math.log(abs(1 + z))
            if abs(denom) < 1e-8:
                continue
            vals = {}
            ok = True
            for k in KEYS:
                val = E.ind_val(E.POLYS[k], z)
                if abs(val) < 1e-9:
                    ok = False
                    break
                vals[k] = math.log(abs(val)) / denom
            if ok:
                pool.append((f"cfug r={r} th={th:.3f}", lambda k, vals=vals: vals[k]))
    # (g) signed monomer-dimer
    for z in [-0.9, -0.7, -0.5, -0.3, 0.3, 0.5]:
        Mz = {}
        ok = True
        for k in KEYS:
            m = MD.md_product(k, z) if k in ('C5_sq', 'C7_sq', 'C7_x_Cbar7') else MD.md_direct(ADJ_ALL[k], z)
            if abs(m) < 1e-12:
                ok = False
                break
            Mz[k] = math.log(abs(m))
        if ok:
            for beta in [-1.0, -0.5, 0.5, 1.0]:
                pool.append((f"smd z={z} beta={beta}",
                             lambda k, Mz=Mz, beta=beta: NVERT[k] + beta * Mz[k]))
    return pool


def evaluate_pool():
    pool = make_pool()
    print("pool size", len(pool))
    good = []
    hlog_pool = []
    for name, f in pool:
        try:
            hl = {k: LN(f(k)) for k in KEYS}
        except Exception:
            continue
        if any((not math.isfinite(v)) for v in hl.values()):
            continue
        hv = {k: math.exp(hl[k]) for k in KEYS}
        hlog_pool.append((name, hl))
        d5 = hl["C5_sq"] - 2 * hl["C5"]
        d7 = hl["C7_sq"] - 2 * hl["C7"]
        dx = hl["C7_x_Cbar7"] - hl["C7"] - hl["Cbar7"]
        if d5 < 0 or d7 < 0:
            good.append((name, d5, d7, dx, hv["C7"], hv["C5"], hv["Cbar7"]))
    print("H with at least one negative C5sq/C7sq defect:", len(good))
    for row in good[:20]:
        print("  ", row[0], "d5=%.4f d7=%.4f dx=%.4f C7=%.3f C5=%.3f Cbar7=%.3f" % row[1:])

    # Now search weights a,b: log phi = TLOG + a*(FLOG-TLOG) + b*(HLOG-TLOG)
    print("\nsearching weights...")
    hits = []
    near = []
    # include F alone as H=None
    for name, hl in hlog_pool:
        dh = {k: hl[k] - TLOG[k] for k in KEYS}
        # prefilter b candidates: test a grid
        for a in [0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 1.3, 1.6, 2.0]:
            for b in [-2.0, -1.5, -1.0, -0.7, -0.5, -0.3, -0.2, -0.1, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0]:
                v = {}
                ok = True
                for k in KEYS:
                    val = TLOG[k] + a * (FLOG[k] - TLOG[k]) + b * dh[k]
                    x = math.exp(val)
                    if not math.isfinite(x) or x <= 0:
                        ok = False
                        break
                    v[k] = x
                if not ok:
                    continue
                fails = E.gate_report(v)
                if not fails:
                    hits.append((name, a, b, v["C7"], v["Cbar7"], v["C5"]))
                elif len(fails) <= 1:
                    near.append((name, a, b, fails, v["C7"], v["Cbar7"], v["C5"]))
    print("HITS:", len(hits))
    for h in hits[:20]:
        print("  ***", h)
    print("NEAR (<=1 fail):", len(near))
    for h in near[:20]:
        print("  ", h)


if __name__ == "__main__":
    evaluate_pool()
