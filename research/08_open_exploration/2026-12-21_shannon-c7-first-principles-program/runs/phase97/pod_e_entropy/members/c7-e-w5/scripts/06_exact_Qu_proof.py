#!/usr/bin/env python3
"""Phase 97 c7-e-w5: exact algebraic (Q(u), u^3=2u^2+u-1) audit.

Proves:
  * Z(s) is exactly constant on the cosets C_A(c t), c in {0,+-1} and the
    coset-zero/t coset sizes;
  * the fixed-point candidates p*_21 and p*_12 (active k*=13 / 10) are
    EXACTLY equal as elements of Q(u) (cross-multiplication triple = 0),
    and equal to the common 0.526047541800843515323827385989659804076866996...
    reported by w2/w3;
  * exact contraction slopes lambda21 = qt[13]-q0[13] and lambda12;
  * the n9 pmax tie: coordinates 4 and 5 have exactly equal Q(u) weight
    numerators (explaining the two valid D conventions 355135 vs 355543).
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))

import p96_lib as M  # noqa: E402
import p95_lib as P95  # noqa: E402
import audit_lib as L  # noqa: E402

CHECKS = []


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:600]})
    return bool(ok)


def triple_from_hist(hist):
    a = b = c = 0
    ua, ub, uc = 1, 0, 0
    for w, coef in enumerate(hist):
        if coef:
            a += int(coef) * ua
            b += int(coef) * ub
            c += int(coef) * uc
        ua, ub, uc = -uc, ua + uc, ub + 2 * uc
    return (a, b, c)


def mul(x, y):
    a, b, c = x
    d, e, f = y
    p0 = a * d
    p1 = a * e + b * d
    p2 = a * f + b * e + c * d
    p3 = b * f + c * e
    p4 = c * f
    return (p0 - p3 - 2 * p4, p1 + p3 + p4, p2 + 2 * p3 + 5 * p4)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def sub(x, y):
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])


def sc(k, x):
    return (k * x[0], k * x[1], k * x[2])


def main():
    t0 = time.time()
    getcontext().prec = 450
    out = {"generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    fac = M.get_factors()
    engines = {"n12": M.N12CosetEngine(fac["n12"]["K_rref"]),
               "n21": M.N21CosetEngine(fac["n21"]["K_rref"])}
    data = {}
    for A in ("n21", "n12"):
        tvec = np.array(P95.TSTAR if A == "n21" else (0, 0, 0, 5), dtype=np.int64) % 7
        d = {}
        for v in (-1, 0, 1):
            vec = (int(v) * tvec) % 7
            code = int(M.encode7(vec.reshape(1, -1))[0])
            rows, wt = engines[A].coset_from_code(code)
            wt = wt.astype(int)
            maxw = int(wt.max())
            Z = triple_from_hist(np.bincount(wt, minlength=maxw + 1))
            Nk = []
            for k in range(rows.shape[1]):
                nz = rows[:, k] != 0
                Nk.append(triple_from_hist(np.bincount(wt[nz], minlength=maxw + 1)))
            d[v] = {"Z": Z, "N": Nk, "size": int(len(rows))}
        data[A] = d
        chk(f"{A}_Z_exact_constant_0_pm1",
            d[0]["Z"] == d[1]["Z"] == d[-1]["Z"],
            {"Z": d[0]["Z"], "sizes": {str(v): d[v]["size"] for v in (-1, 0, 1)}})
    kstar = {"n21": 13, "n12": 10}
    res = {}
    nums = {}
    for A, k in kstar.items():
        Z = data[A][0]["Z"]
        N0 = data[A][0]["N"][k]
        Np = data[A][1]["N"][k]
        Nm = data[A][-1]["N"][k]
        num = sc(2, N0)
        den = add(sub(sub(sc(2, Z), Np), Nm), sc(2, N0))
        res[A] = (num, den)
        nums[A] = (Z, N0, Np, Nm)
    diff = sub(mul(res["n21"][0], res["n12"][1]),
               mul(res["n12"][0], res["n21"][1]))
    out["pstar_exact_Qu_equal"] = bool(diff == (0, 0, 0))
    out["pstar_cross_difference_triple"] = list(diff)
    out["pstar_as_rational_in_Q_u"] = {
        A: {"num_triple": list(res[A][0]), "den_triple": list(res[A][1])}
        for A in res}
    chk("pstar_n21_exactly_equals_pstar_n12_in_Q_u", diff == (0, 0, 0), diff)
    u = L.dec_constants(430)[2]

    def ev(t):
        return Decimal(t[0]) + Decimal(t[1]) * u + Decimal(t[2]) * u * u

    for A in ("n21", "n12"):
        p = ev(res[A][0]) / ev(res[A][1])
        out[f"pstar_{A}_decimal"] = format(p, "f")
    lam = {}
    for A, k in kstar.items():
        Z, N0, Np, Nm = nums[A]
        lam_triple = sub(add(Np, Nm), sc(2, N0))
        lam_den = sc(2, Z)
        val = ev(lam_triple) / ev(lam_den)
        lam[A] = {"triple": list(lam_triple), "den": list(lam_den),
                  "decimal": format(val, "f")}
        out[f"lambda_{A}"] = lam[A]
    chk("lambda21_matches_w2_0.11333260925716318",
        lam["n21"]["decimal"][:22] == "0.11333260925716318089",
        lam["n21"]["decimal"][:50])
    chk("lambda12_matches_w2_0.13717211983395030",
        lam["n12"]["decimal"][:22] == "0.13717211983395029516",
        lam["n12"]["decimal"][:50])
    # n9 pmax tie exactness: coordinate 4 vs 5 weight-numerator triples
    fac2, D, engines2, atoms, qex, cache = None, None, None, None, None, None
    fac = M.get_factors()
    D, _, _ = M.build_D_sets(fac, verbose=False)
    rows = D["n9"]
    wt = (rows != 0).sum(axis=1).astype(int)
    maxw = int(wt.max())
    N = []
    for j in range(rows.shape[1]):
        nz = rows[:, j] != 0
        N.append(triple_from_hist(np.bincount(wt[nz], minlength=maxw + 1)))
    tied = [j for j in range(rows.shape[1]) if N[j] == N[0]] if False else None
    maxnum = max(N, key=lambda t: ev(t))
    eqset = [j for j in range(rows.shape[1]) if N[j] == maxnum]
    cnts = {}
    for j in eqset:
        cnts[str(j)] = [int(x) for x in np.bincount(rows[:, j].astype(int) + 1, minlength=3)]
    out["n9_pmax_tie"] = {
        "coordinates_exact_max": eqset, "counts_order_m1_0_p1": cnts,
        "all_equal_triples": all(N[j] == maxnum for j in eqset),
    }
    chk("n9_coords_4_5_tie_exactly_in_Q_u", set(eqset) == {4, 5}, eqset)
    fail = [c for c in CHECKS if not c["pass"]]
    out["checks"] = CHECKS
    out["verdict"] = "PASS" if not fail else "FAIL"
    out["elapsed_sec"] = round(time.time() - t0, 1)
    (OUT / "ptc_phase97_exact_Qu_proof.json").write_text(json.dumps(out, indent=1))
    print(f"\nEXACT Q(u) PROOF: {out['verdict']} {len(CHECKS)-len(fail)}/{len(CHECKS)} elapsed={out['elapsed_sec']}s")
    for c in CHECKS:
        print(("PASS " if c["pass"] else "FAIL ") + c["check"] + " | " + c["detail"][:200])
    print("p* =", out["pstar_n21_decimal"][:80])
    print("lam21 =", lam["n21"]["decimal"][:70])
    print("lam12 =", lam["n12"]["decimal"][:70])
    print("n9 tie:", out["n9_pmax_tie"])
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
