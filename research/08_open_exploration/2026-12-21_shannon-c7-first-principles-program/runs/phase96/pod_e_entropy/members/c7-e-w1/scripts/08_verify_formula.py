#!/usr/bin/env python3
"""Phase96 c7-e-w1: independent formula / hitting / Z-constancy verification.

Checks:
  1. hitting_report(n12), hitting_report(n21): bad_nonzero == 0.
  2. Z_A(t)=sum_{x in A_A(t)} u^{wt(x)} constant over c*t_A (c=0..6) and
     random targets (float/Decimal).
  3. Phase95 single-column n24: explicit D from build_explicit_D vs mixture
     formula (float Rphi).
  4. Nested formula validation on a feasible nested kernel:
       B = improved n24 (K24_new), outer A = n12 at coordinate j=13.
     Build explicit D (~3.4M rows) and compare stats_D float Rphi with the
     nested mixture formula R_Bnew + p0 R12(0) + pnz R12(t12).
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as L

OUT = HERE.parent / "outputs"


def z_sums(A):
    """Z_A(t) for all t for n12 (all 2401) or selected for n21."""
    n = int(A[1:])
    if n == 12:
        T = L.L.ternary(12)
        Tm = L.L.ternary_mod(12).astype(np.int32)
        S = (Tm @ L.M.K12_NP.T.astype(np.int32)) % 7
        cc = L.L.encode_mod7(S)
        wt = (T != 0).sum(axis=1).astype(np.int16)
        w = L.U ** wt.astype(np.float64)
        Z = np.bincount(cc, weights=w, minlength=7 ** 4)
        return Z
    # n21: compute selected via coset engine
    t = L.TSTAR["n21"]
    codes = set()
    for c in range(7):
        codes.add(int(L.L.encode_mod7(((c * t) % 7)[None, :])[0]))
    rng = np.random.default_rng(9696)
    for _ in range(15):
        codes.add(int(rng.integers(0, 7 ** 7)))
    E = L.L.N21CosetEngine()
    out = {}
    for code in sorted(codes):
        rows, wt = E.coset(int(code))
        out[code] = float((L.U ** wt.astype(np.float64)).sum())
    return out


def main():
    t0 = time.time()
    report = dict(checks={})
    # 1. hitting
    for name, K in (("n12", L.M.K12_NP), ("n21", L.L.K21_NP)):
        h = L.L.hitting_report(K)
        report["checks"][f"hitting_{name}"] = h
        print(f"hitting {name}: rank {L.L.rank_mod7(K)} bad_nonzero={h['bad_nonzero']} "
              f"all_hit={h['all_hit']}", flush=True)
    # 2. Z constancy
    Z12 = z_sums("n12")
    report["checks"]["Z12_unique_rounded"] = dict(
        n=int(len(Z12)), min=float(Z12.min()), max=float(Z12.max()),
        spread=float(Z12.max() - Z12.min()))
    print("n12 Z over all 2401 syndromes: min/max/spread",
          float(Z12.min()), float(Z12.max()), float(Z12.max() - Z12.min()),
          flush=True)
    Z21 = z_sums("n21")
    vals = np.array(list(Z21.values()))
    report["checks"]["Z21_selected"] = dict(
        n=len(vals), min=float(vals.min()), max=float(vals.max()),
        spread=float(vals.max() - vals.min()), codes=list(Z21.keys()))
    print("n21 Z over", len(vals), "selected syndromes: min/max/spread",
          float(vals.min()), float(vals.max()), float(vals.max() - vals.min()),
          flush=True)
    # 3. Phase95 n24 explicit D vs formula
    B3 = L.build_B("n3")
    U0 = np.zeros((7, 3), dtype=np.int64)
    U0[:, 0] = (-L.TSTAR["n21"]) % 7
    D24, wt24 = L.build_explicit_D("n21", B3, U0)
    st24 = L.L.stats_D(D24, wt24, n=24)
    tab21 = L.scalar_coset_table("n21")
    bc3, allc3 = L.max_coordinate_pnz(B3)
    p0 = allc3[0]["p0"]
    pnz = allc3[0]["pnz"]
    Rform = float(B3["R_phi"] + p0 * tab21[0] + pnz * tab21[1])
    diff24 = float(st24["R_phi"] - Rform)
    report["checks"]["n24_direct_vs_formula"] = dict(
        D_size=len(D24), R_direct=float(st24["R_phi"]), R_formula=Rform,
        diff=diff24)
    print("n24 direct vs formula: D", len(D24), "diff", diff24, flush=True)
    # 4. nested formula validation B=n24new outer A=n12 at coordinate j=13
    a_full = np.zeros(24, dtype=np.int64)
    a_full[13] = 1
    B24new = L.new_B_from_mix("n24new", "n21", B3, a_full)
    # note: a_full=e13 is coordinate in Bnew's D; new_B_from_mix interprets it
    # as functional on B3! we instead build B24new directly from old a=e0:
    B24new = L.new_B_from_mix("n24new", "n21", B3, np.array([1, 0, 0]))
    bc24, allc24 = L.max_coordinate_pnz(B24new)
    jbest = int(bc24["j"])
    p024 = allc24[jbest]["p0"]
    pnz24 = allc24[jbest]["pnz"]
    tot12 = 153.0 * p024 + 149.0 * pnz24
    Uout = np.zeros((4, 24), dtype=np.int64)
    Uout[:, jbest] = (-L.TSTAR["n12"]) % 7
    print(f"building explicit nested D: B=n24new jbest={jbest} "
          f"expected ~{int(len(B24new['D']) * tot12)} rows ...", flush=True)
    t1 = time.time()
    Dn, wtn = L.build_explicit_D("n12", B24new, Uout)
    tbuild = round(time.time() - t1, 2)
    print("built D", Dn.shape, "sec", tbuild, "checking stats_D ...", flush=True)
    stn = L.L.stats_D(Dn, wtn, n=36)
    tab12 = L.scalar_coset_table("n12")
    Rformn = float(B24new["R_phi"] + p024 * tab12[0] + pnz24 * tab12[1])
    diffn = float(stn["R_phi"] - Rformn)
    report["checks"]["nested_n36_A12_B24new_direct_vs_formula"] = dict(
        B_Rphi=float(B24new["R_phi"]), D_size=int(len(Dn)),
        build_sec=tbuild, jbest=jbest, p0=float(p024), pnz=float(pnz24),
        R_direct=float(stn["R_phi"]), R_formula=Rformn, diff=diffn,
        R2_direct=float(stn["R2"]),
        note="feasible nested toy (not a record) validating nested mixture")
    print("nested explicit D", len(Dn), "R_direct", float(stn["R_phi"]),
          "R_formula", Rformn, "diff", diffn, "sec total",
          round(time.time() - t1, 1), flush=True)
    report["elapsed"] = round(time.time() - t0, 2)
    (OUT / "08_verify_formula.json").write_text(json.dumps(report, indent=1))
    print("DONE sec", report["elapsed"], flush=True)


if __name__ == "__main__":
    main()
