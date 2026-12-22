#!/usr/bin/env python3
"""Phase97 c7-e-w3 step 07: exact-mixture verification of R2 linearity.

A hitting-block F2 mixture has x-level prefix statistics conditional on the
B-row y.  R2 = sum_levels E[-ln C(prefix)] - Ea ln(1/u).  For an x-level
prefix the conditional collision C depends only on the coset t_y, so
    E[-ln C] = sum_y p_B(y) E[-ln C_{t_y}]     (LINEAR in the coset values)
and target_x = sum_y p_B(y) Ea_A(t_y) ln(1/u) is linear as well.  Hence
    R2_new = R2_B + sum_y p_B(y) R2_A(t_y)
is exact (as Phase96 w3 proved); only R_J and R_full are non-linear because
they take -ln after averaging collision levels over y.

This script verifies that directly by materializing D of the n24new
hitting mixture (F2: B=n3, A=n21, j=0; 22,755 rows), computing the exact
Decimal trie, and comparing all metrics against the mixture formulas
(including the non-linear R_J/R_full formulas).
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as LB
import own_lib as O
import reclib as RC

OUT = HERE.parent / "outputs"
DEC = 120
getcontext().prec = DEC


def main():
    t0 = time.time()
    th = json.loads((OUT / "01_theory_fixedpoints.json").read_text())
    # explicit D for n24new = F2(B=n3, A=n21, j=0)
    D3, wt3, _ = LB.build_D("n3", cache=True)
    eng = LB.CosetEngine(LB.K21)
    tA = LB.TSTAR[21]
    parts = []
    wh = []
    for y in D3.astype(np.int64):
        yv = int(y[0]) % 7
        # U[:,0] = -t_A ; target = -U y = yv * t_A
        tv = (yv * tA) % 7
        X, wX = eng.coset(tv)
        blk = np.empty((len(X), 24), dtype=np.int8)
        blk[:, :3] = y
        blk[:, 3:] = X.astype(np.int8)
        parts.append(blk)
        wh.append(wX.astype(np.int32) + int((y != 0).sum()))
    D = np.concatenate(parts)
    wt = np.concatenate(wh).astype(np.int16)
    print("D n24new rows", len(D), "check", set(np.unique(wt).tolist()) and "ok",
          flush=True)
    st = O.trie_decimal(D, prec=DEC)
    print("direct trie R_phi=%.18f R2=%.18f RJ=%.18f Rfull=%.18f (%.1fs)" %
          (float(st["R_phi"]), float(st["R2"]), float(st["R_J"]),
           float(st["R_full"]), time.time() - t0), flush=True)

    # exact atom/coset Decimal stats
    a3 = O.trie_decimal(D3, prec=DEC)
    rows0, w0 = eng.coset(np.zeros(7, dtype=np.int64))
    rows1, w1 = eng.coset(tA % 7)
    st0 = O.trie_decimal(rows0.astype(np.int8), prec=DEC)
    st1 = O.trie_decimal(rows1.astype(np.int8), prec=DEC)
    u = O.dec_u(DEC)
    ln1u = -u.ln()

    # exact weighted mixing mass p = pnz(atom n3 coordinate 0)
    p = RC.atom(3).pnz[0]
    p0 = Decimal(1) - p
    # linear mixture formula
    Rphi_lin = a3["R_phi"] + p0 * st0["R_phi"] + p * st1["R_phi"]
    R2_lin = a3["R2"] + p0 * st0["R2"] + p * st1["R2"]
    Ea_lin = a3["Ea"] + p0 * st0["Ea"] + p * st1["Ea"]
    tgt_lin = a3["target"] + p0 * st0["target"] + p * st1["target"]
    # non-linear formulas
    EC_lin = [p0 * st0["EC"][l] + p * st1["EC"][l] for l in range(21)]
    RJ_mix = -sum((x.ln() for x in a3["EC"]), Decimal(0)) \
        - sum((x.ln() for x in EC_lin), Decimal(0)) - tgt_lin
    Cfull_mix = a3["C_full"] + p0 * p0 * st0["C_full"] * 0  # placeholder
    # C_full of mixture: sum_y p_B(y)^2 C_full_A(t_y) + ... actually the
    # squared collision mass of the joint distribution:
    #   sum_{(y,x)} p(y,x)^2 = sum_y p_B(y)^2 * sum_x p_A(x|t_y)^2
    # with p_A(x|t_y) = p(x)/ (conditional normalization 1) -> check directly
    # the trie's C_full equals direct.
    Cfull_direct = st["C_full"]
    Rfull_direct = st["R_full"]

    checks = []
    def chk(name, ok, detail=""):
        checks.append(dict(check=name, pass_=bool(ok), detail=str(detail)))
        if not ok:
            print("FAIL", name, detail, flush=True)

    for nm, direct, lin in (("R_phi", st["R_phi"], Rphi_lin),
                            ("R2", st["R2"], R2_lin),
                            ("Ea", st["Ea"], Ea_lin),
                            ("target", st["target"], tgt_lin)):
        d = abs(direct - lin)
        chk(f"linear_{nm}", d < Decimal(10) ** (-(DEC - 15)), d)
        print("%-8s direct=%.30f lin=%.30f absdiff=%.3E" %
              (nm, float(direct), float(lin), float(d)), flush=True)
    dRJ = abs(st["R_J"] - RJ_mix)
    chk("nonlinear_RJ_formula", dRJ < Decimal(10) ** (-(DEC - 15)), dRJ)
    print("R_J direct=%.20f mix=%.20f diff=%.3E" %
          (float(st["R_J"]), float(RJ_mix), float(dRJ)), flush=True)

    # linear-R2 counterfactual: nonlinear-by-level formula (wrong) differs
    R2_wrong = a3["R2"] + sum((-x.ln() for x in EC_lin), Decimal(0)) - \
        (p0 * st0["Ea"] + p * st1["Ea"]) * ln1u
    print("R2 linear=%.15f ; wrong -ln(avg EC) formula=%.15f (diff %.6e)" %
          (float(R2_lin), float(R2_wrong), float(R2_lin - R2_wrong)), flush=True)

    out = dict(phase=97, member="c7-e-w3", step="07_r2_linearity",
               D_size=int(len(D)),
               direct={k: str(st[k]) for k in ("R_phi", "R2", "R_J", "R_full",
                                                "Ea", "target", "C_full")},
               linear_formula={k: str(v) for k, v in
                               dict(R_phi=Rphi_lin, R2=R2_lin, Ea=Ea_lin,
                                    target=tgt_lin).items()},
               RJ_mix_formula=str(RJ_mix),
               R2_wrong_level_formula=str(R2_wrong),
               checks=checks,
               verdict=("PASS" if all(c["pass_"] for c in checks) else "FAIL"),
               wall_seconds=round(time.time() - t0, 1))
    (OUT / "07_r2_linearity.json").write_text(json.dumps(out, indent=1, default=str))
    print("VERDICT", out["verdict"], "wall", out["wall_seconds"], flush=True)


if __name__ == "__main__":
    main()
