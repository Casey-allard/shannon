#!/usr/bin/env python3
"""Phase96 c7-e-w1: exact exhaustive relaxed multi-column bound for small B.

For A in {n21,n12}, the only targets below baseline are +-t_A; the least loss
of any other target is loss_min.  For ANY multi-column U (rank>=2) choose a
linear functional lam with lam(t_A)=1 and set a=lam o U; then
  gain(U) <= delta * P(a.y=+-1) - loss_min * P(a.y not in {0,+-1}) = delta*S(a).
We compute max_a S(a) exactly by FFT over F7^{d_eff} for d<=9 and compare to
the best single-column pnz.  S_max <= pnz_best proves no U (any rank) beats
the current single-column record.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as L

OUT = HERE.parent / "outputs"


def main():
    t0 = time.time()
    report = dict(results={}, elapsed=None)
    for Bname in ("n3", "n6", "n9", "n12", "n15"):
        Btab = L.build_B(Bname, verbose=True)
        bc, allc = L.max_coordinate_pnz(Btab)
        rec = dict(n=Btab["n"], d_eff=Btab["d_eff"], N=len(Btab["D"]),
                   pnz_best=float(bc["pnz"]), pnz_best_j=int(bc["j"]))
        for Aname in ("n21", "n12"):
            tab = L.scalar_coset_table(Aname)
            delta = float(tab[0] - tab[1])
            loss_min = (0.05588606702368182 if Aname == "n21"
                        else 0.04854721834766851)
            wS = np.zeros(7)
            wS[1] = delta
            wS[6] = delta
            for v in (2, 3, 4, 5):
                wS[v] = -loss_min
            t1 = time.time()
            F = L.fourier_objective_all(Btab, wS)
            am = int(np.argmax(F))
            # exclude a=0 (F=0); if max is 0 only trivial
            Fmax = float(F[am])
            # also max P1
            wP = np.zeros(7)
            wP[1] = wP[6] = 1.0
            FP = L.fourier_objective_all(Btab, wP)
            ap = int(np.argmax(FP))
            rec[Aname] = dict(
                F_S_max=Fmax, S_max=float(Fmax / delta),
                S_argmax_small=L.code_to_vec(am, Btab["d_eff"]).tolist(),
                S_argmax_full=L.lift_functional(
                    L.code_to_vec(am, Btab["d_eff"]), Btab).tolist(),
                P1_max=float(FP[ap]),
                P1_argmax_full=L.lift_functional(
                    L.code_to_vec(ap, Btab["d_eff"]), Btab).tolist(),
                S_leq_pnz_best=bool(Fmax / delta <= bc["pnz"] + 1e-12),
                P1_leq_pnz_best=bool(float(FP[ap]) <= bc["pnz"] + 1e-12),
                sec=round(time.time() - t1, 2))
            print(f"B={Bname} d={Btab['d_eff']} A={Aname}: S_max={Fmax/delta:.12f} "
                  f"(pnz_best={bc['pnz']:.12f}) P1_max={float(FP[ap]):.12f} "
                  f"S<=pnz={rec[Aname]['S_leq_pnz_best']} "
                  f"sec={rec[Aname]['sec']}", flush=True)
        report["results"][Bname] = rec
        report["elapsed"] = round(time.time() - t0, 2)
        (OUT / "04_exact_relaxed.json").write_text(json.dumps(report, indent=1))
    print("DONE sec", report["elapsed"], flush=True)


if __name__ == "__main__":
    main()
