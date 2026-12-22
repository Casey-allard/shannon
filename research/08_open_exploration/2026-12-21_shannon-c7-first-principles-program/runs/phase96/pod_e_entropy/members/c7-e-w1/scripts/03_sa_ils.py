#!/usr/bin/env python3
"""Phase96 c7-e-w1: SA/ILS over rank1 functionals for the large sources.

For each (A,B) pairing around the eight Phase95 records with d_eff >= 11 we
maximize three score tables over a in F7^{d_eff} using exact steepest-ascent
+ iterated local search (fresh seeds new96xxxx):

  actual:  gain(a) = sum_y p_B(y) [R_A(0) - R_A((a.y) t_A)]   (exact rank1 Rphi)
  relaxed: Sgain(a) = delta*P(a.y=+-1) - loss_min*P(a.y not in {0,+-1})
           (upper-bounds gain of ANY rank>=2 / multi-column U)
  P1:      P(a.y=+-1)  (necessary condition: any U gain <= delta*P1)

Output: outputs/03_sa_ils.json (+ incremental cases).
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

CASES = [
    # (Aname, Bname, nrandom, n_ils, seed)
    ("n21", "n18", 30, 200, 96021),
    ("n21", "n21", 30, 250, 96042),
    ("n12", "n21", 30, 250, 96063),
    ("n21", "n24", 24, 150, 96084),
    ("n21", "n27", 16, 80, 96105),
    ("n21", "n30new", 10, 50, 96126),
]


def score_tables(Aname):
    tab = L.scalar_coset_table(Aname)
    w_actual = tab[0] - tab
    delta = float(tab[0] - tab[1])
    loss_min = 0.05588606702368182 if Aname == "n21" else 0.04854721834766851
    w_relaxed = np.zeros(7)
    w_relaxed[1] = delta
    w_relaxed[6] = delta
    for v in (2, 3, 4, 5):
        w_relaxed[v] = -loss_min
    w_p1 = np.zeros(7)
    w_p1[1] = 1.0
    w_p1[6] = 1.0
    return dict(tab=tab, delta=delta, loss_min=loss_min,
                w_actual=w_actual, w_relaxed=w_relaxed, w_p1=w_p1)


def main():
    t0 = time.time()
    report = dict(cases=[], elapsed=None)
    tasks = []
    for Aname, Bname in [("n21", "n18"), ("n21", "n21"), ("n12", "n21"),
                         ("n21", "n24"), ("n21", "n27"), ("n21", "n30new")]:
        nout = int(Aname[1:]) + int(Bname[1:].replace("new", ""))
        rec = None
        for t in L.TASKS:
            if t["Aname"] == Aname and t["Bname"] == Bname:
                rec = t
        cur = L.RECORDS95.get(nout, None)
        if Bname == "n12" and Aname == "n21":
            cur = L.RECORD33_SECONDARY
        tasks.append((Aname, Bname, nout, rec, cur))
    for (Aname, Bname, nout, rec, cur) in tasks:
        st = score_tables(Aname)
        Btab = L.build_B(Bname, verbose=True)
        bc, allc = L.max_coordinate_pnz(Btab)
        baseline = float(Btab["R_phi"] + st["tab"][0])
        record_float = float(rec["record"]) if rec is not None else float(cur)
        cur_gain = baseline - record_float
        pnz_best = bc["pnz"]
        case = dict(Aname=Aname, Bname=Bname, nout=nout,
                    record=rec["record"] if rec is not None else cur,
                    R_B=Btab["R_phi"], R_A0=float(st["tab"][0]),
                    baseline=baseline, current_gain=float(cur_gain),
                    delta=st["delta"], loss_min=st["loss_min"],
                    pnz_best=float(pnz_best), pnz_best_j=int(bc["j"]),
                    d_eff=Btab["d_eff"], N=len(Btab["D"]),
                    objectives={})
        print(f"=== A={Aname} B={Bname} n={nout} baseline={baseline:.15f} "
              f"record={record_float:.15f} cur_gain={cur_gain:.12g} "
              f"pnz_best={pnz_best:.12f} d={Btab['d_eff']}", flush=True)
        budget = None
        for c in CASES:
            if c[0] == Aname and c[1] == Bname:
                budget = c
        nrandom, n_ils, seed = budget[2], budget[3], budget[4]
        for objname, w, seed_off in [
            ("actual", st["w_actual"], 0),
            ("relaxed", st["w_relaxed"], 100),
            ("P1", st["w_p1"], 200),
        ]:
            t1 = time.time()
            S = L.Rank1Search(Btab, w)
            res = S.ils(nrandom=nrandom, nperturb=2, n_ils=n_ils,
                        seed=seed + seed_off, verbose=True)
            F = res["F"]
            # direct verification of returned functional
            Rdir, cvec = L.eval_rank1(Btab, st["tab"],
                                      np.asarray(res["a_full"], dtype=np.int64))
            mass = L.rank1_mass(Btab, np.asarray(res["a_full"], dtype=np.int64))
            out = dict(F=float(F), a_small=res["a_small"],
                       a_full=res["a_full"], mass=[float(x) for x in mass],
                       sec=round(time.time() - t1, 2))
            if objname == "actual":
                out["Rmin_direct"] = float(Rdir)
                out["gain_direct"] = float(baseline - Rdir)
                out["improves_current"] = bool(Rdir < record_float - 1e-11)
                out["gap_to_record"] = float(Rdir - record_float)
            elif objname == "relaxed":
                out["S_max"] = float(F / st["delta"])
                out["bound_gain"] = float(F)
                out["S_leq_pnz_best"] = bool(F / st["delta"] <= pnz_best + 1e-12)
            else:
                out["P1_max"] = float(F)
                out["P1_leq_pnz_best"] = bool(F <= pnz_best + 1e-12)
            case["objectives"][objname] = out
            print(f"  {objname}: F={F:.15g} "
                  f"{'Rmin='+repr(Rdir) if objname=='actual' else ''} "
                  f"a_full={res['a_full']} mass={np.round(mass,6).tolist()} "
                  f"sec={out['sec']}", flush=True)
            report["cases"] = [c for c in report["cases"] if not
                               (c["Aname"] == Aname and c["Bname"] == Bname)]
            report["cases"].append(case)
            report["elapsed"] = round(time.time() - t0, 2)
            (OUT / "03_sa_ils.json").write_text(json.dumps(report, indent=1))
        print(f"  case done sec={time.time()-t1:.1f}", flush=True)
    report["elapsed"] = round(time.time() - t0, 2)
    (OUT / "03_sa_ils.json").write_text(json.dumps(report, indent=1))
    print("ALL DONE sec", report["elapsed"], flush=True)


if __name__ == "__main__":
    main()
