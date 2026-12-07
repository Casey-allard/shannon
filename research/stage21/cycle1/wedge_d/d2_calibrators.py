#!/usr/bin/env python3
"""Wedge D / D2' extra calibrators: e_H(p) = ln Theta(H) / (-ln s_H(p)) for more known-Theta circulants
(Paley 17, 29: Theta = sqrt(q);  even cycles C6..C12: perfect, Theta = n/2).  Every value is a rigorous
lower bound on the critical Bessel exponent r*_p (feasible circulant representation found).
Run: PYTHONDONTWRITEBYTECODE=1 python3 d2_calibrators.py [p1,p2,..] [nproc]
"""
import json, sys, time
import numpy as np
from multiprocessing import Pool

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import d2_circulant as D  # noqa: E402

if __name__ == "__main__":
    t0 = time.time()
    ps = [float(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [1.6, 1.8, 1.9, 2.2, 2.5, 3.0]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    names = sys.argv[3].split(",") if len(sys.argv) > 3 else ["P17", "P29", "C6", "C8", "C10", "C12"]
    tag = sys.argv[4] if len(sys.argv) > 4 else ""
    tasks = [(nm, p, b, 4000 * b + int(100 * p) + 13 * k, 12) for nm in names for p in ps for b in (1, 2)
             for k in range(2)]
    best = {}
    with Pool(nproc) as pool:
        for nm, p, b, s, info in pool.imap_unordered(D.solve, tasks):
            if s is not None and s > best.get((nm, p), (-1,))[0]:
                best[(nm, p)] = (s, b, info)
    base = {round(r["p"], 4): r for r in json.load(open(D.__file__.replace(".py", "_out.json")))["rows"]}
    rows = []
    for p in ps:
        e = {}
        for nm in names:
            if (nm, p) in best:
                e[nm] = D.conn(nm)[2] / -np.log(best[(nm, p)][0])
        b = base.get(round(p, 4), {})
        eC7 = b.get("e_C7", np.nan)
        lo = max(list(e.values()) + [b.get("lower", -np.inf)])
        rows.append(dict(p=p, e=e, e_C7=eC7, lower_all=lo, window=eC7 - lo,
                         s={nm: best[(nm, p)][0] for nm in names if (nm, p) in best},
                         reps={nm: best[(nm, p)][2] for nm in names if (nm, p) in best}))
        print("p=%.2f  " % p + "  ".join("e_%s=%.4f" % kv for kv in e.items()) +
              "  | e_C7=%.4f  lower(all)=%.4f  window %+.4f" % (eC7, lo, eC7 - lo), flush=True)
    json.dump(dict(rows=rows, elapsed_s=time.time() - t0), open(__file__.replace(".py", tag + "_out.json"), "w"))
    print("elapsed %.1fs" % (time.time() - t0))
