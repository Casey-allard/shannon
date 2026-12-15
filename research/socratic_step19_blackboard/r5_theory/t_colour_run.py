"""Seat T: corner 1-zone blocked codes via ILS lower bounds (t_colour_code.build + t_mwis).
usage: t_colour_run.py s L T1,T2,.. iters [export_prefix]"""
import sys, math, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_colour_code import build
from t_mwis import mwis_ils
s, L = int(sys.argv[1]), int(sys.argv[2]); Ts = [float(t) for t in sys.argv[3].split(",")]; iters = int(sys.argv[4])
t0 = time.time(); lv, A, names = build(s, L)
print(f"s={s} L={L}: per level {np.bincount(lv).tolist()}, edges {int(A.sum()//2)} ({time.time()-t0:.0f}s)", flush=True)
prev = None
for T in Ts:
    w = np.array([(T / s) ** l / math.factorial(l) for l in lv])
    tail = sum(T ** l / math.factorial(l) for l in range(L + 1, 60))
    sol, F0 = mwis_ils(w, A, iters=iters, init=prev)
    F = F0 + tail; c = math.log(F) / T
    print(f"  T={T}: c >= {c:.6f} (F={F:.6f}); levels used {np.bincount(lv[sol], minlength=L+1).tolist()}", flush=True)
    prev = sol
    if len(sys.argv) > 5:
        with open(f"{sys.argv[5]}_T{T}.json", "w") as fh:
            json.dump(dict(s=s, L=L, T=T, c=c, F=F, patterns=[names[i] for i in sol]), fh, indent=0)
