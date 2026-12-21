#!/usr/bin/env python3
import json, time, sys
import numpy as np
from lib import *
from search_util import Cayley

d = 9
rows = [[2,1,1,0,0,0,0,0,0],[0,2,1,1,0,0,0,0,0],[0,0,2,1,1,0,0,0,0]]
H, piv = rref(rows, d)
print("H", H, "piv", piv, "rank", len(H), flush=True)
ok = valid_subspace(H, d)
print("valid", ok, flush=True)
P = parity_check(H, d, piv)
cube = all_cube(d)
F = cube_image(P, d, cube)
m = d - len(H)
print("m", m, "N", 7**m, "Fsize", len(F), "degree", len(F)-1, flush=True)
np.save("F_chain.npy", F)
cg = Cayley(m, F)
rng = np.random.default_rng(2026)
t0=time.time(); best=[]
for t in range(6):
    S = cg.greedy(rng)
    print("restart", t, "size", len(S), "t", round(time.time()-t0,2), flush=True)
    if len(S)>len(best): best=S
okind, bad = cg.check_independent(best)
print("indep", okind, bad, "best", len(best), flush=True)
np.save("best_I_chain.npy", np.array(best, dtype=np.int64))
