"""Seat C builder step 1: enumerate marked skeletons with t <= L, compute minimal conflict lengths,
save to npz.  usage: s1_build_graph.py L"""
import sys, time, numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from sk_lib import *
L = int(sys.argv[1])
t0 = time.time()
c = enum_skeletons(L)
M = conflict_lengths(c, workers=12)
T = np.array([len(l) for l, g in c], np.int8)
Larr = np.zeros((len(c), L), np.int8); Garr = np.zeros((len(c), L + 1), np.int8)
for k, (l, g) in enumerate(c):
    Larr[k, :len(l)] = l; Garr[k, :len(g)] = g
np.savez_compressed(f"skg_L{L}.npz", M=M, T=T, Larr=Larr, Garr=Garr)
selfm = np.diag(M)
print(f"L={L} n={len(c)} time={time.time()-t0:.1f}s")
for m in range(1, 2 * L + 1):
    ok = (selfm > m) & (T <= m)
    print(f" m={m}: self-feasible {ok.sum()}  edge density among them {((M[np.ix_(ok, ok)] <= m).sum() - ok.sum()) / max(1, ok.sum() * (ok.sum() - 1)):.3f}")
