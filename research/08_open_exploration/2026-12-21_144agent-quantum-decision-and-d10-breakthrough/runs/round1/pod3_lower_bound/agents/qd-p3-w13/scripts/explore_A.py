import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from f7quot import *
rng = np.random.default_rng(20261221)

# Theta upper bound exact-ish (mpmath not needed; float diagnostic only)
import math
theta = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
print("vartheta(C7)=", theta, "theta^9=", theta**9)

def rand_A(rng, k, m, entry_set=None):
    return rng.integers(0,7,size=(k,m),dtype=np.int64)

# random cube-free frequency for k=4,m=5 and |S|
t0=time.time(); stats=[]; tries=0; cf=0
while cf < 60 and tries < 2000:
    tries+=1
    A = rand_A(rng,4,5)
    if not is_cube_free_systematic(A):
        continue
    cf+=1
    S=quotient_S(A)
    from collections import Counter
    # digit histogram of S? just size
    stats.append(len(S))
print("tries",tries,"cf",cf,"mean|S|",np.mean(stats),"min",min(stats),"max",max(stats),"time",time.time()-t0)
print("sorted",sorted(stats))

# hill climb minimise |S| for k=4 while cube-free
best_global = None
t0=time.time()
for restart in range(12):
    # find cube-free start
    while True:
        A=rand_A(rng,4,5)
        if is_cube_free_systematic(A): break
    cur=len(quotient_S(A)); best=cur; bestA=A.copy()
    improved=True; it=0
    while improved and it<25:
        improved=False; it+=1
        cands=[]
        for r in range(4):
            for c in range(5):
                old=A[r,c]
                for val in range(7):
                    if val==old: continue
                    A[r,c]=val
                    if is_cube_free_systematic(A):
                        s=len(quotient_S(A))
                        cands.append((s,r,c,val))
                A[r,c]=old
        if not cands: break
        cands.sort()
        s,r,c,val=cands[0]
        if s<cur:
            A[r,c]=val; cur=s; improved=True
            if s<best: best=s; bestA=A.copy()
    print("restart",restart,"local best |S|",best,"cur",cur,"iters",it,"elapsed",round(time.time()-t0,1))
    if best_global is None or best<best_global[0]:
        best_global=(best,bestA.copy())
print("GLOBAL min |S|", best_global[0], "A=",best_global[1].tolist())
np.save(os.path.join(os.path.dirname(__file__),'..','outputs','bestA_k4.npy'),best_global[1])
