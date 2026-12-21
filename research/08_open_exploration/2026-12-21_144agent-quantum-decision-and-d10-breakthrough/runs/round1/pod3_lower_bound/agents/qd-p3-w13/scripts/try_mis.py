import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from f7quot import *
rng = np.random.default_rng(12345)

# --- validate against prior w05: D=5,k=2 prefix rows of K5 ---
A5=np.array([[0,4,3],[0,2,6]],dtype=np.int64)
qg=QuotientGraph(A5)
print("VALIDATE D5 k2 prefix: cube_free",qg.cube_free,"n",qg.n,"|S|",len(qg.S),"expected 122")
best=None
for trial in range(200):
    T=qg.greedy_from(int(rng.integers(qg.n)),rng)
    if best is None or len(T)>len(best): best=T
print("greedy best on K5prefix quotient:",len(best),"(prior exact alpha=7)")

# --- best A from |S| hill climb ---
A=np.load(os.path.join(os.path.dirname(__file__),'..','outputs','bestA_k4.npy'))
print("A=",A.tolist(),"cube_free",is_cube_free_systematic(A),"|S|",len(quotient_S(A)))
qg=QuotientGraph(A)
print("n",qg.n,"|S|",len(qg.S),"degree",len(qg.S),"compat density",1-len(qg.S)/qg.n)
t0=time.time()
best=[]
for trial in range(500):
    T=qg.greedy_from(int(rng.integers(qg.n)),rng)
    if len(T)>len(best):
        best=T; print("trial",trial,"size",len(T),"best",len(best),"elapsed",round(time.time()-t0,1))
print("greedy best:",len(best))
# local improve from best
imp=qg.local_improve(best,rng,rounds=500)
print("after local improve:",len(imp))
np.save(os.path.join(os.path.dirname(__file__),'..','outputs','T_best_greedy.npy'),np.array(best,dtype=np.int64))
