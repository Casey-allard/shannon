#!/usr/bin/env python3
"""Phase-2 all-KKT falsifier search: random k-swap supports around S62 at n=3,s=3/5.
For each proposed support solve KKT, test positive weights/off-slack/2nd-order, and
evaluate TRMI G.  A G<0 point would refute the all-KKT strengthening (not global TRMI)."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, adj_count_matrix, OUT
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
s=.6; n=3; N=343; W=tensor_W(s,n); A=adj_count_matrix(n).astype(float); AW=A*W
rng=np.random.default_rng(20261221)
hits=0; best=None; best_rec=None; t=time.time(); feas=0
for trial in range(4000):
    ksw=int(rng.integers(2,6))
    S=set(S62)
    inn=rng.choice(S62,size=ksw,replace=False)
    out=[i for i in range(N) if i not in S]
    add=rng.choice(out,size=ksw,replace=False)
    S=(S-set(int(x) for x in inn))|set(int(x) for x in add)
    Sl=sorted(S); k=len(Sl)
    M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(Sl,Sl)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    try: sol=np.linalg.solve(M,b)
    except np.linalg.LinAlgError: continue
    pS=sol[:k]; m=float(sol[k])
    if pS.min()<=1e-9: continue
    p=np.zeros(N); p[Sl]=pS; Wp=W@p
    if np.max(np.abs(Wp[Sl]-m))>1e-7: continue
    if min(Wp[i]-m for i in range(N) if i not in S)<-1e-7: continue
    # second order
    Wss=W[np.ix_(Sl,Sl)]; B=np.zeros((k,k-1))
    for j in range(k-1):
        B[:j+1,j]=1/np.sqrt((j+1)*(j+2)); B[j+1,j]=-(j+1)/np.sqrt((j+1)*(j+2))
    if np.linalg.eigvalsh(B.T@Wss@B)[0] < -1e-7: continue
    feas+=1
    H=float(-(pS*np.log(pS)).sum()); E=float(p@AW@p/m); Iq=E*math.log(s)-math.log(m)
    G=H+math.log(m)-0.125*Iq; ratio=(H+math.log(m))/Iq
    if best is None or G<best: best=G; best_rec=dict(G=G,ratio=ratio,m=m,support_size=k,support=Sl)
    if G<0:
        hits+=1
        print('VIOLATION trial',trial,'G',G,'ratio',ratio,'m',m,'support',Sl)
        break
print('trials 4000 feasible local KKT',feas,'violations',hits,'best',best_rec,'time',round(time.time()-t,1))
(OUT/'local_trmi_multiswap.json').write_text(json.dumps(dict(trials=4000,feasible=feas,violations=hits,best=best_rec,wall_seconds=round(time.time()-t,1)),indent=1)+'\n')
print('wrote',OUT/'local_trmi_multiswap.json')
