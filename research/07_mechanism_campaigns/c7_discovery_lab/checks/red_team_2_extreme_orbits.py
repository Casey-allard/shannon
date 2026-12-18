#!/usr/bin/env python3
# RT2: test FI-4 pair-cover on extreme pair-entropy 33-code orbits 268 (low H) and 366 (high H).
import json, math, numpy as np, cvxpy as cp, time
ORB='/home/callard/shannon/search/upper/c7_cube_33_orbits.txt'
def decode(i):
    rows=[l for l in open(ORB).read().splitlines() if l.strip() and not l.startswith('#')]
    f=rows[i].split(); masks=[int(h,16) for h in f[3:10]]
    return np.array([(s,b//7,b%7) for s,mk in enumerate(masks) for b in range(49) if (mk>>b)&1])
def tadj():
    d=np.arange(49); dg=np.stack([d//7,d%7],1)
    M=np.zeros((49,49),bool)
    for i in range(49):
        df=(dg[i][None,:]-dg)%7
        M[i]=np.all((df==0)|(df==1)|(df==6),axis=1)
    return M
A=tadj(); iu,ju=np.triu_indices(49,1); em=A[iu,ju]
def lam(q):
    Y=cp.Variable((50,50),symmetric=True); x=cp.diag(Y)[1:]
    cons=[Y>>0,Y[0,0]==1,Y[0,1:]==x]
    if em.any(): cons.append(Y[iu[em]+1,ju[em]+1]==0)
    pos=q>0; pr=cp.Problem(cp.Maximize(cp.sum(cp.multiply(q[pos],cp.log(x[pos])))),cons)
    t=time.time(); pr.solve(solver='CLARABEL',tol_gap_abs=1e-9,tol_gap_rel=1e-9,tol_feas=1e-9)
    H=float(-(q[pos]*np.log(q[pos])).sum())
    return H+float(pr.value), H, pr.status, time.time()-t
out={}
for i in [268,366]:
    P=decode(i); out[i]={}
    for a,b in [(0,1),(0,2),(1,2)]:
        q=np.bincount(P[:,a]*7+P[:,b],minlength=49)/33.0
        L,H,st,tt=lam(q); out[i][f'{a}{b}']=dict(L=L,H=H,status=st,sec=tt)
        print(i,a,b,L,H,st,tt,flush=True)
    out[i]['margin']=sum(out[i][k]['L'] for k in out[i])/2-math.log(33)
    print('ORBIT',i,'margin',out[i]['margin'],flush=True)
json.dump(out,open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/red_team_2_extreme_orbits_out.json','w'),indent=2)
print('DONE')
