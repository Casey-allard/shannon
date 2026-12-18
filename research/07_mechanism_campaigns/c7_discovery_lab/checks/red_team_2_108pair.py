#!/usr/bin/env python3
# RT2 independent n=4 108-code FI-4 check: six pair blocks with alpha=1/3.
import json, math, numpy as np, cvxpy as cp, time
SEED='/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt'
def decode():
    P=np.array([[int(x) for x in l.split()] for l in open(SEED) if l.strip()])
    return P
def check(P):
    n=len(P); bad=0
    for i in range(n):
        for j in range(i+1,n):
            df=(P[i]-P[j])%7
            if np.all((df==0)|(df==1)|(df==6)): bad+=1
    return bad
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
P=decode(); print('shape',P.shape,'bad pairs',check(P),flush=True)
out={'n':4,'M':len(P),'bad':check(P),'pairs':{}}
for a in range(4):
    for b in range(a+1,4):
        q=np.bincount(P[:,a]*7+P[:,b],minlength=49)/len(P)
        L,H,st,tt=lam(q); out['pairs'][f'{a}{b}']=dict(L=L,H=H,status=st,sec=tt)
        print(a,b,L,H,st,tt,flush=True)
out['tri']=sum(v['L'] for v in out['pairs'].values())/3
out['log108']=math.log(108); out['margin']=out['tri']-out['log108']
print('margin',out['margin'],'tri',out['tri'],flush=True)
json.dump(out,open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/red_team_2_108_out.json','w'),indent=2)
print('DONE')
