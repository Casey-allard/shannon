import os, sys, json, time, warnings
import numpy as np
import cvxpy as cp
ROOT="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
PRIOR=os.path.join(ROOT,"research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2")
sys.path.insert(0, os.path.join(PRIOR,"common"))
import c7sq
NV=c7sq.NV; VERT=c7sq.VERT
def cdist(a,b):
    d=abs((a-b)%7); return min(d,7-d)
def orb(u,v):
    a=cdist(VERT[u][0],VERT[v][0]); b=cdist(VERT[u][1],VERT[v][1])
    return tuple(sorted((a,b)))
ORBITS=[(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
CONF={(0,0),(0,1),(1,1)}
PAIR_ORB=np.array([[ORBITS.index(orb(u,v)) for v in range(NV)] for u in range(NV)])
OM=np.array([[[1.0 if PAIR_ORB[u,v]==k else 0.0 for v in range(NV)] for u in range(NV)] for k in range(10)])
ONE=np.ones(NV)
m=11
def build():
    p=cp.Variable(10); q=cp.Variable(10)
    P=sum(p[k]*OM[k] for k in range(10)); Q=sum(q[k]*OM[k] for k in range(10))
    base=[P-Q>>0, P+(m-1)*Q>>0, P>=0, Q>=0, (P-Q)@ONE==0]
    for k,o in enumerate(ORBITS):
        if o in CONF: base.append(q[k]==0)
    base.append(49*p[0]==1)  # actual trace(P)=1
    return p,q,P,Q,base
def solve(pr):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL)
    return pr.status, [str(x.message) for x in w]
def report(pv,qv,tag):
    Pm=sum(pv[k]*OM[k] for k in range(10)); Qm=sum(qv[k]*OM[k] for k in range(10))
    ev1=np.linalg.eigvalsh((Pm-Qm+Pm.T-Qm.T)/2); ev2=np.linalg.eigvalsh((Pm+(m-1)*Qm+ (Pm+(m-1)*Qm).T)/2)
    print(tag,"TrP",np.trace(Pm).real,"TrQ",np.trace(Qm).real)
    print(tag,"eig P-Q: min",ev1.min(),"max",ev1.max(),"npos",int((ev1>1e-9).sum()),"trace",ev1.sum())
    print(tag,"eig P+10Q min",ev2.min(),"max",ev2.max(),"npos",int((ev2>1e-9).sum()),"trace",ev2.sum())
    print("  rank est(P-Q)",int((ev1>1e-8).sum()),"rank est(P+10Q)",int((ev2>1e-8).sum()),"TrG2",float(np.sum(ev1**2)+np.sum(ev2**2)))
    print("  top eig P-Q",np.round(ev1[-8:],6)); print("  top eig P+10Q",np.round(ev2[-8:],6))
    return ev1,ev2
p,q,P,Q,base=build()
pr=cp.Problem(cp.Minimize(0),base); t0=time.time(); st,w=solve(pr); print("feas",st,"t",round(time.time()-t0,2),"warn",w)
pv=np.array(p.value).ravel(); qv=np.array(q.value).ravel(); print("p",np.round(pv,9)); print("q",np.round(qv,9)); print("diag vals",np.diag(sum(pv[k]*OM[k] for k in range(10)))[:3])
report(pv,qv,"feas")
# min lmax(P-Q)
t=cp.Variable(); cons=[P-Q << t*np.eye(NV), t>=0]+base
pr2=cp.Problem(cp.Minimize(t),cons); t0=time.time(); st,w=solve(pr2); print("min lmax(P-Q)",st,t.value,"rank lb",1/t.value if t.value else None,"warn",w,"t",round(time.time()-t0,2))
# min lmax(P+10Q)
t2=cp.Variable(); cons2=[P+(m-1)*Q << t2*np.eye(NV), t2>=0]+base
pr3=cp.Problem(cp.Minimize(t2),cons2); t0=time.time(); st,w=solve(pr3); print("min lmax(P+10Q)",st,t2.value,"rank lb",1/t2.value if t2.value else None,"warn",w,"t",round(time.time()-t0,2))
for name,obj in [("max_sumQ",cp.Maximize(cp.sum(Q))),("min_sumQ",cp.Minimize(cp.sum(Q)))]:
    prx=cp.Problem(obj,base); t0=time.time(); st,w=solve(prx); print(name,st,prx.value,"warn",w,"t",round(time.time()-t0,2)); print("  p",np.round(np.array(p.value).ravel(),7)); print("  q",np.round(np.array(q.value).ravel(),7))
