"""Test whether a row-fibre support S0 (size 23, 0/1) is realizable as a code in Q^2:
function f:S0->Z7^2 with f(x)-f(x') in A (non-adjacent distinct differences) for every
edge xx' of Q[S0], where A = Z7^2 minus (S union {0})."""
import numpy as np, sys, json, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix, vstack
B3=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
def qrep(v):
    v0=v[0]%7; return ((v[1]-v0*2)%7,(v[2]-v0*3)%7)
S=set(qrep(x) for x in B3); S0set=S|{(0,0)}
V=[(a,b) for a in range(7) for b in range(7)]; idx={g:i for i,g in enumerate(V)}
A=[g for g in V if g not in S0set]
Aidx=[idx[g] for g in A]
def edges_S0(S0):
    E=[]
    for i in range(len(S0)):
        for j in range(i+1,len(S0)):
            x,y=V[S0[i]],V[S0[j]]
            if ((x[0]-y[0])%7,(x[1]-y[1])%7) in S: E.append((i,j))
    return E
def realizable_backtrack(S0, time_limit=30.0):
    E=edges_S0(S0); n=len(S0)
    nbrs=[[] for _ in range(n)]
    for i,j in E: nbrs[i].append(j); nbrs[j].append(i)
    # domains as bitsets over allowed values? use sets
    dom=[set(range(49)) for _ in range(n)]
    assign=[None]*n
    t0=time.time(); nodes=0
    def propagate(dom, queue):
        # AC-3: for edge i-j, remove y from dom[i] if no y' in dom[j] with y'-y in A
        while queue:
            i,j=queue.pop()
            # compute allowed support
            newdom=set()
            for y in dom[i]:
                ok=False
                for a in Aidx:
                    yp=idx[((V[y][0]+V[a][0])%7,(V[y][1]+V[a][1])%7)]
                    if yp in dom[j]: ok=True; break
                if ok: newdom.add(y)
            if len(newdom)<len(dom[i]):
                dom[i]=newdom
                if not newdom: return False
                for k in nbrs[i]:
                    if k!=j: queue.append((k,i))
        return True
    # initial AC
    dom=[set(d) for d in dom]
    if not propagate(dom,[(i,j) for i,j in E]+[(j,i) for i,j in E]): return {"realizable":False,"nodes":0,"time":0}
    import sys
    sys.setrecursionlimit(10000)
    def search(dom):
        nonlocal nodes
        nodes+=1
        if time.time()-t0>time_limit: raise TimeoutError
        # pick unassigned vertex with smallest domain
        best=None; bd=None
        for i in range(n):
            if assign[i] is None:
                if bd is None or len(dom[i])<len(bd): best=i; bd=dom[i]
        if best is None: return True
        for y in list(bd):
            assign[best]=y
            # restrict neighbors
            newdom=[set(d) for d in dom]
            newdom[best]={y}
            ok=True
            for k in nbrs[best]:
                # allowed y' for k: y' in dom[k] with y'-y in A
                allowed=set()
                for a in Aidx:
                    yp=idx[((V[y][0]+V[a][0])%7,(V[y][1]+V[a][1])%7)]
                    if yp in newdom[k]: allowed.add(yp)
                if not allowed: ok=False; break
                newdom[k]=allowed
            if ok and propagate(newdom,[(j,best) for j in nbrs[best]]+[(best,j) for j in nbrs[best]]):
                if search(newdom): return True
            assign[best]=None
        return False
    try:
        ok=search([set(d) for d in dom])
        return {"realizable":bool(ok),"nodes":nodes,"time":time.time()-t0}
    except TimeoutError:
        return {"realizable":None,"nodes":nodes,"time":time.time()-t0,"timeout":True}
def realize_milp(S0, time_limit=60):
    E=edges_S0(S0); n=len(S0); nv=n*49
    rows=[];cols=[];data=[];ub=[];lb=[];r=0
    # sum_y z_{x,y}=1
    for i in range(n):
        for y in range(49): rows.append(r); cols.append(i*49+y); data.append(1.0)
        lb.append(1.0); ub.append(1.0); r+=1
    # z_{x,y} <= sum_{a in A} z_{x',y+a} for each edge (i,j) and each direction
    for (i,j) in E:
        for (u,v) in [(i,j),(j,i)]:
            for y in range(49):
                rows.append(r); cols.append(u*49+y); data.append(1.0)
                for a in Aidx:
                    yp=idx[((V[y][0]+V[a][0])%7,(V[y][1]+V[a][1])%7)]
                    rows.append(r); cols.append(v*49+yp); data.append(-1.0)
                ub.append(0.0); lb.append(-np.inf); r+=1
    A=csr_matrix((data,(rows,cols)),shape=(r,nv))
    res=milp(c=np.zeros(nv),integrality=np.ones(nv),bounds=Bounds(0,1),constraints=LinearConstraint(A,lb,ub),options={"time_limit":time_limit})
    out={"status":int(res.status),"message":str(res.message),"n":n,"edges":len(E),"rows":r}
    if res.x is not None:
        out["f"]=[]
        for i in range(n):
            ys=[y for y in range(49) if res.x[i*49+y]>0.5]
            out["f"].append((int(S0[i]),int(ys[0]) if len(ys)==1 else -1))
    return out
if __name__=="__main__":
    # parse Pod V receipt m vector
    import re
    txt=open('../../../../phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt').read() if False else None
