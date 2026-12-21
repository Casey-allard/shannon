"""Exact pair-slice optimization for the k=1 (coord0) fiber ring of the d6 seed.
For adjacent slices (a,a+1), with outer neighbors T_{a-1}, T_{a+2} fixed, any feasible
replacement is an independent set U in Z7^5 contained in
B = (comp N(T_{a-1})) union (comp N(T_{a+2})); conversely any independent U subset B
can be partitioned into new T_a (points allowed by T_{a-1}) and T_{a+1} (allowed by T_{a+2}).
So optimum = alpha(B). Solved exactly by MILP (SciPy/HiGHS)."""
import os, json, time, itertools, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
HERE=os.path.dirname(os.path.abspath(__file__))
START=os.path.normpath(os.path.join(HERE,"..","..","START_d6_M1120.json"))
with open(START) as f: d0=json.load(f)
pts=[tuple(int(x) for x in p) for p in d0["points"]]
slices=[set() for _ in range(7)]
for p in pts: slices[p[0]].add(tuple(p[1:]))
N5=7**5; W5=(7**np.arange(5)).astype(np.int64)
OFF5=np.array(list(itertools.product((-1,0,1),repeat=5)),dtype=np.int64)
# neighbor table for Z7^5
DIG5=np.empty((N5,5),dtype=np.int8)
for j in range(5): DIG5[:,j]=(np.arange(N5)//(7**j))%7
NB5=np.empty((N5,len(OFF5)),dtype=np.int32)
for c0 in range(0,N5,1024):
    X=DIG5[c0:c0+1024].astype(np.int32)
    tmp=(X[:,None,:]+OFF5.astype(np.int32)[None,:,:])%7
    NB5[c0:c0+len(X)]=tmp@(W5.astype(np.int32))
def enc(pt):
    v=0
    for j in range(5): v+=int(pt[j])*(7**j)
    return v
def dec(v):
    return tuple(int(x) for x in DIG5[v])
def N_of_set(S):
    out=np.zeros(N5,dtype=bool)
    for p in S: out[NB5[enc(p)]]=True
    return out
inB=None; idxmap=None
def alpha_B(B, time_limit=60.0):
    global inB, idxmap
    m=len(B)
    inB=np.zeros(N5,dtype=bool); inB[B]=True
    idxmap=np.full(N5,-1,dtype=np.int32); idxmap[B]=np.arange(m,dtype=np.int32)
    rows=[]; cols=[]
    for i,u in enumerate(B):
        nb=NB5[u]
        js=idxmap[nb]
        mask=js>i
        js=js[mask]
        if len(js):
            rows.append(np.full(len(js),i,dtype=np.int32)); cols.append(js)
    if rows:
        ri=np.concatenate(rows); ci=np.concatenate(cols)
        # each edge appears twice? For each u, nb includes each neighbor once. Since we take j>i, each unordered edge once.
        r=len(ri)
        A=coo_matrix((np.ones(2*r,dtype=np.float64),(np.concatenate([np.arange(r),np.arange(r)]),np.concatenate([ri,ci]))),shape=(r,m)).tocsr()
        cons=LinearConstraint(A,-np.inf,np.ones(r))
    else:
        cons=None
    t0=time.time()
    res=milp(c=-np.ones(m),constraints=cons,integrality=np.ones(m),bounds=Bounds(0,1),
             options={"time_limit":time_limit,"disp":False,"presolve":True})
    dt=time.time()-t0
    alpha=-res.fun if res.fun is not None else None
    return res, alpha, dt
if __name__=="__main__":
    out={}
    for a in range(7):
        Ta=slices[a]; Tb=slices[(a+1)%7]; Tm=slices[(a-1)%7]; Tp=slices[(a+2)%7]
        Nm=N_of_set(Tm); Np=N_of_set(Tp)
        B=np.nonzero((~Nm)|(~Np))[0].astype(np.int32)
        cur=len(Ta)+len(Tb)
        print(f"pair ({a},{(a+1)%7}): current={cur} |B|={len(B)}",flush=True)
        res,alpha,dt=alpha_B(B,time_limit=float(os.environ.get("PAIR_TL","45")))
        print(f"   alpha(B)={alpha} status={res.status} msg={res.message[:50]} t={dt:.1f}s nodes={getattr(res,'mip_node_count',None)}",flush=True)
        out[a]={"pair":[a,(a+1)%7],"current":cur,"Bsize":len(B),"alpha":alpha,"status":int(res.status),"time":dt}
        if res.x is not None and alpha is not None and int(round(alpha))>cur:
            U=[int(B[i]) for i in range(len(B)) if round(res.x[i])==1]
            assert len(U)==int(round(alpha))
            allowed_a=np.zeros(N5,dtype=bool); allowed_a[W5_global:=np.arange(N5)]=True
            # allowed for slice a = not in N(T_{a-1}); allowed for a+1 = not in N(T_{a+2})
            allow_a=~Nm; allow_b=~Np
            newTa=[]; newTb=[]
            ok=True
            for u in U:
                if allow_a[u]: newTa.append(dec(u))
                elif allow_b[u]: newTb.append(dec(u))
                else: ok=False
            print("   partition ok",ok,"|newTa|",len(newTa),"|newTb|",len(newTb))
            if ok:
                new_slices=[set(x) for x in slices]
                new_slices[a]=set(newTa); new_slices[(a+1)%7]=set(newTb)
                newpts=[]
                for s in range(7):
                    for t in new_slices[s]: newpts.append((s,)+t)
                import d6_tools as T
                v=T.verify_two(newpts)
                print("   new total",len(newpts),"verify",v["both_ok"],v)
                out[a].update({"new_M":len(newpts),"verify_ok":v["both_ok"],"new_pts":newpts})
                with open(os.path.join(HERE,"output",f"pair_{a}_M{len(newpts)}.json"),"w") as f:
                    json.dump({"pair":[a,(a+1)%7],"M":len(newpts),"points":newpts,"verify":v},f)
        sys.stdout.flush()
        with open(os.path.join(HERE,"output","pair_opt.json"),"w") as f: json.dump({str(k):{kk:vv for kk,vv in v.items() if kk!="new_pts"} for k,v in out.items()},f,indent=2)
