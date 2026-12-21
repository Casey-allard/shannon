#!/usr/bin/env python3
r"""Optimized matrix-free log-det barrier for the theta dual of G'.

M = y I - J + E_lambda, E_lambda supported on edge orbits (symmetric,
same value lambda_e per undirected orbit).  Isotypic blocks:
S_rho = y I_m - a_rho a_rho^H + V0^H E V0,  a_rho = V0^H 1.
Uses scipy.sparse E @ Vall (nnz~8.9e5) instead of dense M @ Vall.
Caches edge-orbit structure to outputs/gprime_edge_orbits.npz.
"""
import itertools, json, os, sys, time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "outputs")
S_EDGE = {(0,1),(0,6),(1,0),(1,1),(1,6),(2,4),(2,5),(2,6),(3,1),(3,2),(3,3),(3,4),
          (3,5),(3,6),(4,1),(4,2),(4,3),(4,4),(4,5),(4,6),(5,1),(5,2),(5,3),
          (6,0),(6,1),(6,6)}
T_SET = S_EDGE | {(0, 0)}


def get_graph_orbits():
    cache = os.path.join(OUT, "gprime_edge_orbits.npz")
    if os.path.exists(cache):
        d = np.load(cache)
        return int(d["N"]), int(d["E"]), d["edge_idx"], d["edge_orb"], d["edges"]
    t0 = time.time()
    non = [(x1,x2,y1,y2) for x1 in range(7) for x2 in range(7)
           for y1 in range(7) for y2 in range(7)
           if not ((x1,x2) in T_SET and (y1,y2) in T_SET)]
    N = len(non); idx = {v:i for i,v in enumerate(non)}
    edges=[]
    for i in range(N):
        u=non[i]
        for j in range(i+1,N):
            v=non[j]
            dd=((u[0]-v[0])%7,(u[1]-v[1])%7,(u[2]-v[2])%7,(u[3]-v[3])%7)
            if (dd[0],dd[1]) in T_SET and (dd[2],dd[3]) in T_SET:
                edges.append((i,j))
    def mul(g,h):
        a,b,c,d=g; e,f,k,l=h
        return ((a*e+b*k)%7,(a*f+b*l)%7,(c*e+d*k)%7,(c*f+d*l)%7)
    def act(g,v):
        a,b,c,d=g
        return ((a*v[0]+b*v[1])%7,(c*v[0]+d*v[1])%7)
    g0=(0,4,6,2); powg=[(1,0,0,1)]
    for _ in range(5): powg.append(mul(powg[-1],g0))
    perms=[]
    for j1 in range(6):
        for j2 in range(6):
            for sw in (0,1):
                p=[]
                for v in non:
                    a=act(powg[j1],(v[0],v[1])); b=act(powg[j2],(v[2],v[3]))
                    if sw: a,b=b,a
                    p.append(idx[(a[0],a[1],b[0],b[1])])
                perms.append(np.array(p,dtype=np.int32))
    edge_set=set(edges); seen={}; reps=[]
    for e in edges:
        if e in seen: continue
        oid=len(reps); reps.append(e)
        orb=set()
        for p in perms:
            a,b=p[e[0]],p[e[1]]
            if a>b: a,b=b,a
            orb.add((a,b))
        for x in orb: seen[x]=oid
    orb_unord=np.array([seen[e] for e in edges],dtype=np.int32)
    E=len(reps)
    di=[e[0] for e in edges]+[e[1] for e in edges]
    dj=[e[1] for e in edges]+[e[0] for e in edges]
    do=list(orb_unord)+list(orb_unord)
    edge_idx=np.array(di,dtype=np.int64)*N+np.array(dj,dtype=np.int64)
    edge_orb=np.array(do,dtype=np.int32)
    np.savez_compressed(cache,N=N,E=E,edge_idx=edge_idx,edge_orb=edge_orb,
                        edges=np.array(edges,dtype=np.int32))
    print("orbit build",time.time()-t0,"E",E,flush=True)
    return N,E,edge_idx,edge_orb,np.array(edges,dtype=np.int32)


def main():
    t0=time.time()
    N,E,edge_idx,edge_orb,edges = get_graph_orbits()
    print("N",N,"edges",len(edges),"E",E,flush=True)
    meta=json.load(open(os.path.join(OUT,"gprime_adapted_bases_meta.json")))
    dat=np.load(os.path.join(OUT,"gprime_adapted_bases.npz"))
    blocks=[]
    for i,irr in enumerate(meta["irreps"]):
        blocks.append({"d":irr["d"],"m":irr["m"],"V0":dat[f"V0_{i}"].astype(np.complex128)})
    Vall=np.hstack([b["V0"] for b in blocks])
    sl=[]; pos=0
    for b in blocks:
        sl.append((pos,pos+b["m"])); pos+=b["m"]
    assert pos==Vall.shape[1]
    onesV = Vall.conj().T @ np.ones(N, dtype=np.complex128)  # sum hstack m
    avec=[onesV[s:e] for (s,e) in sl]
    # sparse E structure: rows i*j? edge_idx flat ordered; use coo
    rows = edge_idx // N
    cols = edge_idx % N
    # make csr pattern
    Ecsr_pattern = sp.csr_matrix((np.ones(len(edge_idx)), (rows, cols)), shape=(N,N))
    def evaluate(x, mu, need_grad=True):
        y=float(x[0]); lam=x[1:]
        # E sparse data = lam[edge_orb]
        Ecsr = sp.csr_matrix((lam[edge_orb], (rows, cols)), shape=(N,N))
        EV = Ecsr.dot(Vall)
        logdet=0.0; trSinv=0.0; Slist=[]
        for b,(s,e) in zip(blocks,sl):
            m=b["m"]; V0=b["V0"]
            S = V0.conj().T @ EV[:,s:e]
            S = (S+S.conj().T)*0.5
            a=avec[sl.index((s,e))]
            S += y*np.eye(m) - np.outer(a,a.conj())
            # wait S = V0^H(E+yI-J)V0 = V0^H E V0 + y I - a a^H
            S=(S+S.conj().T)*0.5
            w=np.linalg.eigvalsh(S)
            if w[0] <= 1e-11:
                return 1e250, None
            sign,ld=np.linalg.slogdet(S)
            if sign<=0:
                return 1e250,None
            logdet += float(np.real(ld))*b["d"]
            if need_grad:
                Sinv=np.linalg.inv(S)
                trSinv += b["d"]*float(np.real(np.trace(Sinv)))
                Slist.append((b,Sinv))
        f=y-mu*logdet
        if not need_grad: return f,None
        grad=np.zeros_like(x)
        grad[0]=1.0-mu*trSinv
        Z=np.zeros((N,N),dtype=np.complex128)
        for b,Sinv in Slist:
            V0=b["V0"]
            Z += b["d"]*(V0 @ Sinv @ V0.conj().T)
        vals=np.real(Z.flat[edge_idx])
        grad[1:]=-mu*np.bincount(edge_orb,weights=vals,minlength=E)
        return f,grad
    x=np.zeros(E+1); x[0]=2000.0
    f,g=evaluate(x,0.1)
    print("start f",f,"gy",g[0],"maxg",np.max(np.abs(g[1:])),flush=True)
    log=[]; mu=0.1
    for outer in range(8):
        it=[0]
        def fun(z):
            it[0]+=1
            fv,gv=evaluate(z,mu,True)
            if gv is None: return 1e250,np.zeros_like(z)
            return fv,gv
        res=minimize(fun,x,jac=True,method="L-BFGS-B",
                     options={"maxiter":40,"maxfun":120,"ftol":1e-11,"gtol":1e-6,"maxls":15})
        x=res.x; fv,gv=evaluate(x,mu,True)
        # min eig
        y=x[0]; lam=x[1:]
        Ecsr=sp.csr_matrix((lam[edge_orb],(rows,cols)),shape=(N,N)); EV=Ecsr.dot(Vall)
        mineig=1e9
        for b,(s,e) in zip(blocks,sl):
            V0=b["V0"]; m=b["m"]
            S=V0.conj().T@EV[:,s:e]; S=(S+S.conj().T)*0.5
            a=avec[sl.index((s,e))]; S+=y*np.eye(m)-np.outer(a,a.conj()); S=(S+S.conj().T)*0.5
            mineig=min(mineig,float(np.linalg.eigvalsh(S)[0]))
        print(f"mu={mu:.3g} outer={outer} nit={it[0]} f={fv:.8g} y={x[0]:.8g} gy={gv[0]:.2e} maxg={np.max(np.abs(gv[1:])):.2e} mineig={mineig:.2e} t={time.time()-t0:.1f}",flush=True)
        log.append({"mu":mu,"outer":outer,"nit":it[0],"f":float(fv),"y":float(x[0]),"mineig":mineig})
        mu*=0.2
    out={"N":N,"E":E,"dual_y":float(x[0]),"lambda":x[1:].tolist(),"log":log,"seconds":time.time()-t0}
    with open(os.path.join(OUT,"gprime_theta_barrier_result.json"),"w") as fh:
        json.dump(out,fh,indent=1)
    print("final y",x[0],"seconds",time.time()-t0)

if __name__=="__main__":
    main()
