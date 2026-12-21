#!/usr/bin/env python3
r"""Matrix-free log-det barrier solver for the dual theta SDP of G'.

Dual of theta(G'):  min y  s.t.
  M(y,lambda) = y I - J + sum_{edge orbit e} lambda_e A_e  >= 0,
where A_e is the sum of E_ij+E_ji over the undirected edge orbit e.

By G0 symmetry (order 72), on each isotypic block rho of dimension d_rho
and multiplicity m_rho, M restricts to I_{d_rho} tensor S_rho with
S_rho = V0_rho^H M V0_rho (m_rho x m_rho).
Barrier: min y - mu * sum_rho d_rho logdet S_rho.
Gradient w.r.t. lambda uses Z = sum_rho d_rho V0 S_rho^{-1} V0^H.
"""
import itertools, json, os, sys, time
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "outputs")
P = 7
S_EDGE = {(0,1),(0,6),(1,0),(1,1),(1,6),(2,4),(2,5),(2,6),(3,1),(3,2),(3,3),(3,4),
          (3,5),(3,6),(4,1),(4,2),(4,3),(4,4),(4,5),(4,6),(5,1),(5,2),(5,3),
          (6,0),(6,1),(6,6)}
T_SET = S_EDGE | {(0, 0)}


def build_graph_orbits():
    non = [(x1,x2,y1,y2) for x1 in range(7) for x2 in range(7)
           for y1 in range(7) for y2 in range(7)
           if not ((x1,x2) in T_SET and (y1,y2) in T_SET)]
    N = len(non); idx = {v:i for i,v in enumerate(non)}
    # adjacency edges unordered
    edges = []
    for i in range(N):
        u = non[i]
        for j in range(i+1, N):
            v = non[j]
            d = ((u[0]-v[0])%7,(u[1]-v[1])%7,(u[2]-v[2])%7,(u[3]-v[3])%7)
            if (d[0],d[1]) in T_SET and (d[2],d[3]) in T_SET:
                edges.append((i,j))
    # group of order 72 perms
    def mul(g,h):
        a,b,c,d=g; e,f,k,l=h
        return ((a*e+b*k)%7,(a*f+b*l)%7,(c*e+d*k)%7,(c*f+d*l)%7)
    def mat_act(g,v):
        a,b,c,d=g
        return ((a*v[0]+b*v[1])%7,(c*v[0]+d*v[1])%7)
    g0=(0,4,6,2); powg=[(1,0,0,1)]
    for _ in range(5): powg.append(mul(powg[-1],g0))
    perms=[]
    for j1 in range(6):
        for j2 in range(6):
            for sw in (0,1):
                perm=[]
                for v in non:
                    a=mat_act(powg[j1],(v[0],v[1])); b=mat_act(powg[j2],(v[2],v[3]))
                    if sw: a,b=b,a
                    perm.append(idx[(a[0],a[1],b[0],b[1])])
                perms.append(np.array(perm,dtype=np.int32))
    # edge orbits
    edge_set = set(edges)
    seen = {}  # edge -> orbit id
    orbit_reps = []
    for e in edges:
        if e in seen: continue
        oid = len(orbit_reps); orbit_reps.append(e)
        i,j = e
        stack=[e]
        while stack:
            a,b=stack.pop()
            if (a,b) in seen: continue
            seen[(a,b)] = oid
            # apply all group elements to (a,b)
            for perm in perms:
                p,q=perm[a],perm[b]
                if p>q: p,q=q,p
                if (p,q) in edge_set and (p,q) not in seen:
                    stack.append((p,q))
        # BFS simpler: we need full orbit; above stack while but generators? applying all group to each is okay closure since group finite; but may add each
    # check all edges assigned; the stack approach applies all perms so orbit complete
    assert len(seen)==len(edges), (len(seen), len(edges))
    orb_unord = np.array([seen[e] for e in edges], dtype=np.int32)
    E = len(orbit_reps)
    # directed ordered edge arrays
    di = [e[0] for e in edges] + [e[1] for e in edges]
    dj = [e[1] for e in edges] + [e[0] for e in edges]
    do = list(orb_unord) + list(orb_unord)
    di=np.array(di,dtype=np.int64); dj=np.array(dj,dtype=np.int64); do=np.array(do,dtype=np.int64)
    edge_idx = di*N + dj
    return N, E, edge_idx, do, orb_unord, edges


def main():
    t0=time.time()
    N, E, edge_idx, edge_orb, orb_unord, edges = build_graph_orbits()
    print("N",N,"edges",len(edges),"edge orbits",E,"time",time.time()-t0,flush=True)
    # load bases
    meta = json.load(open(os.path.join(OUT, "gprime_adapted_bases_meta.json"))) if os.path.exists(os.path.join(OUT,"gprime_adapted_bases_meta.json")) else None
    # bases are in phase4 outputs of this dir (created by fast script)
    dat = np.load(os.path.join(OUT, "gprime_adapted_bases.npz"))
    if meta is None:
        meta = {"irreps": [{"label": f"i{i}", "d": 1, "m": dat[f"V0_{i}"].shape[1]} for i in range(len([k for k in dat.files if k.startswith("V0_")])) ]}
    blocks = []
    for i, irr in enumerate(meta["irreps"]):
        V0 = dat[f"V0_{i}"]
        V1 = dat.get(f"V1_{i}", None)
        blocks.append({"i":i,"label":irr["label"],"d":irr["d"],"m":irr["m"],"V0":V0,"V1":V1})
    Vcols = [b["V0"] for b in blocks]
    Vall = np.hstack(Vcols)  # N x sum m = 1002
    print("Vall",Vall.shape,flush=True)
    # precompute slices
    sl = []
    pos=0
    for b in blocks:
        m=b["m"]; sl.append((pos,pos+m)); pos+=m
    sum_m = pos
    def evaluate(x, mu, need_grad=True):
        y = x[0]; lam = x[1:]
        # build M dense
        M = np.full((N, N), -1.0, dtype=np.float64)
        np.fill_diagonal(M, y-1.0)
        M.flat[edge_idx] += lam[edge_orb]
        MV = M @ Vall  # N x sum_m
        Slist=[]; logdet=0.0; trSinv=0.0
        for b,(s,e) in zip(blocks,sl):
            V0=b["V0"]
            S = V0.conj().T @ MV[:,s:e]
            S = (S + S.conj().T)/2
            # cholesky/eig check positive definite
            try:
                w = np.linalg.eigvalsh(S)
            except Exception:
                return 1e300, None
            if w[0] <= 1e-12:
                return 1e300, None
            sign, ld = np.linalg.slogdet(S)
            if sign <= 0:
                return 1e300, None
            logdet += np.real(ld)*b["d"]
            if need_grad:
                Sinv = np.linalg.inv(S)
                trSinv += b["d"]*np.real(np.trace(Sinv))
                Slist.append((b,Sinv))
        f = y - mu*logdet
        if not need_grad:
            return f, None
        grad = np.zeros_like(x)
        grad[0] = 1.0 - mu*trSinv
        # Z = sum d V0 Sinv V0^H
        Z = np.zeros((N,N), dtype=np.complex128)
        for b,Sinv in Slist:
            V0=b["V0"]
            Z += b["d"] * (V0 @ Sinv @ V0.conj().T)
        zi = Z.flat[edge_idx]
        ge = -mu * np.bincount(edge_orb, weights=np.real(zi), minlength=E)
        grad[1:] = ge
        return f, grad
    x = np.zeros(E+1); x[0]=2000.0
    f,g = evaluate(x, 1.2)
    print("start f",f,"gy",g[0],"max|gλ|",np.max(np.abs(g[1:])),"time",time.time()-t0,flush=True)
    # quick check finite diff
    # path following
    mu = 1.2
    log=[]
    for outer in range(12):
        it=[0]
        def fun(z):
            it[0]+=1
            fv,gv = evaluate(z, mu, True)
            if not np.isfinite(fv) or fv>=1e290:
                return 1e290, np.zeros_like(z)
            return fv,gv
        res = minimize(fun, x, jac=True, method="L-BFGS-B",
                       options={"maxiter": 80, "maxfun": 200, "ftol": 1e-12, "gtol": 1e-7, "maxls": 20})
        x = res.x
        fv,gv = evaluate(x, mu, True)
        # check min eig of S
        y=x[0]; lam=x[1:]
        M = np.full((N,N), -1.0); np.fill_diagonal(M, y-1.0); M.flat[edge_idx] += lam[edge_orb]
        MV = M @ Vall
        mineig=1e9
        for b,(s,e) in zip(blocks,sl):
            S=b["V0"].conj().T @ MV[:,s:e]; S=(S+S.conj().T)/2
            mineig=min(mineig,float(np.linalg.eigvalsh(S)[0]))
        print(f"mu={mu:.2e} outer={outer} nit={it[0]} f={fv:.10g} y={x[0]:.10g} gy={gv[0]:.2e} maxg={np.max(np.abs(gv[1:])):.2e} mineig={mineig:.2e} t={time.time()-t0:.1f}s",flush=True)
        log.append({"mu":mu,"outer":outer,"nit":it[0],"f":float(fv),"y":float(x[0]),"mineig":mineig})
        mu *= 0.25
    out={"N":N,"edges":len(edges),"edge_orbits":E,"dual_y":float(x[0]),
         "lambda":x[1:].tolist(),"log":log,"seconds":time.time()-t0}
    with open(os.path.join(OUT,"gprime_theta_barrier_result.json"),"w") as fh:
        json.dump(out,fh,indent=1)
    print("final y",x[0],"seconds",time.time()-t0)


if __name__ == "__main__":
    main()
