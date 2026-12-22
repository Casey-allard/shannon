#!/usr/bin/env python3
"""Phase97 w1: H_A fixed points, q vectors, scalar coset tables, asymptotic rates."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import lib96 as L
OUT=HERE.parent/"outputs"
F2A=[("n21",21),("n12",12)]

def coset_rows(Aname,code):
    if int(Aname[1:])==12:
        T=L.L.ternary(12); Tm=L.L.ternary_mod(12).astype(np.int32)
        S=(Tm@L.M.K12_NP.T.astype(np.int32))%7
        cc=L.L.encode_mod7(S)
        idx=np.flatnonzero(cc==code); rows=T[idx]; wt=(rows!=0).sum(axis=1).astype(np.int16)
        return rows,wt
    E=L.L.N21CosetEngine(); return E.coset(int(code))

def q_float_alt(Aname,c):
    """conditional nonzero probs for coset c*t."""
    t=L.TSTAR[Aname]
    code=int(L.L.encode_mod7(((c*t)%7)[None,:])[0])
    rows,wt=coset_rows(Aname,code)
    w=L.U**wt.astype(np.float64); Z=float(w.sum())
    return np.array([float(w[rows[:,k]!=0].sum()/Z) for k in range(rows.shape[1])]),int(len(rows)),float(Z)

def main():
    t0=time.time()
    res={}
    atoms={}
    for name in ("n3","n6","n9","n12","n15","n18","n21"):
        B=L.build_B(name)
        bc,allc=L.max_coordinate_pnz(B)
        atoms[int(name[1:])]=dict(R=float(B["R_phi"]),pmax=float(bc["pnz"]),j=int(bc["j"]),
            R2=float(B["R2"]),RJ=float(B["RJ"]),Rfull=float(B["Rfull"]),Ea=float(B["Ea"]),
            target=float(B["target"]),Cfull=float(B["Cfull"]),Z=float(B["Z"]))
    # scalar coset tables all c
    tabs={}
    for Aname,_ in F2A:
        tab=L.scalar_coset_table(Aname)
        tabs[Aname]=[float(x) for x in tab]
    # q for cosets 0 and c*t for c=1..6
    Q={}
    qstats={}
    for Aname,_ in F2A:
        Q[Aname]={}
        qstats[Aname]={}
        for c in range(7):
            q,size,Z=q_float_alt(Aname,c)
            Q[Aname][c]=q
            qstats[Aname][str(c)]=dict(size=size,Z=Z,qmax=float(q.max()),qargmax=int(q.argmax()),
                                       q05=[float(q[k]) for k in range(len(q))])
    # primary H maps for c=0,1
    fixed={}
    for Aname,nA in F2A:
        q0=Q[Aname][0]; q1=Q[Aname][1]
        # G(p)=max_k (1-p)q0[k]+p q1[k]; p* = min p with G(p)<=p (and check fixed via iteration)
        best=None
        for k in range(len(q0)):
            if q1[k]>q0[k]:
                pk=q0[k]/(1.0+q0[k]-q1[k])
                pk=min(max(pk,0.0),1.0)
                if best is None or pk>best[0]:
                    pass
                # determine if k is argmax at pk
                v=(1-pk)*q0+pk*q1
                if abs(v[k]-v.max())<1e-12:
                    if best is None or pk>best[0]:
                        best=(pk,k)
        # bisection root of H(p)-p (smallest)
        lo,hi=0.0,1.0
        def G(p): return float(((1-p)*q0+p*q1).max())
        for _ in range(200):
            mid=0.5*(lo+hi)
            if G(mid)<=mid: hi=mid
            else: lo=mid
        pstar=hi
        # iterate from atoms
        iters={}
        for n0,p0 in [(3,atoms[3]["pmax"]),(18,atoms[18]["pmax"]),(21,atoms[21]["pmax"])]:
            p=p0; seq=[p]
            for it in range(60):
                pn,argk=H(Aname,p,Q) if False else (max(p,float(((1-p)*q0+p*q1).max())),int(((1-p)*q0+p*q1).argmax()))
                p=pn; seq.append(p)
            iters[str(n0)]=seq
        R0=tabs[Aname][0]; Rmin=min(tabs[Aname]); delta=R0-Rmin
        rho=(R0-delta*pstar)/nA
        fixed[Aname]=dict(nA=nA,R0=R0,Rmin=Rmin,delta=delta,argmin_c=int(np.argmin(tabs[Aname])),
                          pstar_candidate=best,pstar_bisect=pstar,
                          G_at_pstar=G(pstar),q0_argmax=int(q0.argmax()),q1_argmax=int(q1.argmax()),
                          q0_max=float(q0.max()),q1_max=float(q1.max()),
                          rho_f2=(R0-delta*pstar)/nA,iter_from=iters)
    res["atoms"]={str(k):v for k,v in atoms.items()}
    res["scalar_tables"]=tabs
    res["qstats"]=qstats
    res["fixed"]=fixed
    res["atom_rates"]={str(k):v["R"]/k for k,v in atoms.items()}
    for Aname,nA in F2A:
        res["atom_rates"][f"f2_{Aname}"]=fixed[Aname]["rho_f2"]
    # alt cosets: for each coset c, effective rate if map fixed point and gain tab[c]
    alt={}
    for Aname,nA in F2A:
        tab=tabs[Aname]; R0=tab[0]
        rows=[]
        for c in range(7):
            q=Q[Aname][c]
            # fixed point of H_c(p)=max(p,max_k (1-p)q0[k]+p qc[k])
            q0=Q[Aname][0]
            def Gc(p,c=c): return float(((1-p)*q0+p*Q[Aname][c]).max())
            lo,hi=0.0,1.0
            for _ in range(200):
                mid=0.5*(lo+hi)
                if Gc(mid)<=mid: hi=mid
                else: lo=mid
            ps=hi
            rows.append(dict(c=c,Rc=tab[c],loss_vs_R0=R0-tab[c],pstar_c=ps,
                             qmax_c=float(q.max()),rho_if_used=(R0+tab[c]-tab[0]-0)*0 if False else None))
        alt[Aname]=rows
    res["alt_cosets"]=alt
    res["elapsed"]=round(time.time()-t0,2)
    (OUT/"01_asymptotics.json").write_text(json.dumps(res,indent=1))
    print("atoms",{k:(v["R"],v["pmax"]) for k,v in atoms.items()})
    print("tables",tabs)
    for Aname in ("n21","n12"):
        f=fixed[Aname]
        print(Aname,"R0",f["R0"],"Rmin",f["Rmin"],"delta",f["delta"],"p*",f["pstar_bisect"],"cand",f["pstar_candidate"],"rho",f["rho_f2"])
        print(" alt cosets",[(r["c"],round(r["Rc"],9),round(r["loss_vs_R0"],6)) for r in alt[Aname]])
    print("elapsed",res["elapsed"])
if __name__=="__main__": main()
