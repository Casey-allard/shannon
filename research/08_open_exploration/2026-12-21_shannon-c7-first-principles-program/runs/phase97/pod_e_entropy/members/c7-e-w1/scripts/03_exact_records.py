#!/usr/bin/env python3
"""Phase97 w1: exact Decimal replay of the extended closure tower.

Uses Phase95 w1 exact factor/coset tokens (120-digit) and computes exact
coordinate pmax/q with u at 200-digit precision (context 210 digits), matching
the Phase96 05_nested_closure.py replay convention.  For every state of the
extended DP computes exact R_phi, R2, rank, pmax, D size and best-coordinate
class counts recursively; emits exact Decimal R_phi/R2 and compressed recipe
for every new record n>300, plus D sizes/rank for milestones.
"""
from __future__ import annotations
import importlib.util, json, os, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import lib96 as L
OUT=HERE.parent/"outputs"
P96_OUT=HERE.parents[4]/"phase96"/"pod_e_entropy"/"members"/"c7-e-w1"/"outputs"
spec=importlib.util.spec_from_file_location("ext97",str(HERE/"02_extend_closure.py"))
E=importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
F2A=[("n21",21),("n12",12)]
RA={"n21":7,"n12":4}

def coset_data(Aname):
    t=L.TSTAR[Aname]; out={}
    for c in (0,1,6):
        code=int(L.L.encode_mod7(((c*t)%7)[None,:])[0])
        if Aname=="n21":
            rows,wt=L.L.N21CosetEngine().coset(int(code))
        else:
            T=L.L.ternary(12); Tm=L.L.ternary_mod(12).astype(np.int32)
            S=(Tm@L.M.K12_NP.T.astype(np.int32))%7; cc=L.L.encode_mod7(S)
            idx=np.flatnonzero(cc==code); rows=T[idx].astype(np.int8); wt=(rows!=0).sum(axis=1).astype(np.int16)
        out[c]=(np.asarray(rows,dtype=np.int8),np.asarray(wt,dtype=np.int16))
    return out

def main():
    t0=time.time()
    N=int(os.environ.get("NMAX","10000"))
    getcontext().prec=180
    u1,ln1u,pi=L.L.dec_consts(200)
    assert getcontext().prec>=210
    asym=json.loads((OUT/"01_asymptotics.json").read_text())
    atoms={int(k):v for k,v in asym["atoms"].items()}
    tabs={A:asym["scalar_tables"][A] for A,_ in F2A}
    qf={A:[np.array(asym["qstats"][A]["0"]["q05"]),np.array(asym["qstats"][A]["1"]["q05"])] for A,_ in F2A}
    # DP states float (re-run, fast)
    dp,stats=E.closure(atoms,qf,tabs,N,verbose=False)
    # exact tokens
    dec=json.loads((L.P95_W1_OUT/"06_decimal_candidates.json").read_text())
    fac=dict(dec["factor_tokens"]); ct=dec["coset_tokens"]
    f6=L.M.build_factor_D("n6")
    st6=L.L.decimal_stats_D(f6["D"],f6["wt"],n=6,prec=200)
    fac["n6"]=dict(R_phi=str(st6["R_phi"]),R2=str(st6["R2"]))
    # exact atom data
    atom_ex={}
    for name in ("n3","n6","n9","n12","n15","n18","n21"):
        n=int(name[1:]); B=L.build_B(name); D=B["D"]; wt=B["wt"].astype(int)
        maxw=int(wt.max()); uw=[u1**w for w in range(maxw+1)]
        histall=np.bincount(wt,minlength=maxw+1)
        Z=sum((Decimal(int(x))*uw[w] for w,x in enumerate(histall) if x),Decimal(0))
        pm=None; jbest=None; countsbest=None
        for j in range(D.shape[1]):
            col=D[:,j]
            hist=np.bincount(wt[col!=0],minlength=maxw+1)
            num=sum((Decimal(int(x))*uw[w] for w,x in enumerate(hist) if x),Decimal(0))
            p=num/Z
            if pm is None or p>pm:
                pm=p; jbest=j
                countsbest=(int((col==0).sum()),int((col==1).sum()),int((col==-1).sum()))
        rk=int(L.rank_rows(np.asarray(B["K"],dtype=np.int64)%7)[0])
        atom_ex[n]=dict(name=name,n=n,p=pm,j=int(jbest),R=Decimal(fac[name]["R_phi"]),
                        R2=Decimal(fac[name]["R2"]),rank=rk,
                        Dsize=int(len(D)),counts=countsbest,Z=Z)
    # exact q for A cosets 0 and +t, and class counts for 0,+1,-1
    qex={}; cntex={}; szex={}
    for Aname in ("n21","n12"):
        cd=coset_data(Aname)
        qq=[]; cc={}; sz={}
        for c in (0,1):
            rows,wt=cd[c]; wt_np=wt.astype(int); maxw=int(wt_np.max())
            uw=[u1**w for w in range(maxw+1)]
            histall=np.bincount(wt_np,minlength=maxw+1)
            Z=sum((Decimal(int(x))*uw[w] for w,x in enumerate(histall) if x),Decimal(0))
            qk=[]
            for k in range(rows.shape[1]):
                mask=rows[:,k]!=0
                hist=np.bincount(wt_np[mask],minlength=maxw+1)
                qk.append(sum((Decimal(int(x))*uw[w] for w,x in enumerate(hist) if x),Decimal(0))/Z)
            qq.append(qk); sz[c]=int(len(rows))
            cv={}
            for val in (-1,0,1):
                cv[val]=[int((rows[:,k]==val).sum()) for k in range(rows.shape[1])]
            cc[c]=cv
        # coset -t counts and size (c=6)
        rows6,wt6=cd[6]; sz[6]=int(len(rows6))
        cv6={}
        for val in (-1,0,1):
            cv6[val]=[int((rows6[:,k]==val).sum()) for k in range(rows6.shape[1])]
        cc[6]=cv6
        qex[Aname]=qq; cntex[Aname]=cc; szex[Aname]=sz
        print("exact q ready",Aname,"sizes",sz,flush=True)
    # exact scalar tokens
    R0={A:Decimal(ct[f"{A}_0"]["R_phi"]) for A,_ in F2A}
    Rt={A:Decimal(ct[f"{A}_t"]["R_phi"]) for A,_ in F2A}
    R20={A:Decimal(ct[f"{A}_0"]["R2"]) for A,_ in F2A}
    R2t={A:Decimal(ct[f"{A}_t"]["R2"]) for A,_ in F2A}
    delta={A:R0[A]-Rt[A] for A,_ in F2A}
    dR2={A:R20[A]-R2t[A] for A,_ in F2A}
    print("R0",{A:str(R0[A])[:30] for A in R0},"delta",{A:str(delta[A])[:25] for A in delta},flush=True)
    # recursive exact evaluation per state id
    memo={}
    argk_mismatch=[]
    def ev(st):
        key=id(st)
        if key in memo: return memo[key]
        c=st.comp; kind=c[0]
        if kind=="atom":
            a=atom_ex[c[1]]
            res=(a["R"],a["R2"],a["p"],a["rank"],a["Dsize"],a["counts"])
        elif kind=="f2":
            A=c[1]; sm=c[3]; argk=c[4]
            Rm,R2m,pm,rkm,Dm,cm=ev(sm)
            q0=qex[A][0]; q1=qex[A][1]; nA=len(q0)
            vmax=None; kbest=0
            for k in range(nA):
                vk=(Decimal(1)-pm)*q0[k]+pm*q1[k]
                if vmax is None or vk>vmax: vmax=vk; kbest=k
            if kbest!=argk: argk_mismatch.append((A,argk,kbest))
            R=Rm+R0[A]-delta[A]*pm
            R2=R2m+R20[A]-dR2[A]*pm
            pnew=pm if pm>=vmax else vmax
            rk=rkm+RA[A]
            n0,np,nm=cm
            sz0=szex[A][0]; szt=szex[A][1]
            Dnew=n0*sz0+(np+nm)*szt
            if vmax>pm:
                # best coordinate in A block at kbest
                cn=[0,0,0]
                for u,ci in ((0,0),(1,1),(-1,2)):
                    cu=[cm[0],cm[1],cm[2]][ci]
                    if cu==0: continue
                    cs=0 if u==0 else (1 if u==1 else 6)
                    for vi,val in enumerate((0,1,-1)):
                        cn[vi]+=cu*cntex[A][cs][val][kbest]
                counts=tuple(cn)
            else:
                counts=(n0*sz0,np*szt,nm*szt)
            res=(R,R2,pnew,rk,Dnew,counts)
        elif kind=="add":
            sa,sb=c[1],c[2]
            Ra,R2a,pa,rka,Da,ca=ev(sa)
            Rb,R2b,pb,rkb,Db,cb=ev(sb)
            R=Ra+Rb; R2=R2a+R2b; rk=rka+rkb; D=Da*Db
            if pa>=pb:
                p=pa; counts=(ca[0]*Db,ca[1]*Db,ca[2]*Db)
            else:
                p=pb; counts=(cb[0]*Da,cb[1]*Da,cb[2]*Da)
            res=(R,R2,p,rk,D,counts)
        else: raise RuntimeError(kind)
        memo[key]=res
        return res
    # checks vs Phase96 exact
    ref=json.loads((P96_OUT/"05_nested_closure.json").read_text())
    refex=ref["exact"]
    checks={}
    maxdiff=Decimal(0); maxpdiff=Decimal(0); ncomp=0
    for ns,rv in refex.items():
        n=int(ns)
        if "error" in rv: continue
        st=min(dp[n].values(),key=lambda s:s.R)
        R,R2,p,rk,D,counts=ev(st)
        re=Decimal(rv["Rphi"]); pe=Decimal(rv["pmax"])
        d=abs(R-re); dpd=abs(p-pe)
        if d>maxdiff: maxdiff=d
        if dpd>maxpdiff: maxpdiff=dpd
        ncomp+=1
        checks[ns]=dict(Rphi_maxdiff=str(d),pmax_maxdiff=str(dpd),digits_match=len(str(R)))
    print("Phase96 exact compare n=",ncomp,"max Rphi diff",str(maxdiff)[:20],"max pmax diff",str(maxpdiff)[:20],"argk mismatch",len(argk_mismatch),flush=True)
    def H_exact(A,p):
        q0=qex[A][0]; q1=qex[A][1]
        return max((Decimal(1)-p)*q0[k]+p*q1[k] for k in range(len(q0)))
    def eval_chain_exact(seed,ops):
        a=atom_ex[seed]
        Rc=a["R"]; R2c=a["R2"]; pc=a["p"]; rkc=a["rank"]; Dc=a["Dsize"]; countsc=a["counts"]
        q0s=qex
        for A in ops:
            vmax=H_exact(A,pc)
            Rc+=R0[A]-delta[A]*pc
            R2c+=R20[A]-dR2[A]*pc
            rkc+=RA[A]
            n0,np,nm=countsc
            sz0=szex[A][0]; szt=szex[A][1]
            Dc=n0*sz0+(np+nm)*szt
            if vmax>pc:
                q0=qex[A][0]; q1=qex[A][1]
                vals=[(Decimal(1)-pc)*q0[k]+pc*q1[k] for k in range(len(q0))]
                kbest=max(range(len(vals)),key=lambda k:vals[k])
                cn=[0,0,0]
                for u,ci in ((0,0),(1,1),(-1,2)):
                    cu=[n0,np,nm][ci]
                    if cu==0: continue
                    cs=0 if u==0 else (1 if u==1 else 6)
                    for vi,val in enumerate((0,1,-1)):
                        cn[vi]+=cu*cntex[A][cs][val][kbest]
                countsc=tuple(cn)
            else:
                countsc=(n0*sz0,np*szt,nm*szt)
            if vmax>pc: pc=vmax
        return Rc,R2c,pc,rkc,Dc,countsc
    def replay_recipe(chains_sorted):
        R=Decimal(0); R2=Decimal(0); rkc=0; Dtot=1; pmax=Decimal(-1); counts=(0,0,0)
        for seed,ops in chains_sorted:
            Rc,R2c,pc,rkc_c,Dc,cc=eval_chain_exact(seed,ops)
            if pc>pmax:
                counts=(cc[0]*Dtot,cc[1]*Dtot,cc[2]*Dtot); pmax=pc
            else:
                counts=(counts[0]*Dc,counts[1]*Dc,counts[2]*Dc)
            Dtot*=Dc; R+=Rc; R2+=R2c; rkc+=rkc_c
        return R,R2,pmax,rkc,Dtot,counts
    # build outputs
    rows_ex={}; new_exact_count=0
    D_milestones=[303,306,309,312,315,318,321,324,327,330,333,336,339,342,345,348,351,354,357,360,399,450,510,600,900,1200,1500,2100,3000,4500,6000,7500,9000,9996,9999]
    for n in range(3,N+1,3):
        st=min(dp[n].values(),key=lambda s:s.R)
        R,R2,p,rk,D,counts=ev(st)
        # reconstruct compressed recipe from comp tree:
        # an F2 op inside f2(add(c1,c2)) acts on the max-pmax chain of the child.
        chains=[]
        def Hf(A,p):
            q0=qf[A][0]; q1=qf[A][1]
            return max(p,float(((1.0-p)*q0+p*q1).max()))
        def flatten(s):
            c=s.comp
            if c[0]=="atom":
                chains.append(dict(seed=c[1],ops=[],p=float(atom_ex[c[1]]["p"])))
            elif c[0]=="add":
                flatten(c[1]); flatten(c[2])
            else:
                A=c[1]; start=len(chains)
                flatten(c[3])
                # select max-pmax chain among those of child sm
                idx=max(range(start,len(chains)), key=lambda i: chains[i]["p"])
                chains[idx]["ops"].append(A)
                chains[idx]["p"]=Hf(A,chains[idx]["p"])
        flatten(st)
        # exact-optimal order within each chain: delta_n12>delta_n21 and H maps
        # contract to the same fixed point; moving an n12 op later (after n21
        # steps) improves R by ~1e-16 at saturation (verified by swap inequality).
        changed=False
        for cc in chains:
            ops=cc["ops"]
            so=[A for A in ops if A=="n21"]+[A for A in ops if A=="n12"]
            if so!=ops:
                changed=True; cc["ops"]=so
        if changed:
            R,R2,p,rk,D,counts=replay_recipe([(cc["seed"],cc["ops"]) for cc in chains])
        comp_chains=[]
        totlen=0
        for cc in chains:
            rle=[]
            for A in cc["ops"]:
                if rle and rle[-1][0]==A: rle[-1][1]+=1
                else: rle.append([A,1])
            comp_chains.append([cc["seed"],rle])
            totlen+=cc["seed"]+sum((21 if A=="n21" else 12)*k for A,k in rle)
        assert totlen==n, (n,totlen,comp_chains)
        if n>300:
            rows_ex[str(n)]=dict(n=n,Rphi=str(R),Rphi_float=float(R),R2=str(R2),R2_float=float(R2),
                pmax=str(p),pmax_float=float(p),rank=int(rk),D_digits=None,
                recipe=comp_chains,frontier_size=len(dp[n]),R_over_n=float(R)/n)
            if n in D_milestones:
                rows_ex[str(n)]["D_size"]=str(D); rows_ex[str(n)]["D_digits"]=len(str(D))
                rows_ex[str(n)]["best_coord_counts"]=[str(x) for x in counts]
            new_exact_count+=1
    out=dict(N=N,prec_context=int(getcontext().prec),new_exact_records=new_exact_count,
        phase96_exact_checks=checks,
        phase96_max_Rphi_diff=str(maxdiff),phase96_max_pmax_diff=str(maxpdiff),
        argk_mismatch_sample=argk_mismatch[:5],argk_mismatch_count=len(argk_mismatch),
        atoms={str(k):dict(name=v["name"],R=str(v["R"]),R2=str(v["R2"]),pmax=str(v["p"]),rank=v["rank"],Dsize=v["Dsize"],counts=[str(x) for x in v["counts"]]) for k,v in atom_ex.items()},
        coset_sizes={A:{str(c):szex[A][c] for c in (0,1,6)} for A in ("n21","n12")},
        scalar_tokens={A:dict(R0=str(R0[A]),Rt=str(Rt[A]),delta=str(delta[A]),R20=str(R20[A]),R2t=str(R2t[A]),dR2=str(dR2[A])) for A in R0},
        records=rows_ex,elapsed=round(time.time()-t0,2))
    (OUT/"03_exact_records.json").write_text(json.dumps(out))
    print("saved 03_exact_records.json size",os.path.getsize(OUT/"03_exact_records.json"),"records",new_exact_count,"elapsed",out["elapsed"],flush=True)
    # print sample
    for ns in ("303","306","315","600","9996","9999"):
        r=rows_ex[ns]; print(ns,r["Rphi"][:45],"rank",r["rank"],"recipe",r["recipe"],"R2",r["R2"][:25],flush=True)
if __name__=="__main__": main()
