#!/usr/bin/env python3
"""Fast analytic-Jacobian symmetric least-squares search + Krawczyk40 for
remaining candidates (E77_6,13,16,24,28; F567 O34). Merges records into
outputs/p6_krawczyk40_all.json (existing passes preserved)."""
import sys, os, json, math, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3p6_lib as L
import p6_krawczyk40_all as P
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "outputs"

def certify_x(T, swap, xstar, name):
    Tn = np.asarray(L.T_to_numpy(T)); rows = P.distinct_rows(swap)
    xstar = np.asarray(xstar, dtype=float)
    J40full = P.sym_jac_numeric(xstar, swap, Tn)[rows, :]
    rec = {"name": name, "swap": list(swap), "n_distinct_equations": 40,
           "target_check": "40 distinct rows cover all 64 entries by exact swap symmetry of T and equal paired maps (Phi[swap(o)]=Phi[o])",
           "max_sym_rank_found": 40, "xstar_maps_flat_float_56": [float(v) for v in xstar],
           "xstar_convention": "[M.ravel()(28), C.ravel()(28)]; maps[swap[0]]=maps[swap[1]]=M (4x7), maps[rem]=C (4x7); (A(x)B(x)C)T=D4"}
    # numeric residual
    maps=[np.asarray(M,dtype=float) for M in P.unpack_sym(xstar,swap)]
    rec["numeric_residual"]=float(np.linalg.norm(L.apply_ABC(T,*maps)-L.TARGET_D4)/4.0)
    A=J40full.copy(); colperm=list(range(56)); ok=True
    for k in range(40):
        sub=np.abs(A[k:,k:]); i,j=np.unravel_index(np.argmax(sub),sub.shape); i+=k; j+=k
        A[[k,i]]=A[[i,k]]; A[:,[k,j]]=A[:,[j,k]]; colperm[k],colperm[j]=colperm[j],colperm[k]
        if abs(A[k,k])<1e-10: ok=False; break
        A[k,:]/=A[k,k]
        for r in range(k+1,40): A[r,:]-=A[r,k]*A[k,:]
    if not ok:
        rec["status"]="PIVOT_FAIL"; return rec
    free=sorted(colperm[:40]); fixed=sorted(colperm[40:])
    rec["free_vars"]=free; rec["fixed_vars"]=fixed; rec["selected_rows"]=rows
    maps_pt=P.interval_maps_from_x(xstar, swap, [], 0.0)
    Phi_iv=P.phi_interval(T, maps_pt)
    triples=[(r//16,(r//4)%4,r%4) for r in rows]
    F_iv=[P.iv_sub(Phi_iv[i][j][k], (1.0,1.0) if i==j==k else (0.0,0.0)) for (i,j,k) in triples]
    Jnum=J40full[:,free].astype(float)
    try: B=np.linalg.inv(Jnum)
    except np.linalg.LinAlgError:
        rec["status"]="INV_FAIL"; return rec
    F0mid=np.array([0.5*(a+b) for a,b in F_iv])
    try:
        z=np.linalg.solve(Jnum, F0mid); zmax=float(np.max(np.abs(z)))
    except np.linalg.LinAlgError: zmax=0.0
    r=max(zmax*4.0, 1e-10); rec["zmax"]=zmax; rec["radius"]=r
    maps_box=P.interval_maps_from_x(xstar, swap, set(free), r)
    Dm=P.deriv_templates(T, maps_box)
    a,b=swap; remmode=[k for k in range(3) if k not in swap][0]
    ivcols=[]
    for c in free:
        if c<28:
            i,u=divmod(c,7); ivcols.append([P.iv_add(Dm[a][(i,u)][o],Dm[b][(i,u)][o]) for o in range(64)])
        else:
            i,u=divmod(c-28,7); ivcols.append(Dm[remmode][(i,u)][:])
    Jiv=[[ivcols[j][rows[r2]] for j in range(40)] for r2 in range(40)]
    Biv=[[(float(B[i][j]),float(B[i][j])) for j in range(40)] for i in range(40)]
    ziv=[]
    for i in range(40):
        s=(0.0,0.0)
        for j in range(40): s=P.iv_add(s,P.iv_mul(Biv[i][j],F_iv[j]))
        ziv.append(s)
    BJ=P.iv_matmul(Biv,Jiv)
    Iiv=[[(1.0,1.0) if i==j else (0.0,0.0) for j in range(40)] for i in range(40)]
    Mmat=[[P.iv_sub(Iiv[i][j],BJ[i][j]) for j in range(40)] for i in range(40)]
    m_ivs=[(float(xstar[free[i]]),float(xstar[free[i]])) for i in range(40)]
    Xsel=[(math.nextafter(float(xstar[free[i]])-r,-math.inf), math.nextafter(float(xstar[free[i]])+r,math.inf)) for i in range(40)]
    dx=[P.iv_sub(Xsel[i],m_ivs[i]) for i in range(40)]
    Mdx=P.iv_matvec(Mmat,dx)
    Kx=[P.iv_add(P.iv_sub(m_ivs[i],ziv[i]),Mdx[i]) for i in range(40)]
    included=all(Kx[i][0]>Xsel[i][0] and Kx[i][1]<Xsel[i][1] for i in range(40))
    margins=[min(Kx[i][0]-Xsel[i][0],Xsel[i][1]-Kx[i][1]) for i in range(40)]
    rec.update({"krawczyk40_inclusion":bool(included),"min_margin":float(min(margins)),
                "status":"KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS" if included else "KRAWCZYK40_FAIL"})
    return rec

def fast_search(name, T, swap, n_starts=30, seed0=1000):
    Tn=np.asarray(L.T_to_numpy(T)); rows=P.distinct_rows(swap)
    rng=np.random.default_rng(seed0)
    best={"max_rank":0,"best_res":1e9,"x":None,"res_at_max":None}
    t=time.time()
    for tr in range(n_starts):
        x0=rng.normal(scale=0.8,size=56)
        try:
            res=least_squares(lambda x: (L.apply_ABC(T,*[np.asarray(m,dtype=float) for m in P.unpack_sym(x,swap)])-L.TARGET_D4).ravel(),
                              x0, jac=lambda x: P.sym_jac_numeric(x,swap,Tn), method='trf', max_nfev=200,
                              ftol=1e-15, xtol=1e-15, gtol=1e-15)
        except Exception:
            continue
        v=float(np.linalg.norm(res.fun)/4.0); xs=res.x
        Js=P.sym_jac_numeric(xs,swap,Tn)[rows,:]; sv=np.linalg.svd(Js,compute_uv=False); rk=int((sv>1e-7).sum())
        if rk>best["max_rank"] or (rk==best["max_rank"] and v<best["best_res"]):
            best={"max_rank":rk,"best_res":v,"x":xs,"res_at_max":v,"trial":tr}
        if rk==40 and v<1e-11:
            break
    return best, round(time.time()-t,1)

if __name__=="__main__":
    path=OUT/"p6_krawczyk40_all.json"
    out=json.loads(path.read_text()) if path.exists() else {"meta":{},"families":{}}
    out.setdefault("meta",{})["fast_refine_note"]="analytic-Jacobian symmetric least squares (p6_fast_rem.py); records merged"
    rem=["E77_6","E77_13","E77_16","E77_24","E77_28","F567_O34"]
    for name in rem:
        T=P.build_T(name); swap=(1,2) if name=="F567_O34" else (0,1)
        best,secs=fast_search(name,T,swap,n_starts=30,seed0=1000)
        print(name,"fast best maxrank",best["max_rank"],"res",best["best_res"],"trial",best.get("trial"),"secs",secs,flush=True)
        if best["max_rank"]==40 and best["x"] is not None and best["best_res"]<1e-9:
            rec=certify_x(T,swap,best["x"],name)
            rec["seconds"]=secs; rec["seed_used"]=best.get("trial"); rec["fast_refine"]=True
            out["families"][name]=rec
            print(" ",name,rec["status"],"margin",rec.get("min_margin"),flush=True)
        elif name not in out["families"] or out["families"][name].get("status")!="KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS":
            out["families"][name]={"name":name,"swap":list(swap),"max_sym_rank_found":best["max_rank"],
                 "best_sym_residual":best["best_res"],"status":"NO_RANK40_SYMMETRIC_POINT" if best["max_rank"]<40 else "RANK40_FOUND_HIGH_RESIDUAL_NO_PASS",
                 "seconds":secs,"fast_refine":True}
        with open(path,"w") as f: json.dump(out,f,indent=1)
    print("DONE")
