#!/usr/bin/env python3
"""Generic full-rank interval Krawczyk certificate for a real D4 restriction
(A,B,C) in R^{4x7}^3 of a sound tensor T. Works when the maps-only Jacobian
(64x84) at a numerical solution has rank 64: select 64 independent columns via
complete pivoting, fix the remaining 20 variables at the numerical float values,
and verify Krawczyk inclusion on all 64 equations with outward-rounded floats.
If rank <64, reports failure (rectangular case not certified)."""
import sys, os, json, math, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3p5_lib as L
from p2_krawczyk import iv, iv_add, iv_sub, iv_mul, iv_matvec, iv_matmul

HERE = Path(__file__).resolve().parent.parent
RUNS = HERE.parents[3]
W4 = RUNS / "phase2" / "pod_t_tensor" / "agents" / "c7-t-w4" / "outputs"
INV = json.loads((RUNS / "phase1" / "pod_t_tensor" / "agents" / "c7-t-w2" / "outputs" / "phase1_invariants.json").read_text())
p3 = json.loads((W4 / "escape_search_p3.json").read_text())
e77 = json.loads((W4 / "escape77_milp.json").read_text())

def get_T_by_name(name):
    """Rebuild exact Fraction tensor for names used in p4_screen_all."""
    if name.startswith("O34_allones_"):
        fam=name.split("_")[-1]
        T=[[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
        for u in range(7): T[u][u][u]=Fraction(1)
        for (u,a,b) in INV[fam]["O34"]: T[int(u)][int(a)][int(b)]=Fraction(1)
        return T
    if name.startswith("P3rec"):
        i=int(name[5:name.index("_rank")])
        r=p3["rank_drop_records"][i]
        T=[[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
        for u in range(7): T[u][u][u]=Fraction(1)
        for (u,a,b) in r["O"]: T[int(u)][int(a)][int(b)]=Fraction(1)
        return T
    if name.startswith("E77_"):
        i=int(name.split("_")[1])
        s=e77["supports"][i]
        T=[[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
        for u in range(7): T[u][u][u]=Fraction(1)
        for (u,a,b) in s["O"]: T[int(u)][int(a)][int(b)]=Fraction(1)
        return T
    if name.startswith("coordblock_p3_23_ones"):
        O=[(0,6,0),(1,1,0),(2,1,2),(3,2,3),(3,4,3),(4,5,4),(5,6,5)]
        T=[[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
        for u in range(7): T[u][u][u]=Fraction(1)
        for (u,a,b) in O: T[u][a][b]=Fraction(1)
        return T
    raise ValueError(name)

def phi_interval(maps_iv, T, nongrid=None):
    """Interval enclosure of Phi[i,j,k]=sum A[i,u]B[j,a]C[k,b]T[u,a,b] for maps as
    interval entries maps_iv[m][i][u]=(lo,hi). T integer/float constants (exact)."""
    A,B,C=maps_iv
    out=[[[ (0.0,0.0) for k in range(4)] for j in range(4)] for i in range(4)]
    for i in range(4):
        for j in range(4):
            for k in range(4):
                s=(0.0,0.0)
                for u in range(7):
                    for a in range(7):
                        for b in range(7):
                            t=float(T[u][a][b])
                            if t==0: continue
                            prod=iv_mul(iv_mul(A[i][u],B[j][a]),C[k][b])
                            prod=iv_mul(prod,(t,t))
                            s=iv_add(s,prod)
                out[i][j][k]=s
    return out

def deriv_templates_iv(maps_iv, T):
    """D[m][(row,u)] -> 64 list (indexed o0*16+o1*4+o2) of interval derivatives."""
    D=[]
    for m in range(3):
        dm={}
        for row in range(4):
            for u in range(7):
                vec=[(0.0,0.0)]*64
                for o0 in range(4):
                    for o1 in range(4):
                        for o2 in range(4):
                            if (m==0 and o0!=row) or (m==1 and o1!=row) or (m==2 and o2!=row):
                                vec[o0*16+o1*4+o2]=(0.0,0.0); continue
                            s=(0.0,0.0)
                            for a in range(7):
                                for b in range(7):
                                    if m==0: t=float(T[u][a][b])
                                    elif m==1: t=float(T[a][u][b])
                                    else: t=float(T[a][b][u])
                                    if t==0: continue
                                    if m==0: prod=iv_mul(iv_mul(maps_iv[1][o1][a],maps_iv[2][o2][b]),(t,t))
                                    elif m==1: prod=iv_mul(iv_mul(maps_iv[0][o0][a],maps_iv[2][o2][b]),(t,t))
                                    else: prod=iv_mul(iv_mul(maps_iv[0][o0][a],maps_iv[1][o1][b]),(t,t))
                                    s=iv_add(s,prod)
                            vec[o0*16+o1*4+o2]=s
                dm[(row,u)]=vec
        D.append(dm)
    return D

def certify(name, restarts=8, seed=31, max_nfev=300, rscale=4.0, xstar=None):
    T=get_T_by_name(name); Tn=np.asarray(L.T_to_numpy(T))
    rn_best=1e9; rank_best=0
    if xstar is not None:
        J0=L.jacobian_d4(xstar,Tn); sv0=np.linalg.svd(J0,compute_uv=False)
        rn_best=float(np.linalg.norm(L.apply_ABC(T,*[xstar[k*28:(k+1)*28].reshape(4,7) for k in range(3)])-np.array([[[1.0 if i==j==k else 0.0 for k in range(4)] for j in range(4)] for i in range(4)])))
        rank_best=int((sv0>1e-7).sum())
    else:
        # find numeric solution; try several seed batches until rank 64
        for attempt in range(3):
            rn,x=L.find_D4_numeric(T,restarts=restarts,seed=seed+attempt*17,max_nfev=max_nfev)
            if x is not None:
                J=L.jacobian_d4(x,Tn)
                sv=np.linalg.svd(J,compute_uv=False); rk=int((sv>1e-7).sum())
                if rn<rn_best: rn_best=rn
                if rk>rank_best: rank_best=rk
                if rk==64 and rn<1e-11:
                    xstar=x; break
    rec={"name":name,"numeric_residual_best":rn_best,"max_maps_only_rank":rank_best}
    if xstar is None:
        rec["status"]="NO_FULL_RANK_SOLUTION_FOUND"; return rec
    J=L.jacobian_d4(xstar,Tn)
    # complete pivoting to choose 64 independent columns of 64x84
    A=J.copy(); colperm=list(range(84)); okpiv=True
    for k in range(64):
        sub=np.abs(A[k:,k:]); i,j=np.unravel_index(np.argmax(sub),sub.shape); i+=k; j+=k
        A[[k,i]]=A[[i,k]]; A[:,[k,j]]=A[:,[j,k]]; colperm[k],colperm[j]=colperm[j],colperm[k]
        if abs(A[k,k])<1e-10: okpiv=False; break
        A[k,:]/=A[k,k]
        for r in range(k+1,64): A[r,:]-=A[r,k]*A[k,:]
    if not okpiv:
        rec["status"]="PIVOT_FAIL"; return rec
    free=sorted(colperm[:64]); fixed=sorted(colperm[64:])
    rec["free_vars"]=free; rec["fixed_vars"]=fixed
    rec["xstar_maps_flat_float_84"]=[float(v) for v in xstar]
    rec["xstar_convention"]="[A.ravel()(28), B.ravel()(28), C.ravel()(28)]; A,B,C in R^{4x7}; (A(x)B(x)C)T=D4"
    # numeric maps at xstar (84 floats): order A(28),B(28),C(28)
    def maps_from_x(x, interval_box=False, radius=0.0, centers=None):
        # returns maps_iv[m][i][u]
        if not interval_box:
            vals=[(float(x[k]),float(x[k])) for k in range(84)]
        else:
            vals=[None]*84
            for k in range(84):
                c=centers[k]
                if k in set(free):
                    vals[k]=(math.nextafter(c-radius,-math.inf), math.nextafter(c+radius,math.inf))
                else:
                    vals[k]=(c,c)
        return [[[vals[m*28+i*7+u] for u in range(7)] for i in range(4)] for m in range(3)]
    maps_pt=maps_from_x(xstar)
    Phi_iv=phi_interval(maps_pt,T)
    target=[[[(1.0,1.0) if i==j==k else (0.0,0.0) for k in range(4)] for j in range(4)] for i in range(4)]
    F_iv=[iv_sub(Phi_iv[i][j][k], target[i][j][k]) for i in range(4) for j in range(4) for k in range(4)]
    # numeric Jacobian at point via L.jacobian_d4(xstar); selected columns free
    Jsel=J[:,free]
    Jnum=Jsel.astype(float)
    try:
        B=np.linalg.inv(Jnum)
    except np.linalg.LinAlgError:
        rec["status"]="INV_FAIL"; return rec
    # center values for free vars
    centers=[float(xstar[free[t]]) for t in range(64)]
    # estimate radius: solve Jsel * z = F0 float, use 4*max|z|; F0 from interval midpoint
    F0mid=np.array([0.5*(lo+hi) for lo,hi in F_iv], dtype=float)
    try:
        z=np.linalg.solve(Jnum, F0mid)
        zmax=float(np.max(np.abs(z)))
    except np.linalg.LinAlgError:
        rec["status"]="SOLVE_Z_FAIL"; return rec
    r=max(zmax*rscale, 1e-10)
    rec["zmax"]=zmax; rec["radius"]=r
    # interval box maps for all 84 vars (float centers; fixed exact floats)
    centers84=[float(xstar[k]) for k in range(84)]
    maps_box=maps_from_x(xstar, interval_box=True, radius=r, centers=centers84)
    Dt=deriv_templates_iv(maps_box,T)
    # Build Jiv 64x64 for free columns
    Jiv=[[None]*64 for _ in range(64)]
    for t,c in enumerate(free):
        m=c//28; rem=c%28; i=rem//7; u=rem%7
        vec=Dt[m][(i,u)]
        for row in range(64):
            Jiv[row][t]=vec[row]
    Biv=[[(float(B[i][j]),float(B[i][j])) for j in range(64)] for i in range(64)]
    # Krawczyk: m_iv - B*F(m) + (I - B*J(X))(X-m)
    ziv=[ (0.0,0.0) for _ in range(64)]
    for i in range(64):
        s=(0.0,0.0)
        for j in range(64):
            s=iv_add(s,iv_mul(Biv[i][j],F_iv[j]))
        ziv[i]=s
    BJ=iv_matmul(Biv,Jiv)
    Iiv=[[(1.0,1.0) if i==j else (0.0,0.0) for j in range(64)] for i in range(64)]
    Mmat=[[iv_sub(Iiv[i][j],BJ[i][j]) for j in range(64)] for i in range(64)]
    m_ivs=[(centers[t],centers[t]) for t in range(64)]
    Xsel=[(math.nextafter(centers[t]-r,-math.inf), math.nextafter(centers[t]+r,math.inf)) for t in range(64)]
    dx=[iv_sub(Xsel[t],m_ivs[t]) for t in range(64)]
    Mdx=iv_matvec(Mmat,dx)
    K=[iv_add(iv_sub(m_ivs[t],ziv[t]),Mdx[t]) for t in range(64)]
    included=all(K[t][0]>Xsel[t][0] and K[t][1]<Xsel[t][1] for t in range(64))
    margins=[min(K[t][0]-Xsel[t][0],Xsel[t][1]-K[t][1]) for t in range(64)]
    rec.update({"krawczyk_inclusion_64":bool(included),"min_margin":float(min(margins)),
                "status":"KRAWCZYK64_PASS_REAL_D4" if included else "KRAWCZYK64_FAIL"})
    return rec

if __name__=="__main__":
    names=sys.argv[1:] if len(sys.argv)>1 else ["E77_9_rank(7, 7, 7)_sz33"]
    out={}
    for nm in names:
        t=time.time(); rec=certify(nm); rec["seconds"]=round(time.time()-t,2)
        out[nm]=rec
        print(nm, rec["status"], "rank",rec.get("max_maps_only_rank"),"res",rec.get("numeric_residual_best"),"r",rec.get("radius"),"margin",rec.get("min_margin"),flush=True)
    with open(HERE/"outputs"/"p4_krawczyk_general.json","w") as f: json.dump(out,f,indent=1)
    print("WROTE p4_krawczyk_general.json")
