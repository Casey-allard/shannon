#!/usr/bin/env python3
"""Phase-6 w3: symmetric 40x40 Krawczyk for the 9 remaining candidates with a
mode-swap symmetry. For swap pair (a,b): maps[a]=maps[b]=M, remaining map C;
56 variables; 64 target equations collapse to 40 distinct equations (24 exact
duplicates by the swap symmetry of T and of the ansatz). If a numeric symmetric
solution has rank 40 of the 40x56 distinct-row Jacobian, select 40 independent
columns, fix 16 variables at float centers, and verify Krawczyk inclusion on ALL
40 distinct equations (covering all 64 target entries) with outward-rounded
IEEE binary64 interval arithmetic. Persists xstar (56 floats), free/fixed vars,
selected rows, radius, margin."""
import sys, os, json, math, time, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3p6_lib as L
from p2_o34_probe import find_sym_numeric
from p2_krawczyk import iv, iv_add, iv_sub, iv_mul, iv_matvec, iv_matmul

HERE = Path(__file__).resolve().parent.parent
RUNS = HERE.parents[3]
INV = json.loads((RUNS / "phase1" / "pod_t_tensor" / "agents" / "c7-t-w2" / "outputs" / "phase1_invariants.json").read_text())
E77 = json.loads((RUNS / "phase2" / "pod_t_tensor" / "agents" / "c7-t-w4" / "outputs" / "escape77_milp.json").read_text())
E77_LIST = E77["supports"]

NAMES = ["E77_0","E77_6","E77_10","E77_11","E77_13","E77_16","E77_24","E77_28","F567_O34"]

def build_T(name):
    T = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for u in range(7): T[u][u][u] = Fraction(1)
    if name == "F567_O34":
        O = [tuple(t) for t in INV["567"]["O34"]]
    else:
        idx = int(name.split("_")[1])
        O = [tuple(t) for t in E77_LIST[idx]["O"]]
    for (u,a,b) in O:
        T[int(u)][int(a)][int(b)] = Fraction(1)
    return T

def distinct_rows(swap):
    rows = []
    for o0 in range(4):
        for o1 in range(4):
            for o2 in range(4):
                o = [o0,o1,o2]
                if o[swap[0]] <= o[swap[1]]:
                    rows.append(o0*16 + o1*4 + o2)
    return rows

def unpack_sym(x, swap):
    M = [[x[r*7+c] for c in range(7)] for r in range(4)]
    C = [[x[28+r*7+c] for c in range(7)] for r in range(4)]
    maps = [None,None,None]
    maps[swap[0]] = M; maps[swap[1]] = M
    rem = [k for k in range(3) if k not in swap][0]
    maps[rem] = C
    return maps

def sym_jac_numeric(x, swap, Tn):
    maps = [np.asarray(M, dtype=float) for M in unpack_sym(np.asarray(x,float), swap)]
    Jfull = L.jacobian_d4(np.concatenate([maps[0].ravel(), maps[1].ravel(), maps[2].ravel()]), Tn)
    # symmetric variable columns: M entries (28) = sum of derivatives wrt the two swapped maps ; C entries (28)
    a,b = swap
    if (a,b) == (0,1):
        JM = Jfull[:,0:28] + Jfull[:,28:56]; JC = Jfull[:,56:84]
    elif (a,b) == (0,2):
        JM = Jfull[:,0:28] + Jfull[:,56:84]; JC = Jfull[:,28:56]
    else: # (1,2)
        JM = Jfull[:,28:56] + Jfull[:,56:84]; JC = Jfull[:,0:28]
    return np.concatenate([JM, JC], axis=1)

def interval_maps_from_x(x, swap, free, radius):
    vals = []
    for k in range(56):
        c = float(x[k])
        if k in set(free):
            vals.append((math.nextafter(c-radius,-math.inf), math.nextafter(c+radius,math.inf)))
        else:
            vals.append((c,c))
    M = [[vals[r*7+c] for c in range(7)] for r in range(4)]
    C = [[vals[28+r*7+c] for c in range(7)] for r in range(4)]
    maps = [None,None,None]; maps[swap[0]]=M; maps[swap[1]]=M
    rem=[k for k in range(3) if k not in swap][0]; maps[rem]=C
    return maps

def phi_interval(T, maps):
    A,B,C = maps
    out = [[[None]*4 for _ in range(4)] for _ in range(4)]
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

def deriv_templates(T, maps):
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
                                continue
                            s=(0.0,0.0)
                            for a in range(7):
                                for b in range(7):
                                    if m==0: t=float(T[u][a][b])
                                    elif m==1: t=float(T[a][u][b])
                                    else: t=float(T[a][b][u])
                                    if t==0: continue
                                    if m==0: prod=iv_mul(iv_mul(maps[1][o1][a],maps[2][o2][b]),(t,t))
                                    elif m==1: prod=iv_mul(iv_mul(maps[0][o0][a],maps[2][o2][b]),(t,t))
                                    else: prod=iv_mul(iv_mul(maps[0][o0][a],maps[1][o1][b]),(t,t))
                                    s=iv_add(s,prod)
                            vec[o0*16+o1*4+o2]=s
                dm[(row,u)]=vec
        D.append(dm)
    return D

def certify_symmetric(name, T, swap, max_seeds=24):
    Tn = np.asarray(L.T_to_numpy(T))
    rows = distinct_rows(swap)
    rec = {"name": name, "swap": list(swap), "n_distinct_equations": 40,
           "target_check": "40 distinct rows cover all 64 entries by exact swap symmetry of T and equal paired maps (Phi[swap(o)]=Phi[o])"}
    t_all = time.time()
    # search symmetric numeric solutions until rank 40
    xstar=None; rn_best=1e9; rank_best=0; seed_used=None
    for sd in range(1, max_seeds+1):
        val, xs = find_sym_numeric(T, swap=swap, restarts=1, seed=sd, max_nfev=150)
        if xs is None: continue
        Jsym = sym_jac_numeric(xs, swap, Tn)
        J40 = Jsym[rows, :]
        sv = np.linalg.svd(J40, compute_uv=False)
        rk = int((sv > 1e-7).sum())
        if val < rn_best: rn_best = val
        if rk > rank_best: rank_best = rk
        if rk == 40 and val < 1e-9:
            xstar = np.asarray(xs, dtype=float); seed_used = sd; break
    rec.update({"max_sym_rank_found": rank_best, "best_sym_residual": float(rn_best),
                "seed_used": seed_used})
    if xstar is None:
        rec["status"] = "NO_RANK40_SYMMETRIC_POINT"
        rec["seconds"] = round(time.time()-t_all, 1)
        return rec
    J40full = sym_jac_numeric(xstar, swap, Tn)[rows, :]
    # complete pivoting for 40 independent columns of 40x56
    A = J40full.copy(); colperm=list(range(56)); ok=True
    for k in range(40):
        sub=np.abs(A[k:,k:]); i,j=np.unravel_index(np.argmax(sub),sub.shape); i+=k; j+=k
        A[[k,i]]=A[[i,k]]; A[:,[k,j]]=A[:,[j,k]]; colperm[k],colperm[j]=colperm[j],colperm[k]
        if abs(A[k,k])<1e-10: ok=False; break
        A[k,:]/=A[k,k]
        for r in range(k+1,40): A[r,:]-=A[r,k]*A[k,:]
    if not ok:
        rec["status"]="PIVOT_FAIL"; rec["seconds"]=round(time.time()-t_all,1); return rec
    free=sorted(colperm[:40]); fixed=sorted(colperm[40:])
    rec["free_vars"]=free; rec["fixed_vars"]=fixed; rec["selected_rows"]=rows
    rec["xstar_maps_flat_float_56"]=[float(v) for v in xstar]
    rec["xstar_convention"]="[M.ravel()(28), C.ravel()(28)]; maps[swap[0]]=maps[swap[1]]=M (4x7), maps[rem]=C (4x7); (A(x)B(x)C)T=D4"
    # F(m) interval at point m = xstar floats
    maps_pt = interval_maps_from_x(xstar, swap, [], 0.0)
    Phi_iv = phi_interval(T, maps_pt)
    F_iv=[]
    triples=[(r//16,(r//4)%4,r%4) for r in rows]
    for (i,j,k) in triples:
        target=(1.0,1.0) if i==j==k else (0.0,0.0)
        F_iv.append(iv_sub(Phi_iv[i][j][k], target))
    Jnum=J40full[:,free].astype(float)
    try:
        B=np.linalg.inv(Jnum)
    except np.linalg.LinAlgError:
        rec["status"]="INV_FAIL"; rec["seconds"]=round(time.time()-t_all,1); return rec
    F0mid=np.array([0.5*(a+b) for a,b in F_iv], dtype=float)
    try:
        z=np.linalg.solve(Jnum, F0mid); zmax=float(np.max(np.abs(z)))
    except np.linalg.LinAlgError:
        zmax=0.0
    r=max(zmax*4.0, 1e-10)
    rec["zmax"]=zmax; rec["radius"]=r
    # interval J(X)
    maps_box = interval_maps_from_x(xstar, swap, set(free), r)
    Dm = deriv_templates(T, maps_box)
    a,b=swap
    ivcols=[]
    for c in free:
        if c < 28:
            i,u = divmod(c,7)
            ivcols.append([iv_add(Dm[a][(i,u)][o], Dm[b][(i,u)][o]) for o in range(64)])
        else:
            i,u = divmod(c-28,7)
            ivcols.append(Dm[[k for k in range(3) if k not in swap][0]][(i,u)][:])
    Jiv=[[ivcols[j][rows[r]] for j in range(40)] for r in range(40)]
    Biv=[[(float(B[i][j]),float(B[i][j])) for j in range(40)] for i in range(40)]
    ziv=[]
    for i in range(40):
        s=(0.0,0.0)
        for j in range(40): s=iv_add(s,iv_mul(Biv[i][j],F_iv[j]))
        ziv.append(s)
    BJ=iv_matmul(Biv,Jiv)
    Iiv=[[(1.0,1.0) if i==j else (0.0,0.0) for j in range(40)] for i in range(40)]
    Mmat=[[iv_sub(Iiv[i][j],BJ[i][j]) for j in range(40)] for i in range(40)]
    m_ivs=[(float(xstar[free[i]]),float(xstar[free[i]])) for i in range(40)]
    Xsel=[(math.nextafter(float(xstar[free[i]])-r,-math.inf), math.nextafter(float(xstar[free[i]])+r,math.inf)) for i in range(40)]
    dx=[iv_sub(Xsel[i],m_ivs[i]) for i in range(40)]
    Mdx=iv_matvec(Mmat,dx)
    Kx=[iv_add(iv_sub(m_ivs[i],ziv[i]),Mdx[i]) for i in range(40)]
    included=all(Kx[i][0]>Xsel[i][0] and Kx[i][1]<Xsel[i][1] for i in range(40))
    margins=[min(Kx[i][0]-Xsel[i][0],Xsel[i][1]-Kx[i][1]) for i in range(40)]
    rec.update({"krawczyk40_inclusion":bool(included),"min_margin":float(min(margins)),
                "status":"KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS" if included else "KRAWCZYK40_FAIL",
                "seconds":round(time.time()-t_all,1)})
    return rec

if __name__=="__main__":
    out={"meta":{"agent":"c7-t-w3","phase":6,"task":"task-82",
                 "method":"symmetric 40x40 Krawczyk: swap pair (a,b), maps[a]=maps[b]=M, remaining C; 56 vars; 40 distinct equations cover all 64 by exact swap symmetry; 40 independent columns, 16 fixed float vars; outward-rounded IEEE binary64 intervals. Pass = real (A,B,C)T=D4 exists; exact-rational independent audit requested.",
                 "note":"xstar maps flat float 56 = [M.ravel()(28), C.ravel()(28)]"},
         "families":{}}
    for name in NAMES:
        T = build_T(name)
        swap = (1,2) if name == "F567_O34" else (0,1)
        rec = certify_symmetric(name, T, swap)
        out["families"][name] = rec
        print(name, "swap", swap, rec["status"], "maxrank", rec.get("max_sym_rank_found"),
              "seed", rec.get("seed_used"), "r", rec.get("radius"), "margin", rec.get("min_margin"),
              "seconds", rec.get("seconds"), flush=True)
        with open(HERE/"outputs"/"p6_krawczyk40_all.json","w") as f: json.dump(out,f,indent=1)
    print("WROTE p6_krawczyk40_all.json")
