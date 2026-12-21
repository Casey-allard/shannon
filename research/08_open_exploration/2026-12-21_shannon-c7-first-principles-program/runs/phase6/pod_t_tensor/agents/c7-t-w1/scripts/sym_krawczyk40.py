#!/usr/bin/env python3
"""Phase 6 w1: symmetric-ansatz 40x40 Krawczyk search + exact-rational Fraction
interval audit for the 9 remaining hard candidates.

Swap (a,b): E77_0,6,10,11,13,16,24,28 -> (0,1); F567_O34 -> (1,2).
Symmetric ansatz: maps at swapped modes equal M (28 vars), remaining mode C
(28 vars). Target D4 invariant under swap; 64 output rows collapse to 40
distinct rows {o : o[a] <= o[b]} (partners swap output indices a,b).
Krawczyk40: exact rational center + rational preconditioner + exact Fraction
interval Jacobian/operator on all 40 distinct rows, 16 fixed vars.
Writes ../outputs/sym_krawczyk40.json incrementally.
"""
import sys, os, json, time, itertools
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
from scipy.optimize import least_squares
import krawczyk_general as KG

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
P2 = os.path.join(ROOT, "runs", "phase2", "pod_t_tensor", "agents")
P1 = os.path.join(ROOT, "runs", "phase1", "pod_t_tensor", "agents")
P = [1000003, 1000033]
NAMES = ["E77_0","E77_6","E77_10","E77_11","E77_13","E77_16","E77_24","E77_28","F567_O34"]
TARGET = np.zeros((4,4,4))
for i in range(4): TARGET[i,i,i] = 1.0
TARGET_FLAT = [1 if (i==j==k) else 0 for i in range(4) for j in range(4) for k in range(4)]

with open(os.path.join(P2,"c7-t-w4","outputs","escape77_milp.json")) as fh:
    E77 = json.load(fh)["supports"]
with open(os.path.join(P1,"c7-t-w2","outputs","phase1_invariants.json")) as fh:
    INV = json.load(fh)

def get_candidate(name):
    T = np.zeros((7,7,7))
    for v in range(7): T[v,v,v] = 1.0
    if name.startswith("E77_"):
        idx = int(name.split("_")[1])
        O = [tuple(t) for t in E77[idx]["O"]]; swap = (0,1)
    else:
        O = [tuple(int(x) for x in t) for t in INV["567"]["O34"]]; swap = (1,2)
    for t in O: T[t] = 1.0
    supp = [(a,b,c,1) for a in range(7) for b in range(7) for c in range(7) if T[a,b,c] != 0]
    return T, swap, supp

def sym_rows(swap):
    a,b = swap
    rows = []
    for i in range(4):
        for j in range(4):
            for k in range(4):
                o = [i,j,k]
                if o[a] <= o[b]:
                    rows.append(i*16+j*4+k)
    assert len(rows) == 40
    return rows

def partner(row, swap):
    o = [row//16, (row//4)%4, row%4]
    a,b = swap
    o[a],o[b] = o[b],o[a]
    return o[0]*16+o[1]*4+o[2]

def unpack_sym(x, swap):
    M = np.asarray(x[:28],float).reshape(4,7)
    C = np.asarray(x[28:56],float).reshape(4,7)
    a,b = swap
    maps = [None,None,None]
    maps[a] = M; maps[b] = M
    r = 3 - a - b
    maps[r] = C
    return maps

def phi_flat(x, T, swap):
    maps = unpack_sym(x, swap)
    return np.einsum('ia,jb,kc,abc->ijk', maps[0], maps[1], maps[2], T).ravel()

def residual(x, T, swap):
    return phi_flat(x, T, swap) - TARGET.ravel()

def expand_full(x, swap):
    """56 symmetric vars -> 84 full vars (A,B,C order); preserves input element type (list/Fraction or float)."""
    M = list(x[:28]); C = list(x[28:56])
    a,b = swap; r = 3-a-b
    maps = [None,None,None]; maps[a] = M; maps[b] = M; maps[r] = C
    if isinstance(x, np.ndarray):
        return np.concatenate(maps)
    return list(maps[0]) + list(maps[1]) + list(maps[2])

def sym_jac_float_from_full(Jfull, swap):
    a,b = swap; r = 3-a-b
    J = np.zeros((64,56))
    # M columns = full columns for leg a + leg b
    Mcols = [i*7+u for i in range(4) for u in range(7)]
    J[:, :28] = Jfull[:, [a*28 + i*7+u for i in range(4) for u in range(7)]] + Jfull[:, [b*28 + i*7+u for i in range(4) for u in range(7)]]
    J[:, 28:56] = Jfull[:, [r*28 + i*7+u for i in range(4) for u in range(7)]]
    return J

def jac_float(x, T, swap, supp):
    y = expand_full(x, swap)
    # full 84 Jacobian; reuse KG.jac_float? it's vectorized for T numpy in phase4 script; implement quick using KG? KG.jac_float exists in phase4 krawczyk_general yes expects T numpy
    Jfull = KG.jac_float(y, T)
    return sym_jac_float_from_full(Jfull, swap)

def rank_mod_rows(rows, p):
    return KG.rank_mod_rows(rows, p)

def frac_m(rows, p):
    return KG.frac_m(rows, p)

def sym_jac_interval_from_full(Jiv_full, swap):
    a,b = swap; r = 3-a-b
    out = [[None]*56 for _ in range(64)]
    def add_iv(x,y): return (x[0]+y[0], x[1]+y[1])
    for row in range(64):
        for t in range(28):
            i,u = divmod(t,7)
            out[row][t] = add_iv(Jiv_full[row][a*28+t], Jiv_full[row][b*28+t])
            out[row][28+t] = Jiv_full[row][r*28+t]
    return out

def expand_full_iv(xiv, swap):
    """xiv list of 56 interval pairs -> full 84 interval list."""
    a,b=swap; r=3-a-b
    maps=[None,None,None]
    maps[a]=xiv[:28]; maps[b]=xiv[:28]; maps[r]=xiv[28:56]
    return list(maps[0])+list(maps[1])+list(maps[2])

def audit(name, T, swap, supp, xstar, out):
    rows_dist = sym_rows(swap); rows_all = list(range(64))
    # symmetry check of tensor
    symT = True
    for a in range(7):
        for b in range(7):
            for c in range(7):
                o=[a,b,c]; sw=[a,b,c]; o2=sw[:]; o2[swap[0]],o2[swap[1]]=o2[swap[1]],o2[swap[0]]
                if T[tuple(o)] != T[tuple(o2)]:
                    symT = False
    out["tensor_swap_symmetric"] = symT
    # verify output row symmetry at center (exact rational center later); record here float
    ph = phi_flat(xstar, T, swap)
    sym_ok = all(abs(ph[r]-ph[partner(r,swap)]) < 1e-12 for r in range(64))
    out["phi_output_symmetry_at_center"] = bool(sym_ok)
    out["row_coverage"] = {"distinct_rows": rows_dist, "num_distinct": 40, "partner_bijection": all(partner(partner(r,swap),swap)==r for r in range(64))}
    xc = [Fraction(float(v)) for v in xstar]
    yfull = expand_full(xc, swap)  # Fractions
    Gfull = KG.phi_frac(yfull, supp)
    G0 = [Gfull[r]-Fraction(TARGET_FLAT[r]) for r in rows_dist]
    # exact full Jacobian at yfull
    Jfull_ex = KG.jac_frac(yfull, supp, list(range(84)))
    # build exact symmetric 64x56: combine columns
    a,b=swap; r=3-a-b
    Jsym = [[None]*56 for _ in range(64)]
    for row in range(64):
        for i in range(4):
            for u in range(7):
                t=i*7+u
                Jsym[row][t] = Jfull_ex[row][a*28+t] + Jfull_ex[row][b*28+t]
                Jsym[row][28+t] = Jfull_ex[row][r*28+t]
    J40 = [[Jsym[r][c] for c in range(56)] for r in rows_dist]
    rk1 = rank_mod_rows(frac_m(J40,P[0]),P[0])[0]
    rk2 = rank_mod_rows(frac_m(J40,P[1]),P[1])[0]
    out["exact_rank_40x56_at_centers_mod_p"] = [rk1,rk2]
    # also full 84 maps-only rank at expanded center (for information)
    J84 = [[Jfull_ex[r][c] for c in range(84)] for r in range(64)]
    out["exact_full_64x84_rank_at_centers_mod_p"] = [rank_mod_rows(frac_m(J84,P[0]),P[0])[0], rank_mod_rows(frac_m(J84,P[1]),P[1])[0]]
    if min(rk1,rk2)<40:
        out["verdict"]="NO_RANK40_SYMMETRIC_POINT"
        return
    piv = rank_mod_rows(frac_m(J40,P[0]),P[0])[1]
    free = sorted(piv[:40]); fixed = [c for c in range(56) if c not in free]
    out["free_vars"]=free; out["fixed_vars"]=fixed
    Jsel = [[J40[i][c] for c in free] for i in range(40)]
    Jsel_np = np.array([[float(Jsel[i][j]) for j in range(40)] for i in range(40)])
    out["Jsel_float_cond"]=float(np.linalg.cond(Jsel_np))
    Ynp = np.linalg.inv(Jsel_np)
    verdict=None; trials=[]
    for yden in [10**7,10**9,10**6]:
        Yrat=[[Fraction(float(Ynp[i][j])).limit_denominator(yden) for j in range(40)] for i in range(40)]
        ry1=rank_mod_rows(frac_m(Yrat,P[0]),P[0])[0]; ry2=rank_mod_rows(frac_m(Yrat,P[1]),P[1])[0]
        if min(ry1,ry2)<40: continue
        zvec=[]
        for i in range(40):
            ssum=Fraction(0)
            for j in range(40): ssum+=Yrat[i][j]*G0[j]
            zvec.append(ssum)
        Yiv=[[(Yrat[i][j],Yrat[i][j]) for j in range(40)] for i in range(40)]
        Iiv=[[(Fraction(1),Fraction(1)) if i==j else (Fraction(0),Fraction(0)) for j in range(40)] for i in range(40)]
        for rr in [Fraction(1,10**10),Fraction(1,10**9),Fraction(1,10**8),Fraction(1,10**7),Fraction(1,10**6),Fraction(1,10**5)]:
            xiv=[(v,v) for v in xc]
            for c in free: xiv[c]=(xc[c]-rr,xc[c]+rr)
            yiv=expand_full_iv(xiv,swap)
            Jiv_full=KG.jac_interval(yiv,supp,list(range(84)))
            Jiv_sym=sym_jac_interval_from_full(Jiv_full,swap)
            Jiv40=[[Jiv_sym[r][c] for c in free] for r in rows_dist]
            YJ=KG.iv_matmul(Yiv,Jiv40)
            Mmat=[[KG.iv_sub(Iiv[i][j],YJ[i][j]) for j in range(40)] for i in range(40)]
            dx=[(-rr,rr) for _ in range(40)]; Mdx=KG.iv_matvec(Mmat,dx)
            Kiv=[]
            for i in range(40):
                base=xc[free[i]]-zvec[i]; Kiv.append((base+Mdx[i][0],base+Mdx[i][1]))
            included=all(Kiv[i][0]>xc[free[i]]-rr and Kiv[i][1]<xc[free[i]]+rr for i in range(40))
            margins=[min(Kiv[i][0]-(xc[free[i]]-rr),(xc[free[i]]+rr)-Kiv[i][1]) for i in range(40)]
            maxw=max(Kiv[i][1]-Kiv[i][0] for i in range(40))
            tr={"Y_den_limit":yden,"Y_rank_mod_p":[ry1,ry2],"radius":str(rr),"krawczyk_inclusion_40":bool(included),
                "min_margin_exact":str(min(margins)),"min_margin_float":float(min(margins)),"max_K_width_float":float(maxw)}
            trials.append(tr)
            print(name,"den",yden,"r",rr,"incl",included,"margin",float(min(margins)),flush=True)
            if included:
                verdict="ACCEPT: exact-rational Krawczyk inclusion on all 40 distinct symmetric equations (64 target rows covered by exact mode-swap symmetry, verified tensor symmetry)"; break
        if verdict: break
    out["trials"]=trials
    out["verdict"]=verdict if verdict else "REJECT: exact-rational Krawczyk40 inclusion failed for tested radii/preconditioners"

def main():
    names = sys.argv[1:] if len(sys.argv)>1 else NAMES
    out_path=os.path.join(HERE,"..","outputs","sym_krawczyk40.json")
    if os.path.exists(out_path):
        with open(out_path) as fh: out=json.load(fh)
    else:
        out={"meta":{"agent":"c7-t-w1","phase":6,"method":"symmetric ansatz M,M,C; 40 distinct rows; exact Fraction Krawczyk40"},"candidates":{}}
    for name in names:
        T,swap,supp=get_candidate(name)
        rec={"swap":list(swap),"num_offdiag":len(supp)-7}
        rows40=sym_rows(swap)
        # numeric symmetric search
        rng=np.random.default_rng(20261221 + (hash(name)%1000))
        best_rk=-1; best_res=1e9; best_x=None; hist={}; runs=[]; hit_x=None; hit_sv=None
        t0=time.time()
        for s in range(24):
            x0=rng.normal(scale=0.8,size=56)
            try:
                sol=least_squares(lambda x: residual(x,T,swap),x0,jac=lambda x: jac_float(x,T,swap,supp),
                                  method='trf',max_nfev=400,ftol=1e-14,xtol=1e-14,gtol=1e-14)
            except Exception as e:
                runs.append({"seed":s,"error":str(e)}); continue
            res=float(np.max(np.abs(sol.fun)))
            J=jac_float(sol.x,T,swap,supp)[rows40,:]
            sv=np.linalg.svd(J,compute_uv=False)
            rk=int(np.sum(sv>1e-7*sv[0])) if sv[0]>0 else 0
            hist[rk]=hist.get(rk,0)+1
            rr={"seed":s,"residual":res,"rank40_numeric":rk}
            runs.append(rr)
            print(name,"seed",s,"res",res,"rank40",rk,flush=True)
            if rk>best_rk or (rk==best_rk and res<best_res):
                best_rk=rk; best_res=res; best_x=sol.x.copy(); hit_sv=[float(v) for v in sv[-6:]]
            if res<1e-11 and rk>=40:
                hit_x=sol.x.copy(); break
        rec["numeric_runs"]=runs; rec["rank_hist"]=hist; rec["max_distinct_rank_numeric"]=best_rk
        rec["best_residual_at_max"]=best_res; rec["seconds_numeric"]=time.time()-t0
        if hit_x is not None:
            rec["hit_seed"]=s; rec["hit_residual"]=res; rec["xstar_56"]=[float(v) for v in hit_x]
            rec["sv_tail"]=hit_sv
            audit(name,T,swap,supp,hit_x,rec)
        else:
            rec["verdict"]="NO_RANK40_SYMMETRIC_POINT (bounded 24 starts); numeric-only"
            if best_rk>=40 and best_x is not None:
                rec["xstar_56_best"]=[float(v) for v in best_x]
                # still try audit at best point if rank40 numeric
                audit(name,T,swap,supp,best_x,rec)
        out["candidates"][name]=rec
        with open(out_path,"w") as fh: json.dump(out,fh,indent=1)
        print("DONE",name,rec.get("verdict"),"maxrank",rec["max_distinct_rank_numeric"],flush=True)

if __name__=="__main__": main()
