#!/usr/bin/env python3
"""Phase 5 w1: bounded general non-symmetric multi-start + nullspace/noise
perturbation search for full maps-only rank 64 on remaining hard candidates.
Diagnostics only (float SVD rank, residual); exact Krawczyk audit is separate.
Writes ../outputs/search_remaining.json incrementally after each candidate.
"""
import sys, os, json, time, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
import numpy as np
from scipy.optimize import least_squares
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
P4 = os.path.join(ROOT, "runs", "phase4", "pod_t_tensor", "agents")
P2 = os.path.join(ROOT, "runs", "phase2", "pod_t_tensor", "agents")
P1 = os.path.join(ROOT, "runs", "phase1", "pod_t_tensor", "agents")

def adj(a,b): return a==b or (a-b)%7 in (1,6)
def p3mask(t): return adj(t[0],t[1]) and adj(t[0],t[2])

def load_candidates():
    out = []
    with open(os.path.join(P2, "c7-t-w4", "outputs", "escape77_milp.json")) as fh:
        e77 = json.load(fh)["supports"]
    for i in [0,2,6,7,10,11,13,16,17,24,28]:
        out.append((f"E77_{i}", [(int(u),int(a),int(b)) for u,a,b in e77[i]["O"]]))
    with open(os.path.join(P2, "c7-t-w4", "outputs", "escape_search_p3.json")) as fh:
        p3 = json.load(fh)
    for i in [6,8,9,10,11,13,15]:
        rec = p3["rank_drop_records"][i]
        out.append((f"P3rec{i}", [(int(u),int(a),int(b)) for u,a,b in rec["O"]]))
    with open(os.path.join(P1, "c7-t-w2", "outputs", "phase1_invariants.json")) as fh:
        inv = json.load(fh)
    out.append(("F567_O34", [(int(u),int(a),int(b)) for u,a,b in inv["567"]["O34"]]))
    with open(os.path.join(P4, "c7-t-w4", "outputs", "phase4_summary.json")) as fh:
        ps = json.load(fh)
    out.append(("coordblock_p3_23_ones", [tuple(map(int,x)) for x in ps["special_hard_candidate"]["O"]]))
    return out

D4 = np.zeros((4,4,4))
for i in range(4): D4[i,i,i]=1.0

def build_T(O):
    T=np.zeros((7,7,7))
    for v in range(7): T[v,v,v]=1.0
    for (u,a,b) in O: T[u,a,b]=1.0
    return T

def support(T):
    return [(a,b,c,T[a,b,c]) for a in range(7) for b in range(7) for c in range(7) if T[a,b,c]!=0]

def unpack(x): return x[:28].reshape(4,7), x[28:56].reshape(4,7), x[56:].reshape(4,7)

def residual(x, T):
    A,B,C=unpack(x)
    return (np.einsum('ia,jb,kc,abc->ijk',A,B,C,T)-D4).ravel()

def jacobian(x,T,supp):
    A,B,C=unpack(x)
    J=np.zeros((64,84))
    for (a,b,c,val) in supp:
        # dA
        for i in range(4):
            for j in range(4):
                bj=B[j,b]
                if bj==0: continue
                for k in range(4):
                    ck=C[k,c]
                    if ck==0: continue
                    row=(i*4+j)*4+k
                    J[row,i*7+a]+=val*bj*ck
                    J[row,28+j*7+b]+=val*A[i,a]*ck
                    J[row,56+k*7+c]+=val*A[i,a]*bj
    return J

def rank_svd(J):
    sv=np.linalg.svd(J,compute_uv=False)
    if sv[0]==0: return 0, sv
    rk=int(np.sum(sv>1e-7*sv[0]))
    return rk, sv

def solve(T, supp, x0, max_nfev=200):
    sol=least_squares(residual,x0,args=(T,),jac=jacobian,args_jac=None,method='trf',
                      max_nfev=max_nfev,ftol=1e-13,xtol=1e-13,gtol=1e-13) if False else None
    # scipy jac accepts callable(x); use lambda
    sol=least_squares(lambda x: residual(x,T),x0,jac=lambda x: jacobian(x,T,supp),
                      method='trf',max_nfev=max_nfev,ftol=1e-13,xtol=1e-13,gtol=1e-13)
    r=float(np.linalg.norm(sol.fun))
    return r, sol.x

def main():
    cands=load_candidates()
    out_path=os.path.join(HERE,"..","outputs","search_remaining.json")
    out={"note":"numeric diagnostics only; float SVD rank threshold 1e-7*max singular value; no exact certificate unless exact-rational Krawczyk audit follows",
         "candidates":{}, "elapsed_s":0}
    t0=time.time()
    only=set(sys.argv[1:]) if len(sys.argv)>1 else None
    for name,O in cands:
        if only and name not in only: continue
        T=build_T(O); supp=support(T)
        rec={"group":name.split('_')[0],"offdiag":len(O),"runs":[]}
        best_rk=-1; best_x=None; best_res=1e9
        rng=np.random.default_rng(777)
        # baseline random multi-start
        for r in range(8):
            x0=rng.normal(scale=1.0,size=84)
            t1=time.time(); res,x=solve(T,supp,x0,max_nfev=200)
            rr={"kind":"random","seed":r,"residual":res,"seconds":time.time()-t1}
            if res<1e-9:
                rk,sv=rank_svd(jacobian(x,T,supp)); rr["numeric_rank"]=rk; rr["sv_tail"]=[float(v) for v in sv[-6:]]
                if rk>best_rk or (rk==best_rk and res<best_res): best_rk=rk; best_x=x; best_res=res
            rec["runs"].append(rr)
            print(name,"random",r,"res",res,rr.get("numeric_rank"),flush=True)
        # perturbation around best solution (nullspace/noise perturbations then re-solve)
        if best_x is not None:
            for p in range(5):
                scale=[0.05,0.15,0.3,0.5,1.0][p]
                x0=best_x+rng.normal(scale=scale,size=84)
                t1=time.time(); res,x=solve(T,supp,x0,max_nfev=200)
                rr={"kind":"perturb","scale":scale,"residual":res,"seconds":time.time()-t1}
                if res<1e-9:
                    rk,sv=rank_svd(jacobian(x,T,supp)); rr["numeric_rank"]=rk; rr["sv_tail"]=[float(v) for v in sv[-6:]]
                    if rk>best_rk or (rk==best_rk and res<best_res): best_rk=rk; best_x=x; best_res=res
                rec["runs"].append(rr)
                print(name,"perturb",scale,"res",res,rr.get("numeric_rank"),flush=True)
        rec["max_numeric_rank"]=best_rk if best_rk>=0 else None
        rec["best_residual_at_max"]=best_res if best_rk>=0 else None
        if best_rk>=64:
            rec["best_x"]=[float(v) for v in best_x]
        out["candidates"][name]=rec
        out["elapsed_s"]=time.time()-t0
        with open(out_path,"w") as fh: json.dump(out,fh,indent=1)
        print("DONE",name,"max",rec["max_numeric_rank"],"res",rec["best_residual_at_max"],flush=True)
    print("ALL DONE",time.time()-t0,flush=True)

if __name__=="__main__": main()
