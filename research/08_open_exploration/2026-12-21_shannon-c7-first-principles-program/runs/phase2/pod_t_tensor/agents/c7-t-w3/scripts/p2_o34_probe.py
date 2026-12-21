#!/usr/bin/env python3
"""Probe exact/numeric D4 structure for the three O34_allones tensors with symmetry ansaetze."""
import sys, os, json, itertools, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3p2_lib as L
from p1_block_ansatz import PARTS, block_ansatz, solve_linear_exact

HERE = Path(__file__).resolve().parent.parent
INV = json.loads((HERE.parents[2] / "phase1" / "pod_t_tensor" / "agents" / "c7-t-w2" / "outputs" / "phase1_invariants.json").read_text()) if False else None
# explicit path: phase2/.../c7-t-w3 -> runs/phase1/...
RUNS = HERE.parents[3]
INV = json.loads((RUNS / "phase1" / "pod_t_tensor" / "agents" / "c7-t-w2" / "outputs" / "phase1_invariants.json").read_text())
FAMS = {"357": "S357", "367": "S367", "567": "S567"}

def build_O34(fam):
    mask = L.mask_77(FAMS[fam])
    T = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for u in range(7):
        T[u][u][u] = Fraction(1)
    for (u,a,b) in INV[fam]["O34"]:
        T[int(u)][int(a)][int(b)] = Fraction(1)
    return T

def find_sym_numeric(T, swap=(0,1), restarts=6, seed=1, max_nfev=200):
    """Restrict two modes of maps to be equal (A=B for swap (0,1)); least squares."""
    from scipy.optimize import least_squares
    Tn = np.asarray(L.T_to_numpy(T))
    target = np.zeros((4,4,4))
    for i in range(4): target[i,i,i] = 1.0
    rng = np.random.default_rng(seed)
    def apply_maps(x):
        M = x[:28].reshape(4,7); C = x[28:].reshape(4,7)
        maps=[M,M,C]
        # place according to swap pair: keep the untouched mode as C
        perm=list(range(3))
        # modes in swap pair get M,M ; remaining gets C
        outmaps=[None,None,None]
        outmaps[swap[0]]=M; outmaps[swap[1]]=M
        rem=[k for k in range(3) if k not in swap][0]
        outmaps[rem]=C
        return np.einsum('iu,ja,kb,uab->ijk',outmaps[0],outmaps[1],outmaps[2],Tn)
    def res(x): return (apply_maps(x)-target).ravel()
    best=(1e9,None)
    for rr in range(restarts):
        x0=rng.normal(scale=0.8,size=56)
        try:
            r=least_squares(res,x0,method='trf',max_nfev=max_nfev,ftol=1e-15,xtol=1e-15,gtol=1e-15)
        except Exception as e:
            continue
        val=float(np.linalg.norm(r.fun)/4.0)
        if val<best[0]: best=(val,r.x.copy())
        if val<1e-13: break
    return best

def generalized_block_pairs(T, max_pairs=20000):
    """Try A,B as block-indicator matrices of two (possibly different) partitions of [7] into 4 blocks,
    C solved exactly over Q. returns first exact solution or None."""
    # Precompute indicator rows and blockof maps
    Pdat=[]
    for blocks in PARTS:
        bof={}
        for i,bk in enumerate(blocks):
            for u in bk: bof[u]=i
        Pdat.append((blocks,bof))
    tested=0
    for blocksA,bofA in Pdat:
        for blocksB,bofB in Pdat:
            tested+=1
            if tested>max_pairs: return None,tested
            # D[b][i][j] = sum_{u in blockA_i? wait A rows block indicator: A row i selects u with bofA[u]==i, B row j selects a with bofB[a]==j}
            # Phi[i,j,k] = sum_{u,a,b} A[i,u]B[j,a] C[k,b] T[u,a,b] = sum_b (sum_{u:bofA[u]=i,a:bofB[a]=j} T[u,a,b]) C[k,b]
            # = sum_b D_b[i][j] C[k][b]. Unknown C[k][b] = x[k*7+b].
            D = [[[Fraction(0) for _ in range(4)] for _ in range(4)] for _ in range(7)]
            for u in range(7):
                i=bofA[u]
                for a in range(7):
                    j=bofB[a]
                    for b in range(7):
                        t=T[u][a][b]
                        if t: D[b][i][j]+=t
            Aeq=[]; rhs=[]
            for i in range(4):
                for j in range(4):
                    for k in range(4):
                        row=[Fraction(0)]*28
                        for b in range(7):
                            row[k*7+b]+=D[b][i][j]
                        Aeq.append(row); rhs.append(Fraction(1) if i==j==k else Fraction(0))
            sol=solve_linear_exact(Aeq,rhs)
            if sol is not None:
                As=[[Fraction(1) if bofA[u]==i else Fraction(0) for u in range(7)] for i in range(4)]
                Bs=[[Fraction(1) if bofB[u]==i else Fraction(0) for u in range(7)] for i in range(4)]
                Cs=[[sol[k*7+b] for b in range(7)] for k in range(4)]
                ok,_=L.verify_D4_exact(T,As,Bs,Cs)
                if ok: return (blocksA,blocksB,As,Bs,Cs),tested
    return None,tested

if __name__ == "__main__":
    out={}
    swaps={"357":(0,1),"367":(0,2),"567":(1,2)}
    for fam in ["357","367","567"]:
        T=build_O34(fam)
        rec={}
        t=time.time()
        val,x=find_sym_numeric(T,swap=swaps[fam],restarts=3,seed=2,max_nfev=120)
        rec["sym_ansatz_swap"]=list(swaps[fam]); rec["sym_numeric_residual"]=val; rec["sym_seconds"]=round(time.time()-t,2)
        print(fam,"sym numeric residual",val,flush=True)
        # if very small, attempt rational rounding of both M and C
        if val<1e-10 and x is not None:
            M=x[:28].reshape(4,7); C=x[28:].reshape(4,7)
            found=None
            for D in [10**3,10**4,10**5,10**6,10**7,10**8]:
                Mm=[[Fraction(int(round(float(M[r,c])*D)),D) for c in range(7)] for r in range(4)]
                Cm=[[Fraction(int(round(float(C[r,c])*D)),D) for c in range(7)] for r in range(4)]
                maps=[None,None,None]; maps[swaps[fam][0]]=Mm; maps[swaps[fam][1]]=Mm
                rem=[k for k in range(3) if k not in swaps[fam]][0]; maps[rem]=Cm
                ok,_=L.verify_D4_exact(T,*maps)
                if ok: found=(D,maps); break
            rec["sym_rational_round_success"]=found is not None
        out[fam]=rec
    with open(HERE/"outputs"/"p2_o34_probe.json","w") as f: json.dump(out,f,indent=1)
    print("WROTE p2_o34_probe.json")
