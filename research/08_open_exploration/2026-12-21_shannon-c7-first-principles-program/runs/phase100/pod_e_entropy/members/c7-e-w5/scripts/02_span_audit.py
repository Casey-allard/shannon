#!/usr/bin/env python3
"""Phase100 c7-e-w5: independent span W=span_F7(D_B), defect witnesses,
corrected-domain H_B^W masses (a nonzero on W), and literal-HB=1 check."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np

HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/"outputs"
sys.path.insert(0,str(HERE))
import audit_lib as L, p95_lib as P95

P=7
CHECKS=[]
def chk(name,ok,detail=""):
    CHECKS.append({"check":name,"pass":bool(ok),"detail":str(detail)[:900]})
    print(("PASS " if ok else "FAIL ")+name+(" | "+str(detail)[:300] if detail else ""),flush=True)

def mod7_rank_and_basis(rows, ncols):
    """Row echelon rank + a basis (rows) over F7 via vectorized elimination."""
    M=np.array(rows,dtype=np.int64)
    M%=7
    N=len(M); r=0
    pivots=[]
    for c in range(ncols):
        if r>=N: break
        nz=np.flatnonzero(M[r:,c])
        if len(nz)==0: continue
        piv=r+int(nz[0])
        if piv!=r:
            tmp=M[r].copy(); M[r]=M[piv]; M[piv]=tmp
        inv=pow(int(M[r,c]),5,7)
        M[r]=(M[r]*inv)%7
        colv=M[r+1:,c].copy()
        nzl=np.flatnonzero(colv)
        if len(nzl):
            M[r+1+nzl]=(M[r+1+nzl]-(colv[nzl,None]*M[r][None,:]))%7
        pivots.append(c); r+=1
    return r, M[:r].copy(), pivots

def rref_list(rows, ncols):
    if len(rows)==0: return []
    M=[[int(v)%7 for v in row] for row in rows]
    r=0; piv=[]
    for c in range(ncols):
        pr=None
        for i in range(r,len(M)):
            if M[i][c]: pr=i; break
        if pr is None: continue
        M[r],M[pr]=M[pr],M[r]
        inv=pow(M[r][c],5,7)
        M[r]=[(v*inv)%7 for v in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]:
                f=M[i][c]
                M[i]=[(M[i][j]-f*M[r][j])%7 for j in range(ncols)]
        piv.append(c); r+=1
        if r==len(M): break
    return [row for row in M[:r] if any(row)]

def nullspace_basis(basis, ncols):
    """Basis of {a: a.w=0 for all w in basis}, as vectors in F7^ncols."""
    R=rref_list(basis,ncols)
    piv=[next(j for j,v in enumerate(row) if v) for row in R]
    pivset=set(piv)
    free=[j for j in range(ncols) if j not in pivset]
    out=[]
    for f in free:
        x=[0]*ncols; x[f]=1
        for row,p in zip(R,piv):
            x[p]=(-row[f])%7
        out.append(x)
    return out

def in_rowspace(Krows, a):
    R=rref_list(Krows,len(a))
    R2=rref_list(Krows+[list(a)],len(a))
    return len(R2)==len(R)

def main():
    t0=time.time()
    # build D sets (same independent constructions as 01)
    K21=np.array(P95.K21_ROWS,dtype=np.int64)%P
    K24=np.zeros((8,24),dtype=np.int64); uv=[0,0,4,0,0,1,0]
    for i in range(7):
        K24[i,0]=uv[i]; K24[i,3:]=K21[i]
    K24[7,0:3]=[1,2,3]
    K30=np.array(P95.K30_NEW_ROWS,dtype=np.int64)%P
    K9=np.array(P95.K9_KORDER_ROWS,dtype=np.int64)%P
    TSTAR=np.array([0,0,3,0,0,6,0],dtype=np.int64)
    D21=P95.build_coset_mitm(K21,np.zeros(7,dtype=np.int64),split_left=10)
    Dp=P95.build_coset_mitm(K21,TSTAR,split_left=10)
    Dm=P95.build_coset_mitm(K21,(-TSTAR)%P,split_left=10)
    D24=L.build_D_mitm(K24,split_left=12)
    T9=P95.box_chunk(0,3**9,9); D9=T9[(T9.astype(np.int64)@K9.T%P==0).all(axis=1)]
    bl=[]
    for row in D9:
        key="0" if row[5]==0 else ("p" if row[5]==1 else "m")
        Cc=D21 if key=="0" else (Dp if key=="p" else Dm)
        b=np.empty((len(Cc),30),dtype=np.int8); b[:,:9]=row[None,:]; b[:,9:]=Cc; bl.append(b)
    D30=np.vstack(bl)
    sets={"n21":(K21,D21),"n24new":(K24,D24),"n30new":(K30,D30)}
    res={"B":{}}
    # exact Decimal Z and u
    pi,cosv,uD,ln1u=L.dec_constants(120)
    getcontext().prec=120
    for name,(K,D) in sets.items():
        n=K.shape[1]; rK=len(L.rref_mod7(K.tolist())[0])
        tt=time.time()
        rW,basis,pivs=mod7_rank_and_basis(D,n)
        print(name,"rowspan rank",rW,"Krank",rK,"time",round(time.time()-tt,2),flush=True)
        ns=nullspace_basis(basis,n)
        chk(f"{name}_dimW_eq_n_minus_nullity", rW+len(ns)==n, (rW,len(ns),n))
        # number of defects = nullity - rK
        defect_vecs=[a for a in ns if not in_rowspace(K.tolist(),a)]
        # verify all ns vectors annihilate D and all rowspace vectors in ns
        ann_ok=all(bool(np.all((D.astype(np.int64)@np.array(a,dtype=np.int64))%7==0)) for a in ns)
        chk(f"{name}_nullspace_annihilates_D", ann_ok, f"dim Wperp={len(ns)}")
        # choose witness not in rowspace (first defect or combination)
        witness=defect_vecs[0] if defect_vecs else None
        chk(f"{name}_defect_exists", witness is not None, f"nu={n-rW}, rK={rK}, defects={len(defect_vecs)}")
        w_ok = witness is not None and not in_rowspace(K.tolist(),witness)
        w_ann = witness is not None and bool(np.all((D.astype(np.int64)@np.array(witness,dtype=np.int64))%7==0))
        chk(f"{name}_literal_witness_P0_1", w_ok and w_ann, {"witness":witness,"in_rowspace":not w_ok,"annihilates":w_ann})
        # exact Z from hist
        wt=(D!=0).sum(axis=1); hist={int(k):int(c) for k,c in zip(*np.unique(wt,return_counts=True))}
        mx=max(hist); up=[Decimal(1)]
        for _ in range(mx): up.append(up[-1]*uD)
        Z=sum((Decimal(c)*up[w] for w,c in hist.items()),Decimal(0))
        # weight1/2 projective masses nonzero on W
        # weight1
        wcol={}
        for j in range(n):
            if all(x[j]==0 for x in basis): continue  # e_j in Wperp -> a=0 on W
            if in_rowspace(K.tolist(),[1 if i==j else 0 for i in range(n)]):
                # could still be nonzero on W? rowspace(K) subset Wperp so e_j would be in Wperp; skip only if in Wperp
                pass
            # test actual: nonzero on W iff some basis row has basis[row][j]!=0
            if not any(row[j]!=0 for row in basis): continue
            # mass y_j=0
            mask=(D[:,j]==0)
            num=sum((uD**int(w) for w in wt[mask]),Decimal(0))
            wcol[j]=num/Z
        # weight2 projective: a=e_i + c e_j, c in 1..6; skip if vanishes on W
        # precompute weighted univariate and pair count for efficiency
        # For each pair, compute mass_zero for c in 1..6 via weighted 7x7 counts
        best=(Decimal(-1),None)
        vals=D.astype(np.int64)
        wdec=[uD**int(x) for x in wt]
        # use float weights -> exact Decimal later for best pairs; but masses via Decimal sum for candidates only
        # do exact Decimal sums for univariate
        for j,m in wcol.items():
            if m>best[0]: best=(m,("w1",j))
        # pair tables using exact? vectorized float first, then exact top verification
        wf=np.array([float(x) for x in wdec])
        Dv=D.astype(np.int64)
        cand=[]
        for i in range(n):
            for j in range(i+1,n):
                # skip if any a=e_i+c e_j vanishes on W for all c? per c check
                # restrict values to -1,0,1: bincount index (vi+1)*3+(vj+1)
                comb=(Dv[:,i]+1)*3+(Dv[:,j]+1)
                cnt=np.bincount(comb,weights=wf,minlength=9)
                # also unweighted for exact counts
                cntn=np.bincount(comb,minlength=9).astype(np.int64)
                for c in range(1,7):
                    # support2 mask: a nonzero on W iff some basis row w has w_i+c*w_j !=0 mod7
                    if not any((row[i]+c*row[j])%7!=0 for row in basis): continue
                    # zero eq vi+c*vj=0 with vi,vj in {-1,0,1} -> indices
                    z=0.0
                    for ii,vi in enumerate((-1,0,1)):
                        for jj,vj in enumerate((-1,0,1)):
                            if (vi+c*vj)%7==0:
                                z+=cnt[ii*3+jj]
                    cand.append((z,("w2",i,j,c)))
        cand.sort(key=lambda x:-x[0])
        # exact recompute top few
        top=[]
        for zf,desc in cand[:8]:
            if desc[0]=="w2":
                _,i,j,c=desc
                z=(Dv[:,i]+c*Dv[:,j])%7
                num=sum((wdec[k] for k in np.flatnonzero(z==0)),Decimal(0))
                mm=num/Z
            else:
                j=desc[1]; num=sum((wdec[k] for k in np.flatnonzero(Dv[:,j]==0)),Decimal(0)); mm=num/Z
            top.append((mm,desc))
            if mm>best[0]: best=(mm,desc)
        res["B"][name]={"n":n,"rankK":rK,"dimW":rW,"dimWperp":n-rW,"defect":n-rW-rK,
            "D":int(len(D)),"Z_prefix":format(Z,'f')[:80],"weight_hist":hist,
            "witness_a_mod7":witness,"witness_P0":"1",
            "max_weight_le_2_mass_nonzero_on_W":format(best[0],'f')[:60],
            "best_desc":best[1],
            "top_weight_le_2":[{"desc":d,"mass":format(m,'f')[:50]} for m,d in top],
            "examples_nullspace":ns[:3]}
        print(name,"dimW",rW,"rK",rK,"defect",n-rW-rK,"Z",format(Z,'f')[:30],"best mass",format(best[0],'f')[:30],best[1],flush=True)
    # check PodV witness vectors exactly
    podv={"n21":[0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0],
          "n24new":[6,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
          "n30new":[0,0,0,0,0,1,0,0,0,0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]}
    for name,a in podv.items():
        K,D=sets[name]
        aa=np.array(a,dtype=np.int64)
        ann=bool(np.all((D.astype(np.int64)@aa)%7==0))
        inr=in_rowspace(K.tolist(),a)
        chk(f"podv_witness_{name}_valid",ann and not inr,f"ann={ann} in_rowspace={inr}")
    res["podv_witness_check"]={name:{"annihilates_D":bool(np.all((sets[name][1].astype(np.int64)@np.array(a,dtype=np.int64))%7==0)),"in_rowspace_K":in_rowspace(sets[name][0].tolist(),a)} for name,a in podv.items()}
    (OUT/"02_span_audit.json").write_text(json.dumps({"checks":CHECKS,"result":res},indent=1))
    print("checks",sum(c["pass"] for c in CHECKS),"/",len(CHECKS),"elapsed",round(time.time()-t0,1))

if __name__=="__main__": main()
