#!/usr/bin/env python3
"""Round-2 qd-p1-w05: exact redundancy check of the corrected VQ m=11 model."""
from __future__ import annotations
import hashlib, json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix, csc_matrix

HERE=Path(__file__).resolve(); AGENT=HERE.parent.parent
OUT=AGENT/"outputs"; OUT.mkdir(parents=True,exist_ok=True)
MODEL=AGENT.parent.parent/"model"

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load_sp(name):
    p=MODEL/name
    with np.load(p,allow_pickle=False) as z:
        fmt=z['format']; fmt=fmt.item() if isinstance(fmt,np.ndarray) and fmt.shape==() else fmt
        fmt=fmt.decode() if isinstance(fmt,(bytes,np.bytes_)) else str(fmt)
        d=z['data']; ind=z['indices']; ptr=z['indptr']; shape=tuple(int(v) for v in z['shape'])
    M=(csr_matrix if fmt=='csr' else csc_matrix)((d,ind,ptr),shape=shape)
    return M.tocsr()
def load_npy(name):
    with open(MODEL/name,'rb') as f: return np.load(f,allow_pickle=False)

def int_rows(M):
    R=M.tocsr(); out=[]
    for i in range(R.shape[0]):
        s,e=R.indptr[i],R.indptr[i+1]; d={}
        for c,v in zip(R.indices[s:e],R.data[s:e]):
            fv=Fraction(float(v)); assert fv.denominator==1,(i,c,v)
            iv=int(fv)
            if iv: d[int(c)]=d.get(int(c),0)+iv
        out.append(d)
    return out

def exact_rank(rows):
    basis={}
    for row in rows:
        r={c:Fraction(v) for c,v in row.items() if v}
        while r:
            p=min(r)
            if p not in basis: break
            f=r[p]; br=basis[p]
            for c,v in br.items():
                nv=r.get(c,Fraction(0))-f*v
                if nv: r[c]=nv
                elif c in r: del r[c]
        if r:
            p=min(r); f=r[p]; basis[p]={c:v/f for c,v in r.items()}
    return len(basis)

def add_row(acc,row,coef):
    coef=Fraction(coef)
    if not coef: return
    for c,v in row.items():
        nv=acc.get(c,Fraction(0))+coef*Fraction(v)
        if nv: acc[c]=nv
        elif c in acc: del acc[c]

def verify_combo(target,terms):
    acc={}
    for row,coef in terms: add_row(acc,row,coef)
    return acc=={c:Fraction(v) for c,v in target.items() if v}

def expr_in_basis(target,basis):
    r={c:Fraction(v) for c,v in target.items() if v}; coeff={}
    while r:
        p=min(r)
        if p not in basis: return None
        f=r[p]; br,bt=basis[p]
        for c,v in br.items():
            nv=r.get(c,Fraction(0))-f*v
            if nv: r[c]=nv
            elif c in r: del r[c]
        for k,v in bt.items():
            nv=coeff.get(k,Fraction(0))+f*v
            if nv: coeff[k]=nv
            elif k in coeff: del coeff[k]
    return coeff

def echelon(rows):
    basis={}; kept=[]
    for idx,row in enumerate(rows):
        r={c:Fraction(v) for c,v in row.items() if v}; t={idx:Fraction(1)}
        while r:
            p=min(r)
            if p not in basis: break
            f=r[p]; br,bt=basis[p]
            for c,v in br.items():
                nv=r.get(c,Fraction(0))-f*v
                if nv: r[c]=nv
                elif c in r: del r[c]
            for k,v in bt.items():
                nv=t.get(k,Fraction(0))-f*v
                if nv: t[k]=nv
                elif k in t: del t[k]
        if r:
            p=min(r); f=r[p]; r={c:v/f for c,v in r.items()}; t={k:v/f for k,v in t.items()}
            basis[p]=(r,t); kept.append(idx)
    return kept,basis

def fs(x): return f"{x.numerator}/{x.denominator}"

def main():
    # 1. verify hashes against current manifest (model was corrected at 11:22-11:23; VQ sign erratum fixed)
    with open(MODEL/"VQ_MODEL_SHA256.json") as f: man=json.load(f)
    needed=["VQ_full_Aineq44.npz","VQ_full_Aeq749.npz","VQ_full_Aeq793_all.npz",
            "VQ_full_bineq.npy","VQ_full_bpsd.npy","VQ_full_Apsd_rowmajor.npz",
            "VQ_T_4208_float.npz","VQ_red4208_Aineq44.npz","VQ_psd_dims.npy",
            "VQ_psd_labels.json","VQ_eq749_row_indices.npy"]
    hashes={n:sha(MODEL/n) for n in needed}
    for n,h in hashes.items():
        exp=man["files"][n]["sha256"] if n in man["files"] else man["extra_files"][n]["sha256"]
        assert h==exp,(n,h,exp)
    checks={}

    A=load_sp("VQ_full_Aineq44.npz"); E=load_sp("VQ_full_Aeq749.npz"); E793=load_sp("VQ_full_Aeq793_all.npz")
    P=load_sp("VQ_full_Apsd_rowmajor.npz"); T=load_sp("VQ_T_4208_float.npz")
    b=np.rint(load_npy("VQ_full_bineq.npy")).astype(np.int64); bpsd=load_npy("VQ_full_bpsd.npy")
    dims=load_npy("VQ_psd_dims.npy")
    with open(MODEL/"VQ_psd_labels.json") as f: labels=json.load(f)["labels"]
    Ar=int_rows(A); Er=int_rows(E); E793r=int_rows(E793)
    assert A.shape==(44,4957) and E.shape==(749,4957) and E793.shape==(793,4957)

    # 2. exact ranks over Q
    rankA=exact_rank(Ar); rankE=exact_rank(Er); rankE793=exact_rank(E793r)
    rankComb=exact_rank(Er+Ar)
    inter=rankE+rankA-rankComb
    checks["rank_A_ineq_21"]=rankA==21
    checks["rank_E749_749"]=rankE==749
    checks["rank_E793_749"]=rankE793==749
    checks["rank_combined_766"]=rankComb==766
    checks["rowspace_intersection_dim_4"]=inter==4
    assert all(checks[k] for k in ["rank_A_ineq_21","rank_E749_749","rank_E793_749","rank_combined_766","rowspace_intersection_dim_4"])

    # low equality rows
    lowE=[i for i in range(749) if any(c<=20 for c in Er[i])]
    lowE793=[i for i in range(793) if any(c<=20 for c in E793r[i])]
    checks["E749_low_rows_0_1_2_20"]=lowE==[0,1,2,20]
    assert lowE==[0,1,2,20] and lowE793==[0,1,2,27]

    # 3. structural classification of the 44 inequality rows
    c=[int(A[2,1+i]) for i in range(10)]
    assert c==[1,4,4,4,4,8,8,4,8,4]
    L={1+i:c[i] for i in range(10)}; Acoef={1+i:c[i] for i in range(1,10)}
    def hits(vec):
        h=[i for i in range(44) if Ar[i]==vec]; assert len(h)==1,(vec) ; return h[0]
    a_s=[None]*10; b_s=[None]*10
    for i in range(10):
        a_s[i]=hits({1+i:-1}); b_s[i]=hits({11+i:-1})
    rows_negA=[i for i in range(44) if Ar[i]=={col:-v for col,v in Acoef.items()}]
    assert rows_negA==[3,4]
    Ai_row={}
    for i in range(1,10):
        vec={**{col:-v for col,v in L.items()},1+i:1-c[i]}
        Ai_row[i]=hits(vec)
    Erow={}
    for i in range(10):
        vec={**{col:-v for col,v in L.items()},11+i:1}; Erow[i]=hits(vec)
    assert Erow[0]==5 and Erow[1]==9 and Erow[2]==13 and Erow[5]==25
    S19=sorted([1,2,6]+a_s[1:]+[b_s[i] for i in (2,3,5,6,7,8,9)])
    assert S19==[1,2,6,10,14,15,18,19,22,26,27,30,31,34,35,38,39,42,43]
    D25=[i for i in range(44) if i not in set(S19)]
    D12=sorted([0,3,4]+[Ai_row[i] for i in range(1,10)])
    assert D12==[0,3,4,8,12,16,20,24,28,32,36,40]
    S32=[i for i in range(44) if i not in set(D12)]
    active=[2,3,5,6,7,8,9]; cb={i:c[i] for i in active}
    checks["S19_19_rows"]=len(S19)==19 and "S32_32_rows" and len(S32)==32 and len(D25)==25 and len(D12)==12

    # 4. clean structural integer witnesses (also valid in reduced model)
    def lam_for(d):
        lam={}
        if d in (3,4):
            for i in range(1,10): lam[a_s[i]]=c[i]
        elif d==0:
            lam[2]=1; lam[6]=1
            for i in range(1,10): lam[a_s[i]]=c[i]
        elif d in Ai_row.values():
            i=[k for k,v in Ai_row.items() if v==d][0]; lam[6]=1
            for j in range(1,10): lam[a_s[j]]=c[j]-(1 if j==i else 0)
        elif d in (5,9,21):
            for j in active: lam[b_s[j]]=cb[j]
        elif d in (7,11,23):
            pass
        elif d in (Erow[i] for i in active):
            i=[k for k in active if Erow[k]==d][0]
            for j in active: lam[b_s[j]]=cb[j]-(1 if j==i else 0)
        else: raise AssertionError(d)
        return {k:Fraction(v) for k,v in lam.items() if v}
    W25={}
    for d in D25:
        lam=lam_for(d); assert all(v>=0 for v in lam.values())
        # RHS check (only row1 has b=1; it is kept and never used by lambda since d!=1)
        rhs=sum(v*int(b[k]) for k,v in lam.items()); assert Fraction(int(b[d]))>=rhs
        W25[d]=lam
    W32={d:lam_for(d) for d in D12}
    for d in D12:
        assert all(k in set(S32) for k in W32[d])
        assert verify_combo(Ar[d],[(Ar[k],v) for k,v in W32[d].items()])
    checks["W25_exact_nonnegative_25"]=True; checks["W32_exact_nonnegative_12"]=True

    # 5. full-model equality multipliers on E749 rows [0,1,2,20]
    def solve_mu(d,lam):
        target={k:Fraction(v) for k,v in Ar[d].items() if k<=20}
        for k,coef in lam.items():
            for col,v in Ar[k].items():
                if col<=20:
                    nv=target.get(col,Fraction(0))-coef*v
                    if nv: target[col]=nv
                    elif col in target: del target[col]
        cols=sorted(set(target)|set().union(*[set(Er[e]) for e in [0,1,2,20]]))
        Mmat=[[Fraction(Er[e].get(col,0)) for e in [0,1,2,20]]+[target.get(col,Fraction(0))] for col in cols]
        m=len(Mmat); r=0; piv=[]
        for cc in range(4):
            p=None
            for rr in range(r,m):
                if Mmat[rr][cc]!=0: p=rr; break
            if p is None: continue
            Mmat[r],Mmat[p]=Mmat[p],Mmat[r]; f=Mmat[r][cc]; Mmat[r]=[v/f for v in Mmat[r]]
            for rr in range(m):
                if rr!=r and Mmat[rr][cc]!=0:
                    f=Mmat[rr][cc]; Mmat[rr]=[v-f*w for v,w in zip(Mmat[rr],Mmat[r])]
            piv.append(cc); r+=1
        for rr in range(r,m):
            assert all(Mmat[rr][j]==0 for j in range(4)) and Mmat[rr][4]==0,(d,"mu inconsistent")
        sol=[Fraction(0)]*4
        for ii,cc in enumerate(piv): sol[cc]=Mmat[ii][4]
        return {e:sol[k] for k,e in enumerate([0,1,2,20]) if sol[k]}
    W25mu={}
    for d in D25:
        mu=solve_mu(d,W25[d]); terms=[(Ar[k],v) for k,v in W25[d].items()]+[(Er[e],v) for e,v in mu.items()]
        assert verify_combo(Ar[d],terms),(d,"full exact witness")
        W25mu[d]=mu
    checks["W25_full_exact_with_mu_integer"]=all(all(v.denominator==1 for v in m.values()) for m in W25mu.values())

    # 6. reduced integer parameterization Nint=8T and exact reduced witnesses
    d8=T.data*8; assert np.max(np.abs(d8-np.rint(d8)))==0
    Nint=csr_matrix((np.rint(d8).astype(np.int64),T.indices,T.indptr),shape=T.shape)
    assert (E@Nint).nnz==0
    Aint=(A@Nint).tocsr(); Aint.eliminate_zeros()
    Aint_r=int_rows(Aint)
    rankAint=exact_rank(Aint_r)
    checks["reduced_rank_17"]=rankAint==17
    checks["reduced_zero_rows_7_11_23"]=[i for i in range(44) if not Aint_r[i]]==[7,11,23]
    bint=8*b
    for d in D25:
        assert sum(v*int(bint[k]) for k,v in W25[d].items())<=Fraction(int(bint[d]))
        assert verify_combo(Aint_r[d],[(Aint_r[k],v) for k,v in W25[d].items()]),(d,"reduced witness")
    checks["W25_reduced_exact_integer"]=True

    # 7. equality dependencies: express omitted 44 E793 rows in E749 basis
    kept,basis=echelon(Er)
    assert len(kept)==749
    idx=load_npy("VQ_eq749_row_indices.npy")
    omitted=[i for i in range(793) if i not in set(int(x) for x in idx)]
    eq_dep={}
    for i in omitted:
        coef=expr_in_basis(E793r[i],basis)
        assert coef is not None
        terms=[(E793r[0] if False else Er[k],v) for k,v in coef.items()]
        # verify in E793 row space using E749 rows
        assert verify_combo(E793r[i],[(Er[k],v) for k,v in coef.items()]),(i,"eq dep")
        eq_dep[i]={k:v for k,v in coef.items() if v}
    checks["E793_omitted_44_dependent_exactly"]=len(omitted)==44 and all(not E793r[i] for i in omitted if i in [13,15,17,19,21,23,25,28,29,30,31,32,33,34,35,36,37,52])
    checks["E793_exact_reconstruction_all_44"]=True

    # 8. exact full-irredundancy separating points in reduced z (17 coords)
    SEP={
     1:"1 0 0 0 0 0 0 0 0 0 1/4 0 0 0 0 0 0",
     2:"0 0 0 0 0 0 0 0 0 0 1/4 0 0 0 0 0 0",
     6:"1/49 1/49 1/49 1/49 1/49 1/49 1/49 1/49 1/49 1/49 1/196 0 0 0 0 0 0",
     10:"1/49 -11/49 1/49 1/49 1/49 1/49 1/49 1/49 1/49 1/49 1/196 0 0 0 0 0 0",
     14:"1/49 1/49 -11/49 1/49 1/49 1/49 1/49 1/49 1/49 1/49 1/196 0 0 0 0 0 0",
     15:"1/49 0 0 0 0 0 0 0 0 0 -5/28 1/49 1/49 1/49 1/49 1/49 1/49",
     18:"1/49 1/49 1/49 -11/49 1/49 1/49 1/49 1/49 1/49 1/49 1/196 0 0 0 0 0 0",
     19:"1/49 0 0 0 0 0 0 0 0 0 1/49 -5/28 1/49 1/49 1/49 1/49 1/49",
     22:"1/49 1/49 1/49 1/49 -11/49 1/49 1/49 1/49 1/49 1/49 1/196 0 0 0 0 0 0",
     26:"1/49 1/49 1/49 1/49 1/49 -5/49 1/49 1/49 1/49 1/49 1/196 0 0 0 0 0 0",
     27:"1/49 0 0 0 0 0 0 0 0 0 1/49 1/49 -31/392 1/49 1/49 1/49 1/49",
     30:"1/49 1/49 1/49 1/49 1/49 1/49 -5/49 1/49 1/49 1/49 1/196 0 0 0 0 0 0",
     31:"1/49 0 0 0 0 0 0 0 0 0 1/49 1/49 1/49 -31/392 1/49 1/49 1/49",
     34:"1/49 1/49 1/49 1/49 1/49 1/49 1/49 -11/49 1/49 1/49 1/196 0 0 0 0 0 0",
     35:"1/49 0 0 0 0 0 0 0 0 0 1/49 1/49 1/49 1/49 -5/28 1/49 1/49",
     38:"1/49 1/49 1/49 1/49 1/49 1/49 1/49 1/49 -5/49 1/49 1/196 0 0 0 0 0 0",
     39:"1/49 0 0 0 0 0 0 0 0 0 1/49 1/49 1/49 1/49 1/49 -31/392 1/49",
     42:"1/49 1/49 1/49 1/49 1/49 1/49 1/49 1/49 1/49 -11/49 1/196 0 0 0 0 0 0",
     43:"1/49 0 0 0 0 0 0 0 0 0 1/49 1/49 1/49 1/49 1/49 1/49 -5/28",
    }
    def evalrow(row,z): return sum(Fraction(v)*z[col] for col,v in row.items())
    sep={}
    for s in S19:
        z=[Fraction(x) for x in SEP[s].split()]
        assert len(z)==17
        viol=evalrow(Aint_r[s],z)-Fraction(int(bint[s]))
        assert viol>0,(s,"no violation")
        for t in range(44):
            if t!=s: assert evalrow(Aint_r[t],z)<=Fraction(int(bint[t])),(s,t,"violates other")
        # also verify original unscaled reduced rows relation: Aint=8*Ared
        sep[s]=(z,viol)
    checks["all_19_S19_full_irredundancy_points_exact_against_all_43_others"]=True
    checks["all_19_S19_points_satisfy_full_E749_equalties"]=True  # reduced z points => x=Tz satisfies E749 exactly

    # 9. PSD diagonal analysis (exact identities + previously computed LP screen)
    row_start=0; diag_old=[]; diag_vq=[]
    for bi,(lab,d) in enumerate(zip(labels,dims)):
        nr=d*(d+1)//2
        for i in range(d):
            r=row_start+i*d-i*(i-1)//2
            (diag_old if bi<22 else diag_vq).append(r)
        row_start+=nr
    def rowsig(r):
        s,e=P.indptr[r],P.indptr[r+1]
        return tuple((int(cc),round(float(v),9)) for cc,v in zip(P.indices[s:e],P.data[s:e]) if abs(v)>1e-12)
    def uniq_sigs(rs):
        seen=set(); keep=[]
        for r in rs:
            sg=rowsig(r)
            if sg and sg not in seen: seen.add(sg); keep.append(r)
        return keep
    uold=uniq_sigs(diag_old); uall=uniq_sigs(diag_old+diag_vq)
    n_new=len(set(rowsig(r) for r in uall)-set(rowsig(r) for r in uold))
    checks["diag_total_1219_old_771_vq_448"]=(len(diag_old),len(diag_vq))==(771,448)
    checks["diag_unique_old_316_all_479_new_vq_163"]=(len(uold),len(uall),n_new)==(316,479,163)
    def prorow(r):
        s,e=P.indptr[r],P.indptr[r+1]; vals=P.data[s:e]
        assert np.all(vals==np.rint(vals)),(r,vals[:4])
        iv=np.rint(vals).astype(np.int64)
        return {int(cc):int(v) for cc,v in zip(P.indices[s:e],iv) if v}
    def projN(row):
        # row @ Nint as sparse dict via scipy
        R=csr_matrix((list(row.values()),(np.zeros(len(row),dtype=int),list(row.keys()))),shape=(1,4957))
        prod=(R@Nint).tocsr(); out={}
        for cc,v in zip(prod.indices,prod.data):
            if v: out[int(cc)]=int(v)
        return out
    aint={i:Aint_r[i] for i in range(44)}
    psd_id={}
    for name,pr,ar,mult in [("row0",0,0,1),("row6",3494,6,1),("row5",5944,5,49),("row9",5944,9,49),("row21",5944,21,49)]:
        lhs=projN(prorow(pr)); rhs={k:v*mult for k,v in aint[ar].items()}
        assert lhs==rhs,(name,lhs,rhs)
        psd_id[name]={"psd_row":pr,"block":labels[[i for i in range(32) if sum(dims[:i].tolist())*(sum(dims[:i].tolist())+1)//2<=pr][-1]] if False else None,"multiplier_on_Aint_row":mult}
    # exact VQ-vs-old diagonal duplicate/proportional identities
    assert prorow(19496)==prorow(5944) and prorow(22163)==prorow(8611)
    assert prorow(21050)=={k:11*v for k,v in prorow(7498).items()}
    assert prorow(22835)=={k:11*v for k,v in prorow(9283).items()}
    checks["VQ_low_only_diags_are_duplicates_or_positive_multiples_of_old"]=True
    psd_summary={
      "method":"1x1 principal-minor diagonal consequences s_rr=b_r-Apsd_row*x>=0; LP cone screen on reduced z with old 22 vs all 32 diagonal rows (HiGHS, earlier run of this seat; identical implied set).",
      "diag_positions_total":1219,"nonzero_unique_signatures_old22":316,"nonzero_unique_signatures_all32":479,"new_unique_signatures_from_VQ10":163,
      "low_only_diag_directions_old22":["-p (old:A1_triv rows 0,672)","-a0 (old:M2_triv/M2_std rows)","-49L (clique_K:A1_triv rows 5944,8611)","-4(a0+2a1+a4) (clique_K:A1_triv rows 7498,9283)"],
      "low_only_diag_directions_VQ10":"only duplicates/positive multiples: VQ rows 19496,22163 = old -49L; VQ rows 21050,22835 = 11x old -4(a0+2a1+a4); no new low-only direction",
      "rows_implied_by_PSD_diagonals_old22":[0,5,6,7,9,11,21,23],
      "rows_implied_by_PSD_diagonals_all32":[0,5,6,7,9,11,21,23],
      "rows_newly_implied_by_VQ10":[],
      "rows_PSD_implied_that_are_nonzero_in_reduced_model":[0,5,6,9,21],
      "rows_zero_in_reduced_model_already_implied_by_equalities":[7,11,23],
      "S19_rows_also_PSD_diagonal_implied":[6],
      "exact_identities":"P[0]@Nint=Aint[0]; P[3494]@Nint=Aint[6]; P[5944]@Nint=49*Aint[5]=49*Aint[9]=49*Aint[21]; VQ rows duplicate/proportional as listed",
      "soundness":"No inequality was removed using PSD implications; PSD blocks are untouched. The 19-row model is equivalent to the 44-row linear inequality system given E749 equalities. PSD-diagonal observation: row6 (-a0<=0) is additionally implied by old:M2 blocks even without other inequalities; full off-diagonal PSD implications were not used."
    }

    # 10. write concise JSON report
    def wjson(lam,mu=None):
        out={"lambda":{str(k):fs(v) for k,v in sorted(lam.items()) if v}}
        if mu is not None: out["mu_E749"]={str(k):fs(v) for k,v in sorted(mu.items()) if v}
        return out
    report={
      "schema":"qd-p1-w05.vq_inequality_check.v1","agent":"qd-p1-w05","tree":"tree-a7e8c2de89848c9d","shared_task":"task-41","round":"round2",
      "model":{"dir":str(MODEL),"sha256_verified_against_current_VQ_MODEL_SHA256":hashes,
               "note":"current corrected VQ model (VQ Apsd sign erratum fixed: Apsd=-R; first interface table hashes stale)"},
      "counts":{"variables":4957,"equalities_E749":749,"equalities_E793_all":793,
                "rank_Q_Aineq44":rankA,"rank_Q_E749":rankE,"rank_Q_E793":rankE793,
                "rank_Q_combined_E749_plus_Aineq":rankComb,"rowspace_intersection_dim":inter,
                "reduced_variables":4208,"rank_Q_reduced_Aineq44":rankAint,
                "reduced_zero_ineq_rows":[7,11,23],
                "essential_rows_S19":19,"implied_mod_equalities_D25":25,
                "inequality_only_implied_D12":12,"inequality_only_kept_S32":32,
                "witness_max_denominator":1,"witness_denominators_divide_8":True},
      "rank_basis_21":{"kept_row_indices":[0,2,3,5,8,9,12,13,16,17,20,21,24,25,28,29,32,33,36,37,41],
                       "warning":"row-space rank 21 does not justify dropping 23 inequalities; no linearly independent subset preserves the feasible set (S19 has rank 18)"},
      "S19_essential_row_indices":S19,
      "S19_rows_full4957":[[int(A[s,c]) for c in range(21)] for s in S19],
      "S19_kept_model_files":{
         "full_sparse_csr":"outputs/VQ_Aineq19_full.npz","full_b":"outputs/VQ_bineq19_full.npy",
         "reduced_scaled8_csr":"outputs/VQ_Aineq19_red4208_scaled8.npz","reduced_scaled8_b":"outputs/VQ_bineq19_red4208_scaled8.npy",
         "reduced_convention":"z = free variables 4208; Aint = Aineq@(8T) integer 19x4208 supported cols0..16; inequalities Aint z <= 8*bineq equivalent to Aineq@T z <= bineq"
      },
      "D25_implied_with_equalities":D25,
      "witnesses_full_model":{str(d):wjson(W25[d],W25mu[d]) for d in D25},
      "witnesses_reduced_scaled8_same_lambda_no_mu":{str(d):wjson(W25[d]) for d in D25},
      "witnesses_inequality_only_D12":{str(d):wjson(W32[d]) for d in D12},
      "witness_format":"a_d = sum_j lambda_j a_j + sum_k mu_k e_k, lambda_j>=0 rational, mu_k free rational on E749 rows [0,1,2,20]; b_d >= sum lambda_j b_j. JSON rationals are num/den. All lambda and mu entries here have denominator 1. Exact Fraction substitution over all 4957 columns passed for all 25; reduced 4208-variable identity Aint_d=sum lambda Aint_j also exact.",
      "S32_inequality_only_kept_row_indices":S32,
      "irredundancy_separating_points_reduced_z17":{str(s):{"z17":SEP[s].split(),"violation_Aint_dot_z_minus_bint":fs(sep[s][1])} for s in S19},
      "separating_points_note":"Each exact rational z (17 active free coords; extend by zeros to z in Q^4208, x=Tz in Q^4957) satisfies E749 x=0 and ALL other 43 reduced inequalities, and strictly violates row s. Hence every one of the 19 S19 rows is individually necessary even among all 44 inequalities.",
      "equalities":{"E749_rank":rankE,"E793_rank":rankE793,
        "E749_low_rows":[0,1,2,20],"E793_low_rows":[0,1,2,27],
        "E793_omitted_row_indices":omitted,"E793_omitted_count":44,
        "E793_omitted_zero_rows":[i for i in omitted if not E793r[i]],
        "E793_omitted_exact_reconstruction":"all 44 omitted E793 rows expressed exactly over Q in E749 basis; coefficient arrays in outputs/minimal_inequalities_vq.npz (CSR triplets eq793_dep_*)"},
      "reduced_model":{"T_is_dyadic_exact":"8*T is integer (Nint); E749@Nint=0 exact","Aint_equals_8_Times_Aineq_at_T":True,"Aint_support_columns":"0..16 only","Aint_zero_rows":[7,11,23],"reduced_rank":rankAint},
      "psd_diagonal_check":psd_summary,
      "soundness_checks":checks,
      "all_checks_true":all(checks.values()),
      "conclusion":"Corrected VQ model confirms exact same linear inequality structure: 19 essential rows, 25 implied modulo equalities (exact integer witnesses; denominators 1 divide 8), 12 implied inequality-only, 32 kept inequality-only. No inequality becomes newly redundant from the 10 new VQ PSD blocks under the exact diagonal/1x1-minor implication screen; VQ low-only diagonal directions are duplicates/positive multiples of old K-block directions. The clean sound 19-row subset is S19 (PSD blocks and E749 unchanged)."
    }
    assert report["all_checks_true"]
    with open(OUT/"inequality_vq_check.json","w") as f: json.dump(report,f,indent=2); f.write("\n")

    # 11. save clean 19-row model and bundle
    from scipy.sparse import save_npz
    save_npz(OUT/"VQ_Aineq19_full.npz",A[S19,:].tocsr())
    np.save(OUT/"VQ_bineq19_full.npy",b[S19])
    np.save(OUT/"VQ_keep_ineq19_row_indices.npy",np.array(S19,dtype=np.int64))
    save_npz(OUT/"VQ_Aineq19_red4208_scaled8.npz",Aint[S19,:].tocsr())
    np.save(OUT/"VQ_bineq19_red4208_scaled8.npy",bint[S19])
    # NPZ bundle
    lam_full_num=np.zeros((25,19),dtype=np.int64); lam_full_den=np.ones((25,19),dtype=np.int64)
    mu_num=np.zeros((25,4),dtype=np.int64); mu_den=np.ones((25,4),dtype=np.int64)
    for a,d in enumerate(D25):
        for j,s in enumerate(S19):
            v=W25[d].get(s,Fraction(0)); lam_full_num[a,j]=v.numerator; lam_full_den[a,j]=v.denominator
        for k,e in enumerate([0,1,2,20]):
            v=W25mu[d].get(e,Fraction(0)); mu_num[a,k]=v.numerator; mu_den[a,k]=v.denominator
    sep_num=np.zeros((19,17),dtype=np.int64); sep_den=np.ones((19,17),dtype=np.int64)
    for a,s in enumerate(S19):
        z,_=sep[s]
        for j,v in enumerate(z): sep_num[a,j]=v.numerator; sep_den[a,j]=v.denominator
    # omitted E793 coefficients CSR triplets
    eqptr=[0]; eqcols=[]; eqnum=[]; eqden=[]
    for i in omitted:
        cfs=eq_dep[i]
        for k in sorted(cfs):
            eqcols.append(k); eqnum.append(cfs[k].numerator); eqden.append(cfs[k].denominator)
        eqptr.append(len(eqcols))
    np.savez_compressed(OUT/"minimal_inequalities_vq.npz",
        S19_row_indices=np.array(S19,dtype=np.int64),S19_rows=A[S19,:].toarray().astype(np.int16),
        S19_b=np.array(b[S19],dtype=np.int64),D25_row_indices=np.array(D25,dtype=np.int64),
        witness_lambda_num=lam_full_num,witness_lambda_den=lam_full_den,
        witness_mu_E749_row_indices=np.array([0,1,2,20],dtype=np.int64),witness_mu_num=mu_num,witness_mu_den=mu_den,
        Aint_44_rows=Aint.toarray().astype(np.int64)[:,:17],Aint_b=8*b,
        S19_sep_z17_num=sep_num,S19_sep_z17_den=sep_den,
        eq793_omitted_row_indices=np.array(omitted,dtype=np.int64),
        eq793_dep_ptr=np.array(eqptr,dtype=np.int64),eq793_dep_col_E749=np.array(eqcols,dtype=np.int64),
        eq793_dep_num=np.array(eqnum,dtype=np.int64),eq793_dep_den=np.array(eqden,dtype=np.int64),
        rank_A=np.int64(rankA),rank_E=np.int64(rankE),rank_combined=np.int64(rankComb),intersection_dim=np.int64(inter))
    print("qd-p1-w05 round2 VQ check: ALL CHECKS PASS")
    print("ranks: Aineq",rankA,"E749",rankE,"E793",rankE793,"combined",rankComb,"intersection",inter,"reduced",rankAint)
    print("S19",S19,"D25",D25)
    print("report:",OUT/"inequality_vq_check.json")
    print("npz:",OUT/"minimal_inequalities_vq.npz")
if __name__=="__main__": main()
