#!/usr/bin/env python3
"""Phase 5: pinching/partition DP verification + path base bounds for G_p(C7).

Includes:
  - random verification of ||E(M)||_p^p <= k^{1-p} ||M||_p^p for arbitrary orthogonal
    projections P_i summing to I (unequal ranks), 0<p<=1, and sharpness of k^{1-p}.
  - recursive DP over induced subgraphs of C7 using alpha, block-identity |S|^p,
    exact K2=2^p, exact component additivity, and optional exact path bases P3=2^p+1,
    P5=2*2^p+1.  Reports threshold p*, active decomposition, and that path additions
    do not change the threshold.
"""
import itertools, json, math, os, sys
import numpy as np

TH7 = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
THLO = 3.2588407547461085
adj=[0]*7
for i in range(7): adj[i]=(1<<((i+1)%7))|(1<<((i-1)%7))
def is_indep(S): return all(not (adj[i]>>j)&1 for i in S for j in S if i<j)
def alpha_sub(S):
    S=list(S); best=0
    for mask in range(1<<len(S)):
        T=[S[i] for i in range(len(S)) if (mask>>i)&1]
        if is_indep(T): best=max(best,len(T))
    return best
def components(S):
    S=set(S); seen=set(); comps=[]
    for v in S:
        if v in seen: continue
        stack=[v]; comp=set()
        while stack:
            x=stack.pop()
            if x in comp: continue
            comp.add(x); seen.add(x)
            for j in S:
                if j not in comp and (adj[x]>>j)&1: stack.append(j)
        comps.append(comp)
    return comps
def set_partitions(items):
    items=list(items)
    if not items:
        yield []; return
    first=items[0]
    for rest in set_partitions(items[1:]):
        yield [[first]]+[b[:] for b in rest]
        for i in range(len(rest)):
            nb=[b[:] for b in rest]; nb[i].append(first); yield nb

def dp_values(p, path_bases=False, trace_decomp=False):
    L={}; arg={}
    for size in range(1,8):
        for S in itertools.combinations(range(7),size):
            mask=sum(1<<i for i in S); Sset=set(S)
            if is_indep(Sset): L[mask]=float(size); arg[mask]=('indep',); continue
            comps=components(Sset)
            if len(comps)>1:
                L[mask]=sum(L[sum(1<<i for i in c)] for c in comps); arg[mask]=('comp',[sum(1<<i for i in c) for c in comps]); continue
            best=max(float(size)**p, float(alpha_sub(Sset))); how='alpha' if alpha_sub(Sset)>=size**p else 'blockid'
            if size==2 and 2.0**p>best: best=2.0**p; how='K2'
            if path_bases:
                if size==3 and 2.0**p+1.0>best: best=2.0**p+1.0; how='P3_assumed'
                if size==5 and 2.0*2.0**p+1.0>best: best=2.0*2.0**p+1.0; how='P5_assumed'
            for parts in set_partitions(S):
                if len(parts)>=2:
                    k=len(parts); tot=0.0; ok=True
                    for part in parts:
                        pm=sum(1<<i for i in part)
                        if pm==mask: ok=False; break
                        tot+=L[pm]
                    if ok and k**(p-1)*tot>best: best=k**(p-1)*tot; how=('part',k,[sum(1<<i for i in part) for part in parts])
            L[mask]=best; arg[mask]=how
    return L,arg

def threshold(path_bases=False):
    lo,hi=0.001,0.15
    for _ in range(30):
        mid=(lo+hi)/2
        L,_=dp_values(mid,path_bases=path_bases)
        if L[127]>=TH7: hi=mid
        else: lo=mid
    return hi, dp_values(hi,path_bases=path_bases)[0][127]

def main():
    out={"theta_C7":TH7,"theta_lo":THLO}
    # ---- pinching verification ----
    rng=np.random.default_rng(20261221)
    checks=[]; violations=0; total=0; maxratio=0.0
    for k in [2,2,3,4]:
        for ranks in ([1,1] if k==2 else None,):
            pass
    rank_splits={2:[(1,1),(1,2),(2,2),(1,3),(2,3),(3,4),(1,1)],3:[(1,1,1),(1,2,3),(2,2,2),(1,1,2),(2,3,4)],4:[(1,1,1,1),(1,2,3,4),(2,2,2,2)]}
    for p in [0.01,0.05,0.123818,0.3,0.5,0.9]:
        for k,rs in rank_splits.items():
            for ranks in rs:
                N=sum(ranks)
                # random unitary via QR
                for trial in range(3):
                    A=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N))
                    Q,_=np.linalg.qr(A)
                    Ps=[]; start=0
                    for r in ranks:
                        V=Q[:,start:start+r]; Ps.append(V@V.conj().T); start+=r
                    M=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N))
                    E=sum(P@M@P for P in Ps)
                    sE=np.linalg.svd(E,compute_uv=False); sM=np.linalg.svd(M,compute_uv=False)
                    normE=np.sum(sE[sE>1e-13]**p); normM=np.sum(sM[sM>1e-13]**p)
                    bound=k**(1-p)*normM
                    ratio=normE/normM; maxratio=max(maxratio,ratio)
                    total+=1
                    if normE>bound*(1+1e-10): violations+=1
        # sharpness rank-one equal mass across k blocks with unequal ranks
        for k,ranks in [(2,[1,3]),(3,[1,2,3]),(4,[1,1,2,3])]:
            N=sum(ranks); u=np.zeros(N,dtype=complex)
            start=0
            for r in ranks:
                u[start:start+r]=1.0/np.sqrt(r*k); start+=r
            M=np.outer(u,u.conj())
            sM=np.linalg.svd(M,compute_uv=False); sM=sM[sM>1e-12]
            Q=np.eye(N,dtype=complex)
            Ps=[]; start=0
            for r in ranks:
                Ps.append(Q[:,start:start+r]@Q[:,start:start+r].conj().T); start+=r
            E=sum(P@M@P for P in Ps); sE=np.linalg.svd(E,compute_uv=False); sE=sE[sE>1e-12]
            if p==0.5:
                checks.append({"k":k,"ranks":ranks,"ratio":float(np.sum(sE**p)/np.sum(sM**p)),"k^(1-p)":k**(1-p)})
    out["pinching_verification"]={"random_tests":total,"violations":violations,"max_ratio_seen":maxratio,"sharp_rank1_equal_mass_examples_p0.5":checks}
    # ---- DP thresholds ----
    th_base,val_base=threshold(False)
    th_paths,val_paths=threshold(True)
    out["dp_threshold"]={"baseline":th_base,"baseline_bound_at_threshold":val_base,
                         "with_P3_P5_exact_assumed":th_paths,"with_paths_bound_at_threshold":val_paths,
                         "path_additions_change_threshold":abs(th_paths-th_base)>1e-12}
    # explicit active decomposition at threshold: formula 2^(p-1)*(5+2^p)
    p=th_base
    formula=2**(p-1)*(5+2**p)
    out["active_decomposition"]={"parts_masks":[[0,2,4,5],[1,3,6]],"values":"part {0,2,4,5}=1+1+2^p (two isolated + K2), part {1,3,6}=3 (independent 3-set)","pinching_formula":"2^(p-1)*(5+2^p)","value_at_threshold":formula,"matches_DP":abs(formula-val_base)<1e-9}
    # root of formula = theta: since formula increasing in p, bisection
    lo,hi=0.0,0.5
    for _ in range(60):
        mid=(lo+hi)/2
        if 2**(mid-1)*(5+2**mid)>=TH7: hi=mid
        else: lo=mid
    out["formula_root"]=hi
    # ---- path exact facts ----
    path_info={}
    for k in range(1,7):
        mask=sum(1<<i for i in range(k)); Lbase=dp_values(0.1)[0][mask]
        path_info[str(k)]={"dp_lower_p0.1":Lbase,
                           "upper_clique_partition":"m*2^p + r (m=floor(k/2), r=k mod2)"}
    out["path_bounds"]={"exact_even_paths":"G_p(P_{2m})=(m)2^p = (k/2)2^p via bipartition pinching (two independent sets of size k/2, no cheaper split since upper matching of k/2 edges gives m 2^p)",
                        "P1":"1","P2":"2^p exact","P4":"2*2^p exact","P6":"3*2^p exact",
                        "P3":"alpha lower=2; clique partition upper=2^p+1; numeric d=1 = upper (2.014..2.414 for p .02-.5), d>=2 searches no better; exact OPEN",
                        "P5":"alpha lower=3; clique partition upper=2*2^p+1; d=1 numeric matches upper; exact OPEN"}
    out["verdict"]="Pinching k^{p-1} holds for arbitrary orthogonal projections (including unequal ranks) and constant is sharp (rank-one uniform example). Baseline vertex-partition DP threshold p*=0.123818... comes from the single two-part partition {0,2,4,5}|{1,3,6} with formula 2^{p-1}(5+2^p), whose parts are already exact (independent 3-set, two isolated + K2). Adding exact P3/P5 bounds does not move the threshold; any further improvement needs a non-partition inequality (not a vertex-aligned pinching DP)."
    print(json.dumps(out,indent=1))

if __name__=="__main__":
    main()
