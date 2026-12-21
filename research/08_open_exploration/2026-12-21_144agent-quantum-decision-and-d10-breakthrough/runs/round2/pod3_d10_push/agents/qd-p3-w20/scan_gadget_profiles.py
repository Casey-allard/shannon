#!/usr/bin/env python3
"""Reconstruct feasible independent complementary transversals P_H,P_V for each
factor code from the exact transversal MILP solution, and extract feasible Gao
gadget profiles (a,t,s,o,h,v) using auxiliary sets X=(I+shift)\\Z with
Z=N(P_H) cap N(P_V), over translations of the factor code I.

For d<=7 all 7^d translations are evaluated exactly by cyclic FFT correlation.
For d=8,9 (where 7^d is 5.76M / 40.35M) we sample 1000 deterministic random
translations plus unit basis shifts and record the best profile found; these
are constructive lower bounds, while the t_max ceilings come from the exact
transversal MILPs (or centre bound for d8).
Output: gadget_profiles_full_t.json
"""
import numpy as np, json, os, itertools, time, random, sys
W=os.path.dirname(os.path.abspath(__file__))
with open(W+"/factor_private_stats.json") as f: stats=json.load(f)
def chunk_independent(pts):
    a=np.array(pts,dtype=np.int64); n=len(a)
    if n<2: return True
    for i in range(0,n,600):
        blk=a[i:i+600]
        diff=np.abs(blk[:,None,:]-a[None,:,:]); diff=np.minimum(diff,7-diff)
        conf=(diff<=1).all(axis=2)
        gi=np.arange(i,min(i+600,n))[:,None]; gj=np.arange(n)[None,:]
        conf &= (gi!=gj)
        if conf.any(): return False
    return True
def box_neigh(mask_arr):
    c=mask_arr.astype(np.int16)
    for ax in range(c.ndim):
        c=np.roll(c,1,axis=ax)+c+np.roll(c,-1,axis=ax)
    return c>0
def profile_from_corr(a,corrNH,corrNV,corrZ):
    z=corrZ; s=a-z; h=corrNH-z; v=corrNV-z; o=s-h-v
    if np.any(s<0) or np.any(h<0) or np.any(v<0) or np.any(o<0): raise RuntimeError("bad corr")
    return s,h,v,o
allres={}
names=[f"d{d}" for d in range(1,10)]
for name in names:
    t0=time.time(); d=int(name[1:]); arr=np.load(W+f"/factor_{name}.npy"); a=len(arr)
    z=np.load(W+f"/private_pairs_{name}.npz")
    centers=z["centers"]; qs=z["q"]
    rec=stats["factors"][name]
    sel=rec["tmax_selected_pairs"]; cols=rec["tmax_colors"]
    shape=(7,)*d
    rcoords=np.array([np.unravel_index(int(c),shape) for c in centers],dtype=np.int64)
    PH=[];PV=[]
    for idx,col in zip(sel,cols):
        r=tuple(int(x) for x in rcoords[idx]); q=tuple(int(x) for x in qs[idx])
        if col==0: PH.append(r); PV.append(q)
        else: PH.append(q); PV.append(r)
    okH=chunk_independent(PH); okV=chunk_independent(PV)
    if not(okH and okV): raise RuntimeError((name,"transversals not independent",okH,okV))
    # grids
    idxs=np.array([np.ravel_multi_index(tuple(p),shape) for p in arr],dtype=np.int64)
    Iarr=np.zeros(shape,dtype=bool); Iarr.reshape(-1)[idxs]=True
    PHarr=np.zeros(shape,dtype=bool); PHarr.reshape(-1)[np.array([np.ravel_multi_index(tuple(p),shape) for p in PH],dtype=np.int64)]=True
    PVarr=np.zeros(shape,dtype=bool); PVarr.reshape(-1)[np.array([np.ravel_multi_index(tuple(p),shape) for p in PV],dtype=np.int64)]=True
    NH=box_neigh(PHarr); NV=box_neigh(PVarr); Z=NH&NV
    del PHarr,PVarr
    zfrac=float(Z.sum())/Z.size
    if d<=7:
        FI=np.fft.fftn(Iarr.astype(np.float64))
        def corr(S):
            FS=np.fft.fftn(S.astype(np.float64))
            return np.rint(np.fft.ifftn(np.conj(FI)*FS).real).astype(np.int32)
        cNH=corr(NH); cNV=corr(NV); cZ=corr(Z)
        s_arr,h_arr,v_arr,o_arr=profile_from_corr(a,cNH,cNV,cZ)
        # best by s, and best by s+t*0
        flat=np.argsort(s_arr.reshape(-1))[::-1]
        best_shift_idx=int(flat[0])
        shift=tuple(int(x) for x in np.unravel_index(best_shift_idx,shape))
        # also best h+v? record top 5 shifts by s
        top=[]
        for fi in flat[:5]:
            sh=tuple(int(x) for x in np.unravel_index(int(fi),shape))
            top.append(dict(shift=list(sh),s=int(s_arr.reshape(-1)[fi]),o=int(o_arr.reshape(-1)[fi]),
                            h=int(h_arr.reshape(-1)[fi]),v=int(v_arr.reshape(-1)[fi])))
        profile=[a,len(sel),int(s_arr.reshape(-1)[best_shift_idx]),int(o_arr.reshape(-1)[best_shift_idx]),
                 int(h_arr.reshape(-1)[best_shift_idx]),int(v_arr.reshape(-1)[best_shift_idx])]
        method="exhaustive_FFT_all_7^d_translations"; nsamp=int(np.prod(shape))
        extra={"n_shifts":int(np.prod(shape)),"shifts_with_z0":int((cZ==0).sum()),
               "z_fraction":round(zfrac,6),"top5_by_s":top}
        del cNH,cNV,cZ,s_arr,h_arr,v_arr,o_arr
    else:
        flatNH=NH.reshape(-1); flatNV=NV.reshape(-1); flatZ=Z.reshape(-1)
        strides=np.array([7**(d-1-k) for k in range(d)],dtype=np.int64)
        rng=random.Random(20261221+ d)
        shifts=[tuple([0]*d)]+[tuple(1 if j==k else 0 for k in range(d)) for j in range(d)]
        for _ in range(1000): shifts.append(tuple(rng.randrange(7) for _ in range(d)))
        best=None; top=[]
        for sh in shifts:
            sc=(arr.astype(np.int64)+np.array(sh,dtype=np.int64))%7
            fidx=(sc*strides).sum(axis=1)
            cn=int(flatNH[fidx].sum()); cv=int(flatNV[fidx].sum()); cz=int(flatZ[fidx].sum())
            s=a-cz; h=cn-cz; v=cv-cz; o=s-h-v
            if min(s,h,v,o)<0: raise RuntimeError((name,sh,s,h,v,o))
            if best is None or s>best[0]: best=(s,o,h,v,sh)
            top.append((s,sh))
        s,o,h,v,sh=best
        profile=[a,len(sel),s,o,h,v]
        method="sampled_1000_random_plus_basis_translations"; nsamp=len(shifts)
        extra={"n_shifts_sampled":len(shifts),"z_fraction":round(zfrac,6),"best_shift":list(sh)}
    allres[name]=dict(d=d,M=a,t_selected=len(sel),tmax_bound=rec["tmax_transversal"],
                      tmax_status=rec["tmax_milp_status"],n_private=rec["private_count"],
                      n_centers=rec["n_centers"],profile=profile,PH_independent=True,PV_independent=True,
                      method=method,z_fraction=round(zfrac,6),seconds=round(time.time()-t0,1),extra=extra)
    print(name,"profile",profile,"t_selected",len(sel),"Zfrac",round(zfrac,4),"sec",round(time.time()-t0,1),flush=True)
    with open(W+"/gadget_profiles_full_t.json","w") as f: json.dump(allres,f,indent=1)
print("DONE",flush=True)
