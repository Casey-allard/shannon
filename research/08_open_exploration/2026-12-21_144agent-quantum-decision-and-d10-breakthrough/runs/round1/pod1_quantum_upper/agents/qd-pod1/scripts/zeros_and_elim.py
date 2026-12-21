#!/usr/bin/env python3
"""Lead: recompute the full 552 structurally-zero variable columns (from prior w06 orbit data),
eliminate them plus the 27 equality pivots, build reduced cleaned SDP data."""
import json, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

ROOT = Path(".").resolve()
PRIOR = ROOT/"research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
R1 = PRIOR/"runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"
R2 = PRIOR/"runs/round2/pod4_upper_round2/agents/lq-p4u-w01/outputs"
HERE = Path(__file__).resolve().parents[1]
OUT = HERE/"outputs"; OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(R1))
import clique_localizers as w06

t0=time.time()
m=11
orb = w06.build_orbits(m)
layout = w06.build_layout(m, orb)
n=layout["npar"]; nold=layout["nold"]
offX,offE,offT=layout["offset_X"],layout["offset_E"],layout["offset_T"]
print("layout", n,nold,offX,offE,offT, "t",time.time()-t0, flush=True)
vertices = w06.VERTICES; msg=orb["msg"]; vert=orb["vert"]; nte=orb["nte"]; rep_s,rep_t=orb["rep_s"],orb["rep_t"]
def conf(u,v):
    dx=abs(vertices[u][0]-vertices[v][0]); dx=min(dx,7-dx)
    dy=abs(vertices[u][1]-vertices[v][1]); dy=min(dy,7-dy)
    return max(dx,dy)<=1
xzero=[o for o,(sm,a,b) in enumerate(orb["orbX_key"]) if sm==0 and b<=1]
xzero_cols=[offX+o for o in xzero]
ez=orb["e_zero"]; e_extra=[o for o in range(nte) if (msg[rep_s[o]]!=msg[rep_t[o]]) and conf(vert[rep_s[o]],vert[rep_t[o]]) and not bool(ez[o])]
tz=orb["t_zero"]; t_extra=[o for o in range(nte) if (msg[rep_s[o]]!=msg[rep_t[o]]) and conf(vert[rep_s[o]],vert[rep_t[o]]) and not bool(tz[o])]
E_param=layout["E_param"]; T_param=layout["T_param"]
e_cols=sorted({v for o in e_extra for (v,coef) in E_param[o]})
t_cols=sorted({v for o in t_extra for (v,coef) in T_param[o]})
print("xzero",len(xzero_cols),xzero_cols,"e",len(e_extra),len(e_cols),"t",len(t_extra),len(t_cols),flush=True)
zero_cols=sorted(set(xzero_cols)|set(e_cols)|set(t_cols))
print("total zero cols",len(zero_cols),flush=True)
assert len(zero_cols)==552, len(zero_cols)

# load pivot data from prior w01
pz=np.load(R2/"K_m11_nullspace_basis.npz")
piv=list(map(int,pz["pivot_cols"])); rank=int(pz["rank"]); rn=pz["rref_num"]; rd=pz["rref_den"]
assert rank==27 and len(piv)==27 and rn.shape[1]==392
zero_set=set(zero_cols); piv_set=set(piv)
assert not (zero_set & piv_set)
free_all=[c for c in range(n) if c not in zero_set and c not in piv_set]
print("remaining free vars",len(free_all),"=",n,"-",len(zero_cols),"-",len(piv),flush=True)
col_to_red={c:i for i,c in enumerate(free_all)}
# T (n x nred): free cols identity, pivot cols = -RREF over free old cols, zero cols 0
rows=[]; cols=[]; vals=[]
for c,i in col_to_red.items():
    rows.append(c); cols.append(i); vals.append(1.0)
piv_pos={c:i for i,c in enumerate(piv)}
# RREF row order corresponds to piv order? w01's piv from frac_rref order; rref_num rows 27 correspond to those pivots.
for r,cp in enumerate(piv):
    for j in range(392):
        if j==cp: continue
        num=int(rn[r,j]); den=int(rd[r,j])
        if num!=0:
            x=-num/den
            assert j not in zero_set, (r,j)
            if j in col_to_red:
                rows.append(cp); cols.append(col_to_red[j]); vals.append(x)
            else:
                raise AssertionError("pivot depends on another pivot?")
T=sp.csc_matrix((np.array(vals,dtype=float),(np.array(rows),np.array(cols))),shape=(n,len(free_all)))
print("T nnz",T.nnz,flush=True)

Aord=sp.load_npz(OUT/"Aord_clean.npz").tocsc()
bord=np.load(OUT/"bord.npy"); q=np.load(OUT/"q.npy")
t1=time.time()
Ared=(Aord@T).tocsc(); Ared.eliminate_zeros()
qred=np.asarray(T.T@q).ravel()
print("Ared",Ared.shape,"nnz",Ared.nnz,"t",time.time()-t1,flush=True)
psd_end=19496; neq=53; nineq=44
sp.save_npz(OUT/"Ared.npz", Ared)
np.save(OUT/"bord.npy", bord); np.save(OUT/"qred.npy", qred)
np.savez_compressed(OUT/"reduction_map.npz", free_cols=np.array(free_all), pivot_cols=np.array(piv),
    zero_cols=np.array(zero_cols), T_data=T.data, T_indices=T.indices, T_indptr=T.indptr, T_shape=np.array(T.shape))
summary={
 "n":n,"n_red":len(free_all),"n_zero":len(zero_cols),"zero_breakdown":{"X":len(xzero_cols),"E":len(e_cols),"T":len(t_cols)},
 "n_pivots":len(piv),"Ared_nnz":int(Ared.nnz),"Ared_shape":list(Ared.shape),
 "X_zero_cols":xzero_cols,"E_zero_cols":e_cols,"T_zero_cols":t_cols,"pivot_cols":piv,
 "free_first20":free_all[:20],"pivot_relation":"x_piv = -RREF_free x_free from prior w01 exact RREF (pivot cols 27, old only)"}
(OUT/"reduction_summary.json").write_text(json.dumps(summary,indent=1))
print("saved; total t",time.time()-t0)
