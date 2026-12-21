#!/usr/bin/env python3
"""Lead: regenerate w14-style augmented equality rows (old 53 + 552 zeros + sum-rule SX/SE/ST/ST2),
select independent basis mod p, save sparse matrix + labels. Reuses w14's copied orbit data via import."""
import json, math, sys, time
from pathlib import Path
from collections import defaultdict
import numpy as np, scipy.sparse as sp

HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
W14=HERE.parent/"qd-p1-w14"/"scripts"
sys.path.insert(0,str(W14))
import clique_localizers as CL

m=11; N=49
orb=CL.build_orbits(m); layout=CL.build_layout(m,orb)
n=layout["npar"]; nold=layout["nold"]; offX,offE,offT=layout["offset_X"],layout["offset_E"],layout["offset_T"]
nX,nE,nT=layout["nX"],layout["nE_real"],layout["nT_real"]
msg=orb["msg"]; vert=orb["vert"]; orbX=orb["orbX"]; orbTE=orb["orbTE"]
E_param=layout["E_param"]; T_param=layout["T_param"]; t_zero=orb["t_zero"]; e_zero=orb["e_zero"]; M=orb["M"]
VERTICES=CL.VERTICES
def conf(u,v):
    dx=abs(VERTICES[u][0]-VERTICES[v][0]); dx=min(dx,7-dx)
    dy=abs(VERTICES[u][1]-VERTICES[v][1]); dy=min(dy,7-dy)
    return max(dx,dy)<=1
def canon(row):
    items=sorted((int(c),int(round(v))) for c,v in row.items() if abs(v)>1e-9)
    if not items: return ()
    g=0
    for _,v in items: g=math.gcd(g,abs(v))
    if g>1: items=[(c,v//g) for c,v in items]
    if items[0][1]<0: items=[(c,-v) for c,v in items]
    return tuple(items)
def add_rows(dst,src,scale=1):
    for c,v in src.items(): dst[c]=dst.get(c,0)+scale*v
def Xlin(b,c): return {offX+int(orbX[b,c]):1}
def Elin(b,c): return {int(v):coef for (v,coef) in E_param.get(int(orbTE[b,c]),[])}
def Tlin(b,c): return {int(v):coef for (v,coef) in T_param.get(int(orbTE[b,c]),[])}
labels=[]; rows=[]
# old
par=layout["par_old"]; E_sum,rank_sum=CL.OLD.build_sum_constraints(m,par); E_sum=[list(map(int,r)) for r in E_sum]
for i,r in enumerate(E_sum):
    labels.append(f"old_sum_{i}"); rows.append({j:int(v) for j,v in enumerate(r) if v!=0})
for d in CL.OLD.CLOSED_ORBITS:
    labels.append(f"old_closed_b_{d}"); rows.append({int(par["idx_b"][d]):1})
# zeros
xzero=[o for o,(sm,a,b) in enumerate(orb["orbX_key"]) if sm==0 and b<=1]
xzero_cols=[offX+o for o in xzero]
rep_s,rep_t=orb["rep_s"],orb["rep_t"]
e_cols=set(); t_cols=set()
for o in range(orb["nte"]):
    s,t=int(rep_s[o]),int(rep_t[o]); generic=(msg[s]!=msg[t]) and conf(vert[s],vert[t])
    if generic and not bool(e_zero[o]):
        for (v,coef) in E_param.get(o,[]): e_cols.add(int(v))
    if generic and not bool(t_zero[o]):
        for (v,coef) in T_param.get(o,[]): t_cols.add(int(v))
for c in sorted(xzero_cols): labels.append(f"zero_X_{c}"); rows.append({c:1})
for c in sorted(e_cols): labels.append(f"zero_E_{c}"); rows.append({c:1})
for c in sorted(t_cols): labels.append(f"zero_T_{c}"); rows.append({c:1})
print("old",len(E_sum)+3,"zeros",len(xzero_cols)+len(e_cols)+len(t_cols),flush=True)
# sum rules
def push(family,seen,r):
    re={c:int(round(v.real)) for c,v in r.items() if abs(v.real)>1e-9}
    im={c:int(round(v.imag)) for c,v in r.items() if abs(v.imag)>1e-9}
    for part in (re,im):
        key=canon(part)
        if key and key not in seen:
            seen.add(key); labels.append(family); rows.append(dict(key))
seen=set()
for b in range(M):
    r0={}
    for v in range(N): add_rows(r0,Xlin(b,0*N+v))
    for j in range(1,m):
        r=dict(r0)
        for v in range(N): add_rows(r,Xlin(b,j*N+v),-1)
        push("SX",seen,r)
seen=set()
for b in range(M):
    r0={}
    for v in range(N): add_rows(r0,Elin(b,0*N+v))
    for j in range(1,m):
        r=dict(r0)
        for v in range(N): add_rows(r,Elin(b,j*N+v),-1)
        push("SE",seen,r)
seen=set()
for b in range(M):
    r0={}
    for v in range(N): add_rows(r0,Tlin(b,0*N+v))
    for j in range(1,m):
        r=dict(r0)
        for v in range(N): add_rows(r,Tlin(b,j*N+v),-1)
        push("ST",seen,r)
seen=set()
for c in range(M):
    r0={}
    for u in range(N): add_rows(r0,Tlin(0*N+u,c))
    for i in range(1,m):
        r=dict(r0)
        for u in range(N): add_rows(r,Tlin(i*N+u,c),-1)
        push("ST2",seen,r)
print("total candidate rows",len(rows),flush=True)
# sparse matrix
rr=[]; cc=[]; vv=[]
for i,row in enumerate(rows):
    for c,v in row.items(): rr.append(i); cc.append(c); vv.append(v)
Aall=sp.csc_matrix((np.array(vv,dtype=np.int64),(np.array(rr),np.array(cc))),shape=(len(rows),n))
print("Aall",Aall.shape,"nnz",Aall.nnz,flush=True)
# independent row basis mod p
p=1000003
basis={}; keep=[]
for i in range(Aall.shape[0]):
    row=Aall.getrow(i).tocoo()
    r={int(c):int(v)%p for c,v in zip(row.col,row.data) if int(v)%p}
    while r:
        c=min(r); a=r[c]
        if c in basis:
            br=basis[c]
            for cc2,vv2 in br.items():
                nv=(r.get(cc2,0)-a*vv2)%p
                if nv: r[cc2]=nv
                elif cc2 in r: del r[cc2]
        else:
            inv=pow(a,p-2,p); basis[c]={cc2:(vv2*inv)%p for cc2,vv2 in r.items()}; keep.append(i); break
print("independent rows",len(keep),flush=True)
Ab=Aall[keep,:].tocsc()
lab=[labels[i] for i in keep]
sp.save_npz(OUT/"A_aug_rows.npz", Ab)
np.save(OUT/"A_aug_dense_int.npy", Ab.toarray().astype(np.int64))
(OUT/"A_aug_labels.json").write_text(json.dumps({"n_rows":len(keep),"labels":lab,"family_counts":{f:sum(1 for x in lab if x.startswith(f)) for f in ["old","zero","SX","SE","ST","ST2"]}}))
print("saved", Ab.shape, Ab.nnz)
