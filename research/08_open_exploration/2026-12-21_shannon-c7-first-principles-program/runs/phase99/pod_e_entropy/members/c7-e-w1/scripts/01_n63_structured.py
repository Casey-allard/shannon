#!/usr/bin/env python3
"""Exact structured coset minimization for n63new = F2 outer A=n21, B=n42new (inner F2 j=10), coordinate j=13.

Syndrome convention: K_new v^T = t (y=B block first, x=A block last).
n42: y in F7^21 (first n21 block), x in F7^21 (last n21 block)
  K42 = [[U42, K21],[K21,0]], U42[:,10]=-t*, so
  R42(tC,tD)=R21(tD)+sum_c mu10_{tD}(c) R21(tC+c t*).
n63: y = n42 block (len42), x = n21 block (len21), U63[:,13]=-t*
  R63(tA,tC,tD)=R21(tD)+sum_c mu10_{tD}(c) R21(tC+c t*)
                         +sum_v mu13_{tD}(v) R21(tA+v t*).
Only optimal tA,tC in span(t*) matter because R21(s+c t*)>=R0 outside span and
value at s=0 is <=R0.
"""
import json, time
from pathlib import Path
import numpy as np
import lib99 as P
OUT=P.OUT
t0=time.time()
R21=P.R21_array(); t21=P.L.TSTAR["n21"]
tab7=np.array([float(R21[P.code_of_vec((c*t21)%7)]) for c in range(7)])
R0=float(R21[0]); delta21=float(tab7[0]-tab7[1])
# symmetry check R21(t)=R21(-t) on a deterministic sample
rng=np.random.default_rng(990001)
N=len(R21)
pw=7**np.arange(7)
digs=P.digits_all(N,7)
# vectorized encode(-v) mod7
neg=((7-digs)%7)@pw
chk=rng.choice(N,size=20000,replace=False)
maxasym=float(np.abs(R21[chk]-R21[neg[chk]]).max())
print("R21 size",N,"R0",R0,"delta21",delta21,"tab7",tab7,"max|R(t)-R(-t)| sample",maxasym,flush=True)
# compute mu10, mu13
def one(j):
    a=np.zeros(21,dtype=np.int64); a[j]=1
    mu=P.mu_fft(P.L.L.K21_NP,a)
    return mu
mu10=one(10); mu13=one(13)
np.save(OUT/"mu10_n21.npy",mu10.astype(np.float64)); np.save(OUT/"mu13_n21.npy",mu13.astype(np.float64))
print("mu10 sum err",float(np.abs(mu10.sum(axis=1)-1).max()),"mu13 sum err",float(np.abs(mu13.sum(axis=1)-1).max()),flush=True)
# index arithmetic careful: digits_all uses little-endian: digit i = (index//7^i)%7 => index = sum dig_i 7^i, matching encode_mod7? verify
print("encode check",P.enc(np.array([0,0,3,0,0,6,0]))==int(digs[P.enc(np.array([0,0,3,0,0,6,0]))]@pw),flush=True)
mu10=np.asarray(mu10,dtype=np.float64); mu13=np.asarray(mu13,dtype=np.float64)
# build convolution tables: for each tD row, for each target shift c0, sum_c mu[c]*tab7[(c0+c)%7]
# cmat[c0,c]=tab7[(c0+c)%7]
cmat=np.array([[tab7[(c0+c)%7] for c in range(7)] for c0 in range(7)],dtype=np.float64)
A=mu10@cmat.T   # (N,7) for tC=c1 t*
B=mu13@cmat.T   # (N,7) for tA=c0 t*
mA=A.min(axis=1); iA=A.argmin(axis=1)
mB=B.min(axis=1); iB=B.argmin(axis=1)
tot42=R21+mA                 # min over tC for R42(tC,tD)
tot63=R21+mA+mB              # min over tA,tC for R63
# zero values
R42_00=float(R21[0]+A[0,0])
R63_000=float(R21[0]+A[0,0]+B[0,0])
ord63=np.argsort(tot63)
order42=np.argsort(tot42)
R63min=float(tot63[ord63[0]]); R42min=float(tot42[order42[0]])
# inspect ties near min
ties63=[]
for i in ord63[:100]:
    if tot63[i] <= R63min+1e-12:
        ties63.append(dict(tD=int(i),vec=P.dec(i),R21=float(R21[i]),
                           minA=float(mA[i]),c1=int(iA[i]),minB=float(mB[i]),c0=int(iB[i]),tot=float(tot63[i])))
ties42=[]
for i in order42[:100]:
    if tot42[i] <= R42min+1e-12:
        ties42.append(dict(tD=int(i),vec=P.dec(i),R21=float(R21[i]),
                           minA=float(mA[i]),c1=int(iA[i]),tot=float(tot42[i])))
print("R42_00",R42_00,"R63_000",R63_000,flush=True)
print("R42min",R42min,"vec",P.dec(order42[0]),"c1",int(iA[order42[0]]),flush=True)
print("R63min",R63min,"vec",P.dec(ord63[0]),"c1",int(iA[ord63[0]]),"c0",int(iB[ord63[0]]),flush=True)
print("delta42",R42_00-R42min,"delta63",R63_000-R63min,flush=True)
print("ties63 <=100:",len(ties63),"ties42:",len(ties42),flush=True)
for r in ties63[:20]: print(" tie63",r,flush=True)
for r in ties42[:10]: print(" tie42",r,flush=True)
# top 25 distinct
top63=[dict(tD=int(i),vec=P.dec(i),R21=float(R21[i]),minA=float(mA[i]),c1=int(iA[i]),minB=float(mB[i]),c0=int(iB[i]),tot=float(tot63[i])) for i in ord63[:30]]
# Check line values: for minimizer tD, full 7x7 value table R21+ A[c1]+B[c0]
dstar=int(ord63[0])
line=[[float(R21[dstar]+A[dstar,c1]+B[dstar,c0]) for c0 in range(7)] for c1 in range(7)]
# also verify R63 at (0,0,0) decomposed
# scalar table values for zero: mu10 rows
rec=dict(R21_0=R0,delta21=delta21,tab7=tab7.tolist(),max_R_asym_sample=maxasym,
         mu10_row0=mu10[0].tolist(),mu13_row0=mu13[0].tolist(),
         R42_00=R42_00,R42_min=R42min,delta42=R42_00-R42min,
         R42_argmin_tD=int(order42[0]),R42_argmin_vec=P.dec(order42[0]),
         R42_argmin_c1=int(iA[order42[0]]),
         R63_000=R63_000,R63_min=R63min,delta63=R63_000-R63min,
         R63_argmin_tD=dstar,R63_argmin_vec=P.dec(dstar).tolist(),
         R63_argmin_c1=int(iA[dstar]),R63_argmin_c0=int(iB[dstar]),
         R63_argmin_tA=((int(iB[dstar])*t21)%7).tolist(),R63_argmin_tC=((int(iA[dstar])*t21)%7).tolist(),
         ties63=ties63,ties42=ties42,top63=top63,line63_at_dstar=line,
         closure_R63_float=2.8400864301790016,
         R63_zero_minus_closure=float(R63_000-2.8400864301790016),
         elapsed=round(time.time()-t0,2))
(OUT/"01_n63_structured.json").write_text(json.dumps(rec,indent=1))
print("closure diff",rec["R63_zero_minus_closure"],"elapsed",rec["elapsed"],flush=True)
