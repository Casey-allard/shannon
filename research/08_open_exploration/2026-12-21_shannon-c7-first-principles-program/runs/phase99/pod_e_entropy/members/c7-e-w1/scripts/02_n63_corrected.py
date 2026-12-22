#!/usr/bin/env python3
"""CORRECTED structure for the actual Phase96/97 n63new:
F2 outer A=n21, source B=n42new, coupling coordinate best_j=34 (x-block coordinate 13
of n42), NOT coordinate 13.  Phase96 receipt 06_nested_candidates.json: n=63,
A_outer=n21, B_source=n42_A21_B21_j10, best_j=34, x_block_k=13.

n42 coordinates: y (0..20, B0=n21 block), x (21..41, A0=n21 block).
For n42 coset u=(tC,tD) (tD=K21 y, tC=K21 x - y_10 t*):
 R42(tC,tD)=R21(tD)+sum_c mu10_{tD}(c) R21(tC+c t*).
For n63=F2(A=n21,B=n42,j=34):
 R63(tA,tC,tD)=R42(tC,tD)+sum_v P_{tC,tD}(x13=v) R21(tA+v t*)
with P_{tC,tD}(x13=v)=sum_c mu10_{tD}(c) mu13_{tC+c t*}(v).
Optimal tA: in span(t*) (else R21(tA+v t*)>=R0+lossmin>R0>=value at tA=0).
Optimal tC: in span(t*) (outside gives R63>=R21min+(R0+lossmin)+R21min=2.895388>R63(0)).
tD enumerated over all 7^7=823543.
"""
import json, time
import numpy as np
import lib99 as P
OUT=P.OUT
t0=time.time()
R21=P.R21_array(); t21=P.L.TSTAR["n21"]
tab7=np.array([float(R21[P.code_of_vec((c*t21)%7)]) for c in range(7)])
R0=float(R21[0]); delta21=float(tab7[0]-tab7[1])
# loss_min outside span(t*)
span=[P.code_of_vec((c*t21)%7) for c in range(7)]
mask=np.ones(len(R21),dtype=bool); mask[span]=False
lossmin=float(R21[mask].min()-R21[0]); Rmin=float(R21.min()); Rmax=float(R21.max())
mu10=np.load(OUT/"mu10_n21.npy"); mu13=np.load(OUT/"mu13_n21.npy")
assert mu10.shape==(7**7,7)
# support check: ternary coordinates
print("mu10 support max outside {0,1,6}:",[float(mu10[:,c].max()) for c in (2,3,4,5)],flush=True)
print("mu13 support max outside {0,1,6}:",[float(mu13[:,c].max()) for c in (2,3,4,5)],flush=True)
# Bscalar[q,sA]=sum_v mu13_{q t*}(v) tab7[(sA+v)%7]
Bscalar=np.zeros((7,7),dtype=np.float64)
for q in range(7):
    row=mu13[span[q]]
    for sA in range(7):
        Bscalar[q,sA]=sum(row[v]*tab7[(sA+v)%7] for v in range(7))
# cmat for A1: A1[d,sC]=sum_c mu10[d,c] tab7[(sC+c)%7]
cmat=np.array([[tab7[(sC+c)%7] for c in range(7)] for sC in range(7)],dtype=np.float64)
A1=mu10@cmat.T  # (N,7)
# G[d,sA,sC]=sum_c mu10[d,c]*Bscalar[(sC+c)%7,sA]
G=np.empty((len(R21),7,7),dtype=np.float64)
for sA in range(7):
    for sC in range(7):
        G[:,sA,sC]=mu10@np.array([Bscalar[(sC+c)%7,sA] for c in range(7)])
# minimizations
R42zero=float(R21[0]+A1[0,0])
R42min_vec=R21+A1.min(axis=1); R42min=float(R42min_vec.min())
i42=int(np.argmin(R42min_vec)); sC42=int(np.argmin(A1[i42]))
# min over sA for each d,sC
Gmin=G.min(axis=1); iA=G.argmin(axis=1)  # (N,7)
T63=np.empty((len(R21),7),dtype=np.float64)
for sC in range(7):
    T63[:,sC]=R21+A1[:,sC]+Gmin[:,sC]
flat=T63.ravel(); order=np.argsort(flat)
R63min=float(flat[order[0]]); dstar=int(order[0]//7); sCstar=int(order[0]%7); sAstar=int(iA[dstar,sCstar])
R63zero=float(R21[0]+A1[0,0]+G[0,0,0])
# closure target
closure=2.840086430179001913150929902594562010882634432405082445014439085398930739861532201201848954060943990128551669766057854793317448386584210267104208297155548712275916120096162181809465077971936504731835622293197581864204878669537742589144923319197615278315530470237422
print("R42zero",R42zero,"R42min",R42min,"vec",P.dec(i42),"sC",sC42,flush=True)
print("R63zero",repr(R63zero),"target",float(closure),"diff",R63zero-float(closure),flush=True)
print("R63min",repr(R63min),"dstar",dstar,P.dec(dstar),"sCstar",sCstar,"sAstar",sAstar,flush=True)
print("R42_inside_span_min_check: outside bound",Rmin+(R0+lossmin)+Rmin,flush=True)
# ties
ties=[]
for idx in order[:200]:
    j=int(idx); val=float(flat[j])
    if val>R63min+1e-11: break
    d=int(j//7); sC=int(j%7); sA=int(iA[d,sC])
    ties.append(dict(tD=d,vec=P.dec(d),sC=sC,sA=sA,R21=float(R21[d]),A1=float(A1[d,sC]),G=float(G[d,sA,sC]),tot=val))
print("n ties",len(ties),flush=True)
for r in ties[:20]: print(" tie",r,flush=True)
top=[]
for idx in order[:40]:
    j=int(idx); d=int(j//7); sC=int(j%7); sA=int(iA[d,sC])
    top.append(dict(tD=d,vec=P.dec(d),sC=sC,sA=sA,R21=float(R21[d]),A1=float(A1[d,sC]),G=float(G[d,sA,sC]),tot=float(flat[j])))
# For dstar, print 7x7 table over (sC,sA)
Tstar=[[float(R21[dstar]+A1[dstar,sC]+G[dstar,sA,sC]) for sA in range(7)] for sC in range(7)]
# R63 at zero-line: d=0 min over sA,sC
T0=[[float(R21[0]+A1[0,sC]+G[0,sA,sC]) for sA in range(7)] for sC in range(7)]
# separate quantities: pstar coordinate x13 at zero and at minimizer
# q vector requires q21; computed in next script. Here store probabilities of coordinate values for x13 at zero and dstar
nu0=np.zeros(7); 
for sA in range(7): pass
def nu(sA_unused,sC,d):
    out=np.zeros(7)
    for c in range(7):
        out+=mu10[d,c]*mu13[span[(sC+c)%7]]
    return out
nu_zero=nu(None,0,0); nu_star=nu(None,sCstar,dstar)
# x13 nonzero probability at zero and minimizer
px0=float(nu_zero[1]+nu_zero[6]); pxstar=float(nu_star[1]+nu_star[6])
# R63 after best tA for zero d=0,sC=0:
R63_line_zero=float(T63[0,0]); sA_best_zero=int(iA[0,0])
rec=dict(R21_0=R0,tab7=tab7.tolist(),delta21=delta21,R21_min=Rmin,loss_min_outside=lossmin,
         R42_zero=R42zero,R42_min=R42min,R42_argmin_tD=i42,R42_argmin_vec=P.dec(i42),R42_argmin_sC=sC42,
         R63_zero=R63zero,R63_zero_minus_closure_float=R63zero-float(closure),
         R63_min=R63min,delta63=R63zero-R63min,
         R63_argmin=dict(tD=dstar,vec=P.dec(dstar),sC=sCstar,sA=sAstar,
                         tC=((sCstar*t21)%7).tolist(),tA=((sAstar*t21)%7).tolist()),
         n_ties=len(ties),ties=ties,top=top,table_at_dstar=Tstar,table_zero=T0,
         Gmin_at_dstar=float(Gmin[dstar,sCstar]),sA_best_dstar=int(iA[dstar,sCstar]),
         R63_zero_with_sA_best=float(T63[0,0]),sA_best_at_zero_line=int(iA[0,0]),
         nu_zero=nu_zero.tolist(),nu_at_argmin=nu_star.tolist(),
         px13_nonzero_zero=px0,px13_nonzero_argmin=pxstar,
         Bscalar=Bscalar.tolist(),elapsed=round(time.time()-t0,2))
(OUT/"02_n63_corrected.json").write_text(json.dumps(rec,indent=1))
print("delta63",R63zero-R63min,"delta42",R42zero-R42min,"px0",px0,"pxstar",pxstar,"elapsed",rec["elapsed"],flush=True)
print("R63_zero after optimizing tA at (sC=0,d=0):",R63_line_zero,"sA_best",sA_best_zero,flush=True)
