#!/usr/bin/env python3
"""q vectors for n63 (zero coset and extended low coset tD=+-t*, tA=tC=0),
fixed point of H63, effective rate gamma63, ideal rate, comparison to gamma21."""
import json, time
from fractions import Fraction
import numpy as np
import lib99 as P
OUT=P.OUT
t0=time.time()
R21=P.R21_array(); t21=P.L.TSTAR["n21"]
tab7=np.array([float(R21[P.code_of_vec((c*t21)%7)]) for c in range(7)])
R0=float(R21[0]); delta21=float(tab7[0]-tab7[1])
mu10=np.load(OUT/"mu10_n21.npy"); mu13=np.load(OUT/"mu13_n21.npy")
span=[P.code_of_vec((c*t21)%7) for c in range(7)]
# q21 at seven scalar cosets
E=P.L.L.N21CosetEngine()
U=P.U
q210=[]
Zvals=[]
sizes=[]
for q in range(7):
    rows,wt=E.coset(span[q])
    w=U**wt.astype(np.float64)
    Z=float(w.sum()); Zvals.append(Z); sizes.append(len(rows))
    qv=(w@(rows!=0).astype(np.float64))/Z
    q210.append(qv)
q21=np.asarray(q210)
print("coset sizes",sizes,"Z spread",max(Zvals)-min(Zvals),flush=True)
print("q21 rows:",flush=True)
for q in range(7): print(q, [round(float(x),10) for x in q21[q]],flush=True)
# helper for mixtures
def mix_mu10(murow, qarr):
    # sum_c mu10(c)*qarr(c mod7) ; murow has entries c=0..6
    return murow@qarr
# zero coset:
def q63_at(sA,sC,d,mu10row,nu):
    y=q21[0] if d is None else None
# We index directly using coset code d (for tD), sA,sC in 0..6
def build(sA,sC,d):
    mu=mu10[d]
    # q for y block = q21 at tD=d (could be non-scalar); for d in scalar we have; else not needed here
    qy=q21_scalar(d)
    qx=np.zeros(21)
    for c in range(7):
        qx+=mu[c]*q21[(sC+c)%7]
    nu=np.zeros(7)
    for c in range(7):
        nu+=mu[c]*mu13[span[(sC+c)%7]]
    qlast=np.zeros(21)
    for v in range(7):
        qlast+=nu[v]*q21[(sA+v)%7]
    return np.concatenate([qy,qx,qlast]),nu
def q21_scalar(d):
    # find if d equals span[q]
    for q in range(7):
        if span[q]==d: return q21[q]
    raise ValueError(("non-scalar d",d))
# zero coset d=0,sA=0,sC=0
q63_0,nu0=build(0,0,0)
q63_star,nustar=build(0,0,span[1])  # d=+t*
# also d=-t*
q63_starm,nustarm=build(0,0,span[6])
print("max diff q63_star vs starm",float(np.abs(q63_star-q63_starm).max()),flush=True)

def Hval(p,q0,qu):
    return float(np.max((1-p)*q0+p*qu))
def fixed_point(q0,qu):
    lo,hi=0.0,1.0
    for _ in range(200):
        mid=0.5*(lo+hi)
        if max(mid,Hval(mid,q0,qu))<=mid: hi=mid
        else: lo=mid
    p=hi
    v=(1-p)*q0+p*qu
    k=int(np.argmax(v))
    return p,v,k
ps63,vstar,kstar=fixed_point(q63_0,q63_star)
ps21_known=0.526047541800843515323827385989659804076866996857
R63_0=2.8400864301790016; R63min=2.8394910939190776; delta63=R63_0-R63min
gamma63=(R63_0-delta63*ps63)/63.0
gamma21=0.045075458809145327895062104727267680710067109733613
print("p*63",repr(ps63),"diff from p*21",ps63-ps21_known,flush=True)
print("gamma63",repr(gamma63),"minus gamma21",gamma63-gamma21,flush=True)
print("ideal R63min/63",R63min/63.0,"ideal bound2.839206963/63",2.839206963085572/63.0,flush=True)
print("argmax k at p*63",kstar,"vstar max",vstar[kstar],"q0[k]",q63_0[kstar],"qu[k]",q63_star[kstar],flush=True)
# per-block max at fixed point
for name,sl in (("y",slice(0,21)),("x",slice(21,42)),("last",slice(42,63))):
    print(name,"max q0",float(q63_0[sl].max()),"arg",21*0+int(np.argmax(q63_0[sl]))+sl.start,"max qu",float(q63_star[sl].max()),"arg",int(np.argmax(q63_star[sl]))+sl.start,flush=True)
# H63(p) at p*21: if H(p*)>p* then n63 outer A raises effective p beyond p*!
H_at_ps21=Hval(ps21_known,q63_0,q63_star)
k_at_ps21=int(np.argmax((1-ps21_known)*q63_0+ps21_known*q63_star))
print("H63(p*21)",H_at_ps21,"minus p*",H_at_ps21-ps21_known,"argmax k",k_at_ps21,flush=True)
# q vectors save
rec=dict(q21=q21.tolist(),sizes=sizes,Zvals=Zvals,
         q63_zero=q63_0.tolist(),q63_low=q63_star.tolist(),q63_low_minus=q63_starm.tolist(),
         nu_zero=nu0.tolist(),nu_low=nustar.tolist(),
         pstar63=ps63,pstar21=ps21_known,pstar63_minus_pstar21=ps63-ps21_known,
         H63_at_pstar21=H_at_ps21,k_at_pstar21=k_at_ps21,
         H63_at_pstar21_minus=H_at_ps21-ps21_known,
         gamma63=gamma63,gamma21=gamma21,gamma63_minus_gamma21=gamma63-gamma21,
         R63_zero=R63_0,R63_min=R63min,delta63=delta63,
         ideal_Rmin_over_63=R63min/63.0,
         ideal_sum_bound_over_63=2.839206963085572/63.0,
         argmax_k=kstar,vstar_max=float(vstar[kstar]),elapsed=round(time.time()-t0,2))
(OUT/"03_q_and_rate.json").write_text(json.dumps(rec,indent=1))
print("elapsed",rec["elapsed"],flush=True)
