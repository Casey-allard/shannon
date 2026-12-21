#!/usr/bin/env python3
"""Lead probe: evaluate the VALID optional V_Q Gram localizer block
K_V = [[L_{H^2}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q^2}]]  (V_Q = sum_i B_i(Q0))
at the SCS candidate, to see whether the K-lift missed a cutting valid constraint."""
import sys, json
from pathlib import Path
import numpy as np
ROOT=Path(".").resolve()
PRIOR=ROOT/"research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
R1=PRIOR/"runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"
sys.path.insert(0,str(R1))
import clique_localizers as CL
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
m=11; N=49
orb=CL.build_orbits(m); layout=CL.build_layout(m,orb); funcs=CL.build_old_functionals(m,layout,orb)
n=layout["npar"]; nold=layout["nold"]; offX,offE,offT=layout["offset_X"],layout["offset_E"],layout["offset_T"]
# reconstruct x_full from reduced SCS x (exact linear T)
rm=np.load(OUT/"reduction_map.npz")
T=np.zeros((int(rm["T_shape"][0])),dtype=float)
import scipy.sparse as sp
T=sp.csc_matrix((rm["T_data"],rm["T_indices"],rm["T_indptr"]),shape=tuple(rm["T_shape"]))
xr=np.load(OUT/"scs_probe_x.npz")["x"]; x=np.asarray(T@xr).ravel()
xold=x[:nold]
M=orb["M"]; msg=orb["msg"]; vert=orb["vert"]; vpair=orb["vpair"]; orbTE=orb["orbTE"]; nte=orb["nte"]
def evals(fam,vals_old=None):
    # fam E_param or T_param -> real/complex per orbit
    parammap=layout[fam]; xoff=offE if fam=="E_param" else offT
    ev=np.zeros(nte,dtype=complex)
    # use orbit->param mapping: layout[E_param][o] list of (pidx,coef)
    for o,plist in parammap.items():
        v=0j
        for pidx,coef in plist: v+=coef*x[pidx]
        ev[o]=v
    return ev
et=evals("T_param"); ee=evals("E_param")
# count formula for V_Q sums
ms=msg[:,None]*np.ones((1,M),dtype=int); mt=np.ones((M,1),dtype=int)*msg[None,:]
vp=vpair[np.ix_(vert,vert)]
same=ms==mt
# orbit index helper: cat*325+vp
cat0=0*325+vp; cat1=1*325+vp; cat2=2*325+vp; cat3=3*325+vp; cat4=4*325+vp
t_rel=np.where(same, et[cat0]+(m-1)*et[cat3], et[cat1]+et[cat2]+(m-2)*et[cat4])
e_rel=np.where(same, ee[cat0]+(m-1)*ee[cat3], ee[cat1]+ee[cat2]+(m-2)*ee[cat4])
print("t_rel herm err", np.max(np.abs(t_rel-t_rel.conj().T)), "e_rel herm err", np.max(np.abs(e_rel-e_rel.conj().T)))
# X matrix
nX=layout["nX"]; xX=x[offX:offX+nX]; Xmat=xX[orb["orbX"]]
cH2=complex(funcs["cH2"]@xold); cHA=complex(funcs["cHA"]@xold); cA2=complex(funcs["cA2"]@xold); cH2A=funcs["cH2A"]@xold
cAA1=funcs["cAA1_site"]@xold; cHA1=funcs["cHA1_site"]@xold; cAH1=funcs["cAH1_site"]@xold
# VQ old pieces
cHA1_rel=funcs["cHA1_rel"]; cAH1_rel=funcs["cAH1_rel"]; cAA1_rel=funcs["cAA1_rel"]
cHA1_v=((cHA1_rel[0]+(m-1)*cHA1_rel[1])@xold)[vert]  # per site
cAH1_v=((cAH1_rel[0]+(m-1)*cAH1_rel[1])@xold)[vert]
cAA1_v=((cAA1_rel[0]+(m-1)*cAA1_rel[1])@xold)[vert]
cHA_v=m*cHA; cA2_v=m*cA2
D=1+m*N
def build(HB,HB1,AH1,A2,AA1,HAmat,A2mat):
    HH=np.empty((D,D),dtype=complex); HA=np.empty((D,D),dtype=complex); AA=np.empty((D,D),dtype=complex)
    HH[0,0]=cH2; HH[0,1:]=cH2A; HH[1:,0]=np.conj(cH2A); HH[1:,1:]=Xmat
    HA[0,0]=HB; HA[0,1:]=HB1; HA[1:,0]=AH1; HA[1:,1:]=HAmat
    AA[0,0]=A2; AA[0,1:]=AA1; AA[1:,0]=np.conj(AA1); AA[1:,1:]=A2mat
    K=np.block([[HH,HA],[HA.conj().T,AA]])
    return K,HH,HA,AA
# K_0 (check reproduces -5.3e-5)
K0,_,_,_=build(cHA,cHA1,cAH1,cA2,cAA1,et[orbTE],ee[orbTE])
# K_V
KV,HHv,HAv,AAv=build(cHA_v,cHA1_v,cAH1_v,cA2_v,cAA1_v,t_rel,e_rel)
for name,K in [("K_0",K0),("K_V",KV)]:
    K=0.5*(K+K.conj().T)
    ev=np.linalg.eigvalsh(K)
    print(name,"shape",K.shape,"min eig",ev[0],"max",ev[-1],"n neg<-1e-6",int(np.sum(ev<-1e-6)))
# Hermiticity checks
print("KV herm err",np.max(np.abs(KV-KV.conj().T)),"HAv-relation", np.max(np.abs(HAv[:1,:])))
# find min eig vector and which part dominates
res={"p":float(x[0]),"K0_min_eig":float(np.linalg.eigvalsh(0.5*(K0+K0.conj().T))[0]),
     "KV_min_eig":float(np.linalg.eigvalsh(0.5*(KV+KV.conj().T))[0]),
     "note":"valid optional V_Q Gram localizer evaluated at SCS candidate; diagnostic only"}
(OUT/"vq_block_probe.json").write_text(json.dumps(res,indent=1))
print(res)
