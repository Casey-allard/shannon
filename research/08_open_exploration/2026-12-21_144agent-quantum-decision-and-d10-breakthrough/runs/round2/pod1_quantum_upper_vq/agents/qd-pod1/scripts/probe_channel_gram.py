#!/usr/bin/env python3
"""Round-2 lead probe: is the stronger VALID channel Gram localizer
  G(x) = Gram{ H w, B_0 w, ..., B_{m-1} w }  (B_i = B_i(Q0), W=span{1,A_{j,x}})
PSD at a corrected-sign SCS feasible point?  G has blocks L_H2, L_HBi, L_BiBj=delta_ij L_Bi2.
PSD <=> E_i=L_Bi2>=0 and HH - sum_i T_i^* E_i^+ T_i >=0 (+ nullspace consistency).
Valid for every protocol; implies both K_i and K_V.  Diagnostic only."""
import sys, json
from pathlib import Path
import numpy as np, scipy.sparse as sp

ROOT=Path(".").resolve()
PRIOR=ROOT/"research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
R1=PRIOR/"runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"
sys.path.insert(0,str(R1)); import clique_localizers as CL
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"; MODEL=HERE.parents[1]/"model"
m=11; N=49; M=m*N; D=1+M
orb=CL.build_orbits(m); layout=CL.build_layout(m,orb); funcs=CL.build_old_functionals(m,layout,orb)
n=layout["npar"]; nold=layout["nold"]
xfile=sys.argv[1] if len(sys.argv)>1 else None
if xfile and Path(xfile).exists():
    Z=np.load(xfile); x=np.asarray(Z["x"],dtype=float).ravel()
    if x.shape[0]==4208:
        T=sp.load_npz(MODEL/"VQ_T_4208_float.npz"); x=np.asarray(T@x).ravel()
else:
    # fallback old candidate
    x=np.asarray(sp.csc_matrix((np.load(HERE.parents[1]/"agents/qd-pod1/outputs/reduction_map.npz")["T_data"],np.load(HERE.parents[1]/"agents/qd-pod1/outputs/reduction_map.npz")["T_indices"],np.load(HERE.parents[1]/"agents/qd-pod1/outputs/reduction_map.npz")["T_indptr"]),shape=tuple(np.load(HERE.parents[1]/"agents/qd-pod1/outputs/reduction_map.npz")["T_shape"]))@np.load(HERE.parents[1]/"agents/qd-pod1/outputs/scs_probe_x.npz")["x"]).ravel()
assert x.shape[0]==n
xold=x[:nold]; offX,offE,offT=layout["offset_X"],layout["offset_E"],layout["offset_T"]; nX,nE,nT=layout["nX"],layout["nE_real"],layout["nT_real"]
et=np.zeros(orb["nte"],complex); ee=np.zeros(orb["nte"],complex)
for o,pl in layout["T_param"].items():
    for p,c in pl: et[o]+=c*x[p]
for o,pl in layout["E_param"].items():
    for p,c in pl: ee[o]+=c*x[p]
msg=orb["msg"]; vert=orb["vert"]; vpair=orb["vpair"]
vp=vpair[np.ix_(vert,vert)]
ms=msg[:,None]*np.ones((1,M),int); mt=np.ones((M,1),int)*msg[None,:]
cH2=complex(funcs["cH2"]@xold); cHA=complex(funcs["cHA"]@xold); cA2=complex(funcs["cA2"]@xold); cH2A=funcs["cH2A"]@xold
Xmat=x[offX:offX+nX][orb["orbX"]]
cHA1_rel=funcs["cHA1_rel"]; cAH1_rel=funcs["cAH1_rel"]; cAA1_rel=funcs["cAA1_rel"]
HH=np.zeros((D,D),complex); HH[0,0]=cH2; HH[0,1:]=cH2A; HH[1:,0]=np.conj(cH2A); HH[1:,1:]=Xmat
HHh=0.5*(HH+HH.conj().T)
S=np.zeros((D,D),complex); nullwarn=0.0; einfo=[]
for i in range(m):
    eq=(msg==i)
    # per-site old functionals relative to center i
    cat_s=np.where(eq,0,1)
    cHA1i=cHA1_rel[cat_s,vert]@xold; cAH1i=cAH1_rel[cat_s,vert]@xold; cAA1i=cAA1_rel[cat_s,vert]@xold
    # category masks for T_i/E_i
    msi=eq[:,None]; mti=eq[None,:]
    same=ms==mt
    T_i=np.where(same, np.where(msi, et[0*325+vp], et[3*325+vp]), np.where(msi, et[1*325+vp], np.where(mti, et[2*325+vp], et[4*325+vp])))
    E_i=np.where(same, np.where(msi, ee[0*325+vp], ee[3*325+vp]), np.where(msi, ee[1*325+vp], np.where(mti, ee[2*325+vp], ee[4*325+vp])))
    Emat=np.zeros((D,D),complex); Emat[0,0]=cA2; Emat[0,1:]=cAA1i; Emat[1:,0]=np.conj(cAA1i); Emat[1:,1:]=E_i
    Tmat=np.zeros((D,D),complex); Tmat[0,0]=cHA; Tmat[0,1:]=cHA1i; Tmat[1:,0]=cAH1i; Tmat[1:,1:]=T_i
    Emat=0.5*(Emat+Emat.conj().T)
    ev,U=np.linalg.eigh(Emat)
    einfo.append(float(ev[0]))
    tol=1e-10*max(1.0,float(ev[-1]))
    inv=np.where(ev>tol,1.0/np.where(ev>tol,ev,1.0),0.0)
    tmp=(U.conj().T@Tmat)  # rows = eigvec coords
    S+= (tmp.conj().T*(inv[:,None])) @ tmp
    # nullspace component of Tmat in Emat nullspace: (I-EE^+)T
    tnull=U[:,ev<=tol].conj().T @ Tmat
    if tnull.size: nullwarn=max(nullwarn,float(np.linalg.norm(tnull)))
Mres=HHh-S; Mres=0.5*(Mres+Mres.conj().T)
evM=np.linalg.eigvalsh(Mres)
res={"xfile":str(xfile),"p":float(x[0]),"E_min_eigs":einfo,"E_min_all":float(min(einfo)),
     "schur_min_eig":float(evM[0]),"schur_min_eigs_first6":[float(v) for v in evM[:6]],
     "nullspace_component_norm":nullwarn,
     "verdict":"channel Gram G violated (stronger valid localizer)" if (evM[0]<-1e-7 or nullwarn>1e-7) else "channel Gram appears PSD at this x"}
(OUT/"channel_gram_probe.json").write_text(json.dumps(res,indent=1))
print(json.dumps(res,indent=1))
