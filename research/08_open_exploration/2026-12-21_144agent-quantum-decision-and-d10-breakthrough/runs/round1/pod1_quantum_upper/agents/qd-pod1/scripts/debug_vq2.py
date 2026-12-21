import sys, json, numpy as np, scipy.sparse as sp
from pathlib import Path
ROOT=Path(".").resolve(); PRIOR=ROOT/"research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
R1=PRIOR/"runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"; sys.path.insert(0,str(R1))
import clique_localizers as CL
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
m=11; N=49; M=m*N
orb=CL.build_orbits(m); layout=CL.build_layout(m,orb); funcs=CL.build_old_functionals(m,layout,orb); groups=CL.build_group_bases(m)
blocks=CL.build_reduced_blocks(m,layout,orb,funcs,groups)["blocks"]; byname={b["name"]:b for b in blocks}
rm=np.load(OUT/"reduction_map.npz"); T=sp.csc_matrix((rm["T_data"],rm["T_indices"],rm["T_indptr"]),shape=tuple(rm["T_shape"]))
x=np.asarray(T@np.load(OUT/"scs_probe_x.npz")["x"]).ravel()
n=layout["npar"]; nold=layout["nold"]; offX,offE,offT=layout["offset_X"],layout["offset_E"],layout["offset_T"]; nX,nE,nT=layout["nX"],layout["nE_real"],layout["nT_real"]; xold=x[:nold]
et=np.zeros(orb["nte"],complex); ee=np.zeros(orb["nte"],complex)
for o,pl in layout["T_param"].items():
    for p,c in pl: et[o]+=c*x[p]
for o,pl in layout["E_param"].items():
    for p,c in pl: ee[o]+=c*x[p]
vpair=orb["vpair"]; vert=orb["vert"]; msg=orb["msg"]
ms=msg[:,None]*np.ones((1,M),int); mt=np.ones((M,1),int)*msg[None,:]; same=ms==mt; vp=vpair[np.ix_(vert,vert)]
t_rel=np.where(same, et[0*325+vp]+(m-1)*et[3*325+vp], et[1*325+vp]+et[2*325+vp]+(m-2)*et[4*325+vp])
e_rel=np.where(same, ee[0*325+vp]+(m-1)*ee[3*325+vp], ee[1*325+vp]+ee[2*325+vp]+(m-2)*ee[4*325+vp])
D=1+M
cH2=complex(funcs["cH2"]@xold); cHA=complex(funcs["cHA"]@xold); cA2=complex(funcs["cA2"]@xold); cH2A=funcs["cH2A"]@xold
Xmat=x[offX:offX+nX][orb["orbX"]]
cHA1_rel=funcs["cHA1_rel"]; cAH1_rel=funcs["cAH1_rel"]; cAA1_rel=funcs["cAA1_rel"]
cHA1Vp=((cHA1_rel[0]+(m-1)*cHA1_rel[1]))[vert]; cAH1Vp=((cAH1_rel[0]+(m-1)*cAH1_rel[1]))[vert]; cAA1Vp=((cAA1_rel[0]+(m-1)*cAA1_rel[1]))[vert]
cHA1V=cHA1Vp@xold; cAH1V=cAH1Vp@xold; cAA1V=cAA1Vp@xold
HH=np.zeros((D,D),complex); HA=np.zeros((D,D),complex); AA=np.zeros((D,D),complex)
HH[0,0]=cH2; HH[0,1:]=cH2A; HH[1:,0]=np.conj(cH2A); HH[1:,1:]=Xmat
HA[0,0]=m*cHA; HA[0,1:]=cHA1V; HA[1:,0]=cAH1V; HA[1:,1:]=t_rel
AA[0,0]=m*cA2; AA[0,1:]=cAA1V; AA[1:,0]=np.conj(cAA1V); AA[1:,1:]=e_rel
for gname in ("A1_triv","A2_triv","B2_triv"):
    g=[gg for gg in groups if gg["name"]+"_"+gg["sector"]==gname][0]; Q=g["Q"]; b=g["b"]
    q0=Q[0]; Qs=Q[1:]
    projHH=Q.conj().T@HH@Q; projHA=Q.conj().T@HA@Q; projAA=Q.conj().T@AA@Q
    blk=byname[gname]
    Hred=blk["HH_coef"]@np.concatenate([x[:nold],x[offX:offX+nX]]); Ared=blk["AA_coef"]@np.concatenate([x[:nold],x[offE:offE+nE]])
    # manual HA formula from build_vq_blocks
    b_=b
    HAman=np.zeros((b_,b_),complex)
    HAman+=np.einsum('a,b,p->abp',np.conj(q0),q0,m*funcs["cHA"])@xold
    HAman+=np.einsum('a,sb,sp->abp',np.conj(q0),Qs,cHA1Vp)@xold
    HAman+=np.einsum('sa,b,sp->abp',np.conj(Qs),q0,cAH1Vp)@xold
    # T part via direct T_V projection just check projHA minus old-part predicted
    print(gname,"HH diff",np.max(np.abs(projHH-Hred)),"AA diff",np.max(np.abs(projAA-Ared)),"manual-old-HA diff",np.max(np.abs(projHA-HAman)))
    print("  projHA norm",np.max(np.abs(projHA)),"projAA norm",np.max(np.abs(projAA)),"projHH norm",np.max(np.abs(projHH)))
# check whether prior HH_coef matches direct projection for K0 HH (should)
