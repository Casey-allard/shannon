import sys, numpy as np, scipy.sparse as sp
from pathlib import Path
ROOT=Path(".").resolve(); PRIOR=ROOT/"research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
R1=PRIOR/"runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"; sys.path.insert(0,str(R1))
import clique_localizers as CL
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
m=11; N=49; M=m*N
orb=CL.build_orbits(m); layout=CL.build_layout(m,orb); funcs=CL.build_old_functionals(m,layout,orb); groups=CL.build_group_bases(m)
rm=np.load(OUT/"reduction_map.npz"); T=sp.csc_matrix((rm["T_data"],rm["T_indices"],rm["T_indptr"]),shape=tuple(rm["T_shape"]))
x=np.asarray(T@np.load(OUT/"scs_probe_x.npz")["x"]).ravel()
n=layout["npar"]; nold=layout["nold"]; xold=x[:nold]
g=groups[0]; Q=g["Q"]; b=g["b"]; q0=Q[0]; Qs=Q[1:]
cHA1_rel=funcs["cHA1_rel"]; cAH1_rel=funcs["cAH1_rel"]; cAA1_rel=funcs["cAA1_rel"]
cHA1Vp=((cHA1_rel[0]+(m-1)*cHA1_rel[1]))[orb["vert"]]; cAH1Vp=((cAH1_rel[0]+(m-1)*cAH1_rel[1]))[orb["vert"]]; cAA1Vp=((cAA1_rel[0]+(m-1)*cAA1_rel[1]))[orb["vert"]]
D=1+M
def manual(old_only=True):
    HA=np.zeros((b,b),complex); AA=np.zeros((b,b),complex)
    HA+=np.einsum('a,b,p->abp',np.conj(q0),q0,m*funcs["cHA"])@xold
    HA+=np.einsum('a,sb,sp->abp',np.conj(q0),Qs,cHA1Vp)@xold
    HA+=np.einsum('sa,b,sp->abp',np.conj(Qs),q0,cAH1Vp)@xold
    AA+=np.einsum('a,b,p->abp',np.conj(q0),q0,m*funcs["cA2"])@xold
    AA+=np.einsum('a,tp,tb->abp',np.conj(q0),cAA1Vp,Qs)@xold
    AA+=np.einsum('sa,sp,b->abp',np.conj(Qs),np.conj(cAA1Vp),q0)@xold
    return HA,AA
HAm,AAm=manual()
# direct using only old part (so use full operator formulas with X/T/E moments=0)
cH2=complex(funcs["cH2"]@xold); cH2A=funcs["cH2A"]@xold
cHA=complex(funcs["cHA"]@xold); cA2=complex(funcs["cA2"]@xold)
cHA1V=cHA1Vp@xold; cAH1V=cAH1Vp@xold; cAA1V=cAA1Vp@xold
HH=np.zeros((D,D),complex); HA=np.zeros((D,D),complex); AA=np.zeros((D,D),complex)
HH[0,0]=cH2; HH[0,1:]=cH2A; HH[1:,0]=np.conj(cH2A)
HA[0,0]=m*cHA; HA[0,1:]=cHA1V; HA[1:,0]=cAH1V
AA[0,0]=m*cA2; AA[0,1:]=cAA1V; AA[1:,0]=np.conj(cAA1V)
pHA=Q.conj().T@HA@Q; pAA=Q.conj().T@AA@Q
print("old-only HA diff",np.max(np.abs(pHA-HAm)),"norm",np.max(np.abs(pHA)),"AA diff",np.max(np.abs(pAA-AAm)),"normAA",np.max(np.abs(pAA)))
# now check K_0 old part matches prior block's old columns
blk=[bb for bb in CL.build_reduced_blocks(m,layout,orb,funcs,groups)["blocks"] if bb["name"]=="A1_triv"][0]
HA0=np.zeros((D,D),complex); AA0=np.zeros((D,D),complex)
cHA1=funcs["cHA1_site"]@xold; cAH1=funcs["cAH1_site"]@xold; cAA1=funcs["cAA1_site"]@xold
HA0[0,0]=cHA; HA0[0,1:]=cHA1; HA0[1:,0]=cAH1
AA0[0,0]=cA2; AA0[0,1:]=cAA1; AA0[1:,0]=np.conj(cAA1)
print("K0 HA old diff vs prior",np.max(np.abs(Q.conj().T@HA0@Q - blk["HA_coef"][:,:,:nold]@xold)))
print("K0 AA old diff vs prior",np.max(np.abs(Q.conj().T@AA0@Q - blk["AA_coef"][:,:,:nold]@xold)))
