import sys, numpy as np, scipy.sparse as sp
from pathlib import Path
ROOT=Path(".").resolve(); PRIOR=ROOT/"research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
R1=PRIOR/"runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"; sys.path.insert(0,str(R1))
import clique_localizers as CL
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
m=11; N=49; M=m*N
orb=CL.build_orbits(m); layout=CL.build_layout(m,orb); funcs=CL.build_old_functionals(m,layout,orb); groups=CL.build_group_bases(m)
print("Q0 dtype",groups[0]["Q"].dtype,"max imag",np.max(np.abs(groups[0]["Q"].imag)))
rm=np.load(OUT/"reduction_map.npz"); T=sp.csc_matrix((rm["T_data"],rm["T_indices"],rm["T_indptr"]),shape=tuple(rm["T_shape"]))
x=np.asarray(T@np.load(OUT/"scs_probe_x.npz")["x"]).ravel()
n=layout["npar"]; nold=layout["nold"]; offX,offE,offT=layout["offset_X"],layout["offset_E"],layout["offset_T"]
nX,nE,nT=layout["nX"],layout["nE_real"],layout["nT_real"]
xold=x[:nold]
def evals(fam):
    ev=np.zeros(orb["nte"],dtype=complex)
    for o,plist in layout[fam].items():
        v=0j
        for pidx,coef in plist: v+=coef*x[pidx]
        ev[o]=v
    return ev
et=evals("T_param"); ee=evals("E_param")
vpair=orb["vpair"]; vert=orb["vert"]; msg=orb["msg"]
ms=msg[:,None]*np.ones((1,M),int); mt=np.ones((M,1),int)*msg[None,:]; same=ms==mt
vp=vpair[np.ix_(vert,vert)]
t_rel=np.where(same, et[0*325+vp]+(m-1)*et[3*325+vp], et[1*325+vp]+et[2*325+vp]+(m-2)*et[4*325+vp])
e_rel=np.where(same, ee[0*325+vp]+(m-1)*ee[3*325+vp], ee[1*325+vp]+ee[2*325+vp]+(m-2)*ee[4*325+vp])
cH2=complex(funcs["cH2"]@xold); cHA=complex(funcs["cHA"]@xold); cA2=complex(funcs["cA2"]@xold); cH2A=funcs["cH2A"]@xold
Xmat=x[offX:offX+nX][orb["orbX"]]
# variant a: t_rel formula (counts included)
# variant b: T_V via orbit sum: T_V[s,t] = sum_i tvals[orbTE[s,t] after relabel] = t_rel already
cHA1_rel=funcs["cHA1_rel"]; cAH1_rel=funcs["cAH1_rel"]; cAA1_rel=funcs["cAA1_rel"]
cHA1V=((cHA1_rel[0]+(m-1)*cHA1_rel[1])@xold)[vert]; cAH1V=((cAH1_rel[0]+(m-1)*cAH1_rel[1])@xold)[vert]; cAA1V=((cAA1_rel[0]+(m-1)*cAA1_rel[1])@xold)[vert]
D=1+M
HH=np.zeros((D,D),complex); HA=np.zeros((D,D),complex); AA=np.zeros((D,D),complex)
HH[0,0]=cH2; HH[0,1:]=cH2A; HH[1:,0]=np.conj(cH2A); HH[1:,1:]=Xmat
HA[0,0]=m*cHA; HA[0,1:]=cHA1V; HA[1:,0]=cAH1V; HA[1:,1:]=t_rel
AA[0,0]=m*cA2; AA[0,1:]=cAA1V; AA[1:,0]=np.conj(cAA1V); AA[1:,1:]=e_rel
KV=np.block([[HH,HA],[HA.conj().T,AA]])
K0=KV.copy()
cHA1=funcs["cHA1_site"]@xold; cAH1=funcs["cAH1_site"]@xold; cAA1=funcs["cAA1_site"]@xold
HA0=np.zeros((D,D),complex); AA0=np.zeros((D,D),complex)
HA0[0,0]=cHA; HA0[0,1:]=cHA1; HA0[1:,0]=cAH1; HA0[1:,1:]=et[orb["orbTE"]]
AA0[0,0]=cA2; AA0[0,1:]=cAA1; AA0[1:,0]=np.conj(cAA1); AA0[1:,1:]=ee[orb["orbTE"]]
K0=np.block([[HH,HA0],[HA0.conj().T,AA0]])
print("full K0 herm",np.max(np.abs(K0-K0.conj().T)),"eig min",np.linalg.eigvalsh(0.5*(K0+K0.conj().T))[0])
print("full KV herm",np.max(np.abs(KV-KV.conj().T)),"eig min",np.linalg.eigvalsh(0.5*(KV+KV.conj().T))[0])
# reduced blocks from npz
Z=np.load(OUT/"vq_blocks.npz"); meta=__import__("json").loads((OUT/"vq_blocks_meta.json").read_text())["blocks"]
Q=groups[0]["Q"]  # A1_triv 540x21
KVh=0.5*(KV+KV.conj().T)
Qd=np.block([[Q,np.zeros((540,Q.shape[1]))],[np.zeros((540,Q.shape[1])),Q]])
direct=Qd.conj().T@KVh@Qd
print("direct Q^T KV Q eig min",np.linalg.eigvalsh(0.5*(direct+direct.conj().T))[0])
# our block R0@x -> realified 84x84
v=Z["R0"].astype(float)@x; d=84; Mat=np.zeros((d,d)); r=0
for i in range(d):
    for j in range(i,d):
        val=v[r]/np.sqrt(2) if i!=j else v[r]; Mat[i,j]=val; Mat[j,i]=val; r+=1
print("npz block A1_triv eig min",np.linalg.eigvalsh(Mat)[0])
# compare block entries (complex block = Mat[:84..]? realification: [Re,-Im;Im,Re], nc=42)
nc=42; Cre=Mat[:nc,:nc]; Cim=Mat[nc:,:nc]
Cblock=Cre+1j*Cim
print("direct vs npz-block max abs diff",np.max(np.abs(direct-Cblock)))
# also check Q^T K0 Q vs known K0 block? just spectrum
direct0=Qd.conj().T@(0.5*(K0+K0.conj().T))@Qd
print("direct0 Q^T K0 Q eig min",np.linalg.eigvalsh(0.5*(direct0+direct0.conj().T))[0])
