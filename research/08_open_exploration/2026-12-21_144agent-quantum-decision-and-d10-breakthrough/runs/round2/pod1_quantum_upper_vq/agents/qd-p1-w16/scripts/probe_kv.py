#!/usr/bin/env python3
"""Probe: independent full 1080x1080 K_V(x) rebuild vs exported VQ blocks."""
import importlib.util, json, sys, time
from pathlib import Path
import numpy as np, scipy.sparse as sp
sys.dont_write_bytecode = True
HERE=Path(__file__).resolve().parent; AGENT=HERE.parent; AGENTS=AGENT.parent
POD=AGENTS.parent; CAMPAIGN=POD.parents[2]; REPO=CAMPAIGN.parents[2]
PRIOR=REPO/"research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
R1W06=PRIOR/"runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"
R1POD=CAMPAIGN/"runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
MODEL=POD/"model"
spec=importlib.util.spec_from_file_location("cl",str(R1W06/"clique_localizers.py"))
CL=importlib.util.module_from_spec(spec); spec.loader.exec_module(CL)
t0=time.time(); m=11; N=49
orb=CL.build_orbits(m); layout=CL.build_layout(m,orb); funcs=CL.build_old_functionals(m,layout,orb); groups=CL.build_group_bases(m)
print("built layout/funcs/groups",round(time.time()-t0,1),"s",flush=True)
n=layout["npar"]; nold=layout["nold"]; offX,offE,offT=layout["offset_X"],layout["offset_E"],layout["offset_T"]
nX,nE,nT=layout["nX"],layout["nE_real"],layout["nT_real"]
msg=orb["msg"]; vert=orb["vert"]; vpair=orb["vpair"]; nte=orb["nte"]
ms=msg[:,None]*np.ones((1,orb["M"]),dtype=int); mt=np.ones((orb["M"],1),dtype=int)*msg[None,:]
vp=vpair[np.ix_(vert,vert)]
same=(ms==mt)

def orbit_vals(parammap,x):
    ev=np.zeros(nte,dtype=complex)
    for o,plist in parammap.items():
        v=0j
        for pidx,coef in plist: v+=coef*x[pidx]
        ev[o]=v
    return ev

def full_KV(x):
    xold=x[:nold]
    Xmat=x[offX:offX+nX][orb["orbX"]]
    et=orbit_vals(layout["T_param"],x); ee=orbit_vals(layout["E_param"],x)
    t_rel=np.where(same, et[0*325+vp]+(m-1)*et[3*325+vp], et[1*325+vp]+et[2*325+vp]+(m-2)*et[4*325+vp])
    e_rel=np.where(same, ee[0*325+vp]+(m-1)*ee[3*325+vp], ee[1*325+vp]+ee[2*325+vp]+(m-2)*ee[4*325+vp])
    cH2=complex(funcs["cH2"]@xold); cHA=complex(funcs["cHA"]@xold); cA2=complex(funcs["cA2"]@xold); cH2A=funcs["cH2A"]@xold
    cHA1_rel=funcs["cHA1_rel"]; cAH1_rel=funcs["cAH1_rel"]; cAA1_rel=funcs["cAA1_rel"]
    pHA1=(cHA1_rel[0]+(m-1)*cHA1_rel[1])@xold
    pAH1=(cAH1_rel[0]+(m-1)*cAH1_rel[1])@xold
    pAA1=(cAA1_rel[0]+(m-1)*cAA1_rel[1])@xold
    D=1+orb["M"]
    HH=np.empty((D,D),dtype=complex); HA=np.empty((D,D),dtype=complex); AA=np.empty((D,D),dtype=complex)
    HH[0,0]=cH2; HH[0,1:]=cH2A; HH[1:,0]=np.conj(cH2A); HH[1:,1:]=Xmat
    HA[0,0]=m*cHA; HA[0,1:]=np.tile(pHA1,m); HA[1:,0]=np.tile(pAH1,m); HA[1:,1:]=t_rel
    AA[0,0]=m*cA2; AA[0,1:]=np.tile(pAA1,m); AA[1:,0]=np.conj(AA[0,1:]); AA[1:,1:]=e_rel
    K=np.block([[HH,HA],[HA.conj().T,AA]])
    return K, float(np.max(np.abs(HH-HH.conj().T))), float(np.max(np.abs(AA-AA.conj().T)))

def load(p):
    with np.load(p,allow_pickle=False) as z:
        fmt="csc"
        if "format" in z.files:
            v=z["format"].item(); fmt=v.decode() if isinstance(v,(bytes,bytearray)) else str(v)
        cls=sp.csc_matrix if fmt.strip().lower()=="csc" else sp.csr_matrix
        return cls((z["data"],z["indices"],z["indptr"]),shape=tuple(int(x) for x in z["shape"]))

A=load(MODEL/"VQ_full_Apsd_rowmajor.npz").tocsc()
dims=json.loads((MODEL/"VQ_psd_labels.json").read_text())["dims"]
labels=json.loads((MODEL/"VQ_psd_labels.json").read_text())["labels"]
b=np.load(MODEL/"VQ_full_bpsd.npy")
# copies per block from groups (order = groups)
copies=[]
for g in groups:
    copies.append(g["dimrho"]*(1 if g["sector"]=="triv" else (m-2)))
print("groups",[(g["name"],g["sector"],g["b"],g["dimrho"]) for g in groups])
print("copies",copies)
# exported blocks in order: old 22 then VQ 10; VQ correspond to groups order
def exported_vq_eigs(x):
    A_csr=A.tocsr(); off=19496; eigs=[]; mats=[]
    for k in range(22,32):
        d=dims[k]; cnt=d*(d+1)//2
        v=b[off:off+cnt]-(A_csr[off:off+cnt,:]@x)
        M=np.zeros((d,d)); r=0
        for i in range(d):
            for j in range(i,d):
                val=v[r]/np.sqrt(2.0) if i!=j else v[r]
                M[i,j]=val; M[j,i]=val; r+=1
        ev=np.linalg.eigvalsh(M); eigs.append(ev); mats.append(M); off+=cnt
    return eigs, mats

with np.load(R1POD/"reduction_map.npz",allow_pickle=False) as z:
    T1=sp.csc_matrix((z["T_data"],z["T_indices"],z["T_indptr"]),shape=tuple(z["T_shape"]))
xscs=np.asarray(T1@np.load(R1POD/"scs_probe_x.npz")["x"]).ravel()
for tag,x in [("scs",xscs),("rand1",np.random.default_rng(1).normal(size=n)),("rand2",np.random.default_rng(2).normal(size=n))]:
    t1=time.time(); K,herr_h,herr_a=full_KV(x)
    Kherm=float(np.max(np.abs(K-K.conj().T)))
    efull=np.linalg.eigvalsh(0.5*(K+K.conj().T))
    eblk,mats=exported_vq_eigs(x)
    # union realified block eigs with copies
    u=np.sort(np.concatenate([np.tile(ev,c) for ev,c in zip(eblk,copies)]))
    expect=np.sort(np.concatenate([efull,efull]))
    print(f"[{tag}] full dim {K.shape} herm HH {herr_h:.1e} AA {herr_a:.1e} K {Kherm:.1e} min/max {efull[0]:.12g}/{efull[-1]:.6g} | union len {len(u)} vs {len(expect)} maxdiff {np.max(np.abs(u-expect)):.3e} | t {time.time()-t1:.1f}s",flush=True)
    if tag=="scs":
        print("  block min eigs:", [(labels[22+k],float(eblk[k][0])) for k in range(10)])
