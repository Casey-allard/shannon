#!/usr/bin/env python3
"""Lead: build symmetry-reduced blocks of the VALID optional V_Q Gram localizer
K_V(x) = [[L_{H^2}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q^2}]], V_Q = sum_i B_i(Q0),
where B_i(Q0)=sum_{u in Q0} A_i^u.  Reuses prior w06 orbit/layout/basis helpers.
Outputs outputs/vq_blocks.npz (+ meta) and a spectrum validation at the SCS candidate."""
import json, sys, time
from pathlib import Path
import numpy as np

ROOT=Path(".").resolve()
PRIOR=ROOT/"research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
R1=PRIOR/"runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"
sys.path.insert(0,str(R1))
import clique_localizers as CL
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
m=11; N=49; M=m*N
t0=time.time()
orb=CL.build_orbits(m); layout=CL.build_layout(m,orb); funcs=CL.build_old_functionals(m,layout,orb)
groups=CL.build_group_bases(m)
blocks=CL.build_reduced_blocks(m,layout,orb,funcs,groups)["blocks"]
by_name={b["name"]:b for b in blocks}
n=layout["npar"]; nold=layout["nold"]; offX,offE,offT=layout["offset_X"],layout["offset_E"],layout["offset_T"]
nX,nE,nT=layout["nX"],layout["nE_real"],layout["nT_real"]
msg=orb["msg"]; vert=orb["vert"]; vpair=orb["vpair"]; nte=orb["nte"]
print("built layout/funcs/groups/blocks in",round(time.time()-t0,1),"s; n",n,flush=True)

# old coefficient matrices for V_Q (linear in xold)
cH2=funcs["cH2"]; cHA=funcs["cHA"]; cA2=funcs["cA2"]; cH2A=funcs["cH2A"]
cHA1_rel=funcs["cHA1_rel"]; cAH1_rel=funcs["cAH1_rel"]; cAA1_rel=funcs["cAA1_rel"]
cA2V=m*cA2

def per_site(catarr):
    # catarr shape (2,N,nold) -> per-site length M rows: cat0 for msg 0 else cat1; plus V_Q sum formula -> independent of msg
    return catarr[0]+(m-1)*catarr[1]   # (N,nold) -> tile to (M,nold)

cHA1V_v=per_site(cHA1_rel); cAH1V_v=per_site(cAH1_rel); cAA1V_v=per_site(cAA1_rel)
cHA1V_site=cHA1V_v[vert]; cAH1V_site=cAH1V_v[vert]; cAA1V_site=cAA1V_v[vert]

vq_blocks=[]
for g in groups:
    tb=time.time()
    Q=g["Q"]; b=g["b"]; name=g["name"]+"_"+g["sector"]
    Q0=Q[0,:]; Qs=Q[1:,:]
    Qm=Qs.reshape(m,N,b)
    S0=Qm[0]; Ssum=Qm[1:].sum(axis=0)
    # message-pair operator building blocks per vpair orbit
    R=[np.zeros((325,b,b),complex) for _ in range(5)]
    for u in range(N):
        for v in range(N):
            vp=int(vpair[u,v])
            R[0][vp]+=np.outer(np.conj(S0[u]),S0[v])
            R[1][vp]+=np.outer(np.conj(S0[u]),Ssum[v])
            R[2][vp]+=np.outer(np.conj(Ssum[u]),S0[v])
            tmp=np.zeros((b,b),complex)
            for j in range(1,m):
                tmp+=np.outer(np.conj(Qm[j,u]),Qm[j,v])
            R[3][vp]+=tmp
            R[4][vp]+=np.outer(np.conj(Ssum[u]),Ssum[v])-tmp
    # HH = same as K_0 block HH (L_{H^2})
    HH_old=by_name[name]["HH_coef"]  # (b,b,nold+nX)
    # HA_V
    HA=np.zeros((b,b,nold+nT),complex)
    HA[:,:,:nold]+=np.einsum('a,b,p->abp',np.conj(Q0),Q0,m*cHA)
    HA[:,:,:nold]+=np.einsum('a,sb,sp->abp',np.conj(Q0),Qs,cHA1V_site)
    HA[:,:,:nold]+=np.einsum('sa,b,sp->abp',np.conj(Qs),Q0,cAH1V_site)
    # T_V[s,t] = tvals[cat0]+(m-1)tvals[cat3] if ms==mt, else tvals[cat1]+tvals[cat2]+(m-2)tvals[cat4].
    # Project with Same[vp]=sum_{ms=mt} outer, Diff[vp]=sum_{ms!=mt} outer.
    for vp in range(325):
        Same=R[0][vp]+R[3][vp]; Diff=R[1][vp]+R[2][vp]+R[4][vp]
        for o,fac,M in ((0*325+vp,1.0,Same),(3*325+vp,m-1.0,Same),(1*325+vp,1.0,Diff),(2*325+vp,1.0,Diff),(4*325+vp,m-2.0,Diff)):
            for (pidx,coef) in layout["T_param"].get(o,[]):
                HA[:,:,nold+(pidx-offT)]+=fac*coef*M
    # AA_V
    AA=np.zeros((b,b,nold+nE),complex)
    oo=np.outer(np.conj(Q0),Q0)
    AA[:,:,:nold]+=np.einsum('a,b,p->abp',np.conj(Q0),Q0,cA2V)
    AA[:,:,:nold]+=np.einsum('a,tp,tb->abp',np.conj(Q0),cAA1V_site,Qs)
    AA[:,:,:nold]+=np.einsum('sa,sp,b->abp',np.conj(Qs),np.conj(cAA1V_site),Q0)
    for vp in range(325):
        Same=R[0][vp]+R[3][vp]; Diff=R[1][vp]+R[2][vp]+R[4][vp]
        for o,fac,M in ((0*325+vp,1.0,Same),(3*325+vp,m-1.0,Same),(1*325+vp,1.0,Diff),(2*325+vp,1.0,Diff),(4*325+vp,m-2.0,Diff)):
            for (pidx,coef) in layout["E_param"].get(o,[]):
                AA[:,:,nold+(pidx-offE)]+=fac*coef*M
    # assemble complex doubled block (2b x 2b x n)
    nc=2*b
    KV=np.zeros((nc,nc,n),complex)
    KV[:b,:b,:nold+nX]=HH_old
    KV[:b,b:,:nold]=HA[:,:,:nold]; KV[:b,b:,offT:offT+nT]=HA[:,:,nold:]
    KV[b:,:b,:]=np.conj(np.transpose(KV[:b,b:,:],(1,0,2)))
    KV[b:,b:,:nold]=AA[:,:,:nold]; KV[b:,b:,offE:offE+nE]=AA[:,:,nold:]
    # hermitian check
    herm=np.max(np.abs(KV-KV.conj().transpose(1,0,2)))
    # svec rows (realified): reuse prior helper
    Rmat,bv=CL._svec_rows_complex_psd(KV,np.zeros((nc,nc),complex),n)
    vq_blocks.append({"name":name,"b":b,"nreal":2*nc,"rows":Rmat.shape[0],"R":Rmat.astype(np.float32),"herm":float(herm)})
    print("  VQ block",name,"b",b,"nreal",2*nc,"rows",Rmat.shape[0],"herm",herm,"t",round(time.time()-tb,1),flush=True)

# save
save={}
meta=[]
for k,bl in enumerate(vq_blocks):
    save[f"R{k}"]=bl["R"]
    meta.append({kk:vv for kk,vv in bl.items() if kk!="R"})
np.savez_compressed(OUT/"vq_blocks.npz", **save)
(OUT/"vq_blocks_meta.json").write_text(json.dumps({"blocks":meta,"n":n,"order":"rows = row-major sqrt2 realified svec; A_row = -R for SCS/Clarabel-form Ax+s=b","total_rows":sum(b['rows'] for b in vq_blocks)},indent=1))
print("saved vq_blocks total rows",sum(bl["rows"] for bl in vq_blocks),"t",round(time.time()-t0,1),flush=True)

# validation: evaluate blocks at SCS candidate (full 4957 x) -> union spectrum vs direct full K_V
import scipy.sparse as sp
rm=np.load(OUT/"reduction_map.npz")
T=sp.csc_matrix((rm["T_data"],rm["T_indices"],rm["T_indptr"]),shape=tuple(rm["T_shape"]))
xr=np.load(OUT/"scs_probe_x.npz")["x"]; x=np.asarray(T@xr).ravel()
eigs=[]
for k,bl in enumerate(vq_blocks):
    b=bl["b"]; nreal=bl["nreal"]; rows=bl["rows"]
    v=bl["R"].astype(np.float64)@x  # svec(K) row-major (unscaled by A sign: R x = svec)
    d=nreal; Mat=np.zeros((d,d)); r=0
    # NOTE R = upper-triangle row-major sqrt2 svec (as prior helper). reconstruct
    for i in range(d):
        for j in range(i,d):
            val=v[r]/np.sqrt(2.0) if i!=j else v[r]
            Mat[i,j]=val; Mat[j,i]=val; r+=1
    ev=np.linalg.eigvalsh(Mat); eigs.append(ev)
    print("  at SCS x:",bl["name"],"min eig",ev[0],"max",ev[-1],"nneg",int(np.sum(ev<-1e-6)),flush=True)
alleigs=np.sort(np.concatenate(eigs))
print("union min eig",alleigs[0],"total dim",len(alleigs),flush=True)
(OUT/"vq_blocks_at_scs.json").write_text(json.dumps({"union_min_eig":float(alleigs[0]),"union_min_eigs_first10":[float(z) for z in alleigs[:10]],"p":float(x[0])},indent=1))
