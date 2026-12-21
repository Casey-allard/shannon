#!/usr/bin/env python3
"""Round-2 lead: export the canonical V_Q-strengthened degree-4 clique-localizer SDP model.
Reads read-only Round-1 / prior artifacts and writes only under round2/pod1_quantum_upper_vq/model/.
Conventions:
  * variable order (4957): old 0..391 (392), X 392..411 (20), E 412..1874 (1463), T 1875..4956 (3082)
  * PSD blocks: 22 prior blocks (old 12 + K 10) followed by 10 valid V_Q Gram blocks (13,552 svec rows)
  * svec = upper-triangle sqrt(2)-scaled, realified for complex Hermitian blocks
    - ROW-major (i outer, j>=i) : SCS 3.4 PSD cone
    - COLUMN-major (j outer, i<=j): CLARABEL PSDTriangleConeT
  * equality rows: 793 augmented valid rows (old 53 + 552 zero vars + 188 sum rules), exact rank 749
  * inequalities: 44 rows (rank 21); sound 19-row subset also provided via round1 w05/w04
"""
from __future__ import annotations
import hashlib, json, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

ROOT=Path(".").resolve()
PRIOR=ROOT/"research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
EXP=PRIOR/"runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
R1=ROOT/"research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper"
OUT=ROOT/"research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/model"
OUT.mkdir(parents=True, exist_ok=True)
NVAR=4957

def sha_file(p: Path):
    h=hashlib.sha256()
    with open(p,"rb") as f:
        for c in iter(lambda:f.read(1<<20),b""): h.update(c)
    return h.hexdigest()
def sha_arr(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()

# ---------- load prior 22-block export ----------
Araw=sp.load_npz(EXP/"A.npz").tocsc(); Araw.eliminate_zeros()
braw=np.load(EXP/"b.npy"); qraw=np.load(EXP/"q.npy")
meta=json.loads((EXP/"block_metadata.json").read_text())
old_dims=[p["nreal"] for p in meta["psd_meta"]]; old_labels=[p["label"] for p in meta["psd_meta"]]
psd_end=sum(p["row_count"] for p in meta["psd_meta"]); assert psd_end==19496
neq,nineq=meta["n_zero_rows"],meta["n_nonneg_rows"]; assert (neq,nineq)==(53,44)
Apsd_old=Araw[:psd_end].tocsr(); bpsd_old=braw[:psd_end]
Aeq_old=Araw[psd_end:psd_end+neq].tocsr()
Aineq=Araw[psd_end+neq:psd_end+neq+nineq].tocsr(); bineq=braw[psd_end+neq:psd_end+neq+nineq]
assert np.flatnonzero(np.abs(qraw)>0).tolist()==[0] and qraw[0]==-1.0

# ---------- load VQ Gram blocks (10) ----------
V=np.load(R1/"agents/qd-pod1/outputs/vq_blocks.npz")
vmeta=json.loads((R1/"agents/qd-pod1/outputs/vq_blocks_meta.json").read_text())
vblocks=vmeta["blocks"]
assert len(vblocks)==10 and sum(m["rows"] for m in vblocks)==13552
vrows=[sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(10)]
# SIGN: R x = svec(K_V(x)); prior convention A=-R so slack b-Ax=+R x=+svec(K_V(x)) is PSD.
Apsd_vq=(-sp.vstack(vrows)).tocsr(); assert Apsd_vq.shape[0]==13552
v_dims=[m["nreal"] for m in vblocks]; v_labels=["VQ:"+m["name"] for m in vblocks]
print("VQ rows nnz",Apsd_vq.nnz,"dims",v_dims,flush=True)

# ---------- canonical full row-major PSD matrix ----------
Apsd=sp.vstack([Apsd_old,Apsd_vq]).tocsr(); Apsd.eliminate_zeros()
dims=old_dims+v_dims; labels=old_labels+v_labels
bpsd=np.concatenate([bpsd_old,np.zeros(13552)])
assert Apsd.shape==(33048,NVAR), Apsd.shape

# ---------- column-major svec permutation per PSD block ----------
perm=np.empty(33048,dtype=np.int64)
row_major_pos=np.empty(33048,dtype=np.int32)
off=0; col_index=0
for d in dims:
    cnt=d*(d+1)//2
    # row-major positions
    rm_pos={}
    r=0
    for i in range(d):
        for j in range(i,d):
            rm_pos[(i,j)]=r; r+=1
    # column-major order: outer j, inner i<=j -> new row index col_index + ...
    rr=0
    for j in range(d):
        for i in range(j+1):
            perm[col_index+rr]=off+rm_pos[(i,j)]
            rr+=1
    row_major_pos[col_index:col_index+cnt]=np.arange(off,off+cnt,dtype=np.int32)
    off+=cnt; col_index+=cnt
assert off==33048 and col_index==33048 and np.array_equal(np.sort(perm),np.arange(33048))
Apsd_col=Apsd[perm,:].tocsr()

# ---------- equality rows: 793 augmented -> rank-749 independent basis ----------
E793=sp.load_npz(R1/"agents/qd-p1-w04/outputs/E_aug_full_793.npz").tocsr().astype(np.int64)
assert E793.shape==(793,NVAR)
p=1000003
def indep_rows(M,p):
    basis={}; keep=[]
    M=M.tocsr()
    for i in range(M.shape[0]):
        row=M.getrow(i).tocoo()
        r={int(c):int(v)%p for c,v in zip(row.col,row.data) if int(v)%p}
        while r:
            c=min(r); a=r[c]
            if c in basis:
                br=basis[c]
                for cc,vv in br.items():
                    nv=(r.get(cc,0)-a*vv)%p
                    if nv: r[cc]=nv
                    elif cc in r: del r[cc]
            else:
                inv=pow(a,p-2,p); basis[c]={cc:(vv*inv)%p for cc,vv in r.items()}; keep.append(i); break
    return keep
keep=indep_rows(E793,p); keep2=indep_rows(E793,998244353)
assert len(keep)==749 and keep2==keep, (len(keep),len(keep2))
Aeq749=E793[keep,:].tocsr()
print("eq rows 793 -> independent",len(keep),flush=True)

# ---------- exact rational parameterization T (4957 x 4208) from round1 w04 ----------
z=np.load(R1/"agents/qd-p1-w04/outputs/pivot_parameterization_full_4208.npz")
assert len(z["pivot_cols"])==749 and len(z["free_cols"])==4208
T=sp.csr_matrix((z["N_num"].astype(np.float64)/z["N_den"].astype(np.float64),(z["N_row"],z["N_col"])),shape=(NVAR,4208))
res=(E793@T); assert res.nnz==0, res.nnz
# exact integer check: E793 @ (N_num/N_den)=0 via denominators lcm=8
Tint=sp.csr_matrix((z["N_num"].astype(np.int64)*(8//z["N_den"].astype(np.int64)),(z["N_row"],z["N_col"])),shape=(NVAR,4208))
assert (E793@Tint).nnz==0
print("T verified E793@T=0 exact (den lcm 8)",flush=True)

# ---------- reduced model 4208 (row-major and col-major PSD rows) ----------
Apsd_red=(Apsd@T).tocsr(); Apsd_red.eliminate_zeros()
Apsd_col_red=(Apsd_col@T).tocsr(); Apsd_col_red.eliminate_zeros()
Aineq_red=(Aineq@T).tocsr(); Aineq_red.eliminate_zeros()
qred=np.asarray(T.T@qraw).ravel()
print("reduced nnz: psd",Apsd_red.nnz,"ineq",Aineq_red.nnz,flush=True)

# ---------- save ----------
files={}
def save_sp(name,M):
    pth=OUT/name; sp.save_npz(pth,M,compressed=True); files[name]=pth
def save_np(name,a):
    pth=OUT/name; np.save(pth,a); files[name]=pth
save_sp("VQ_full_Apsd_rowmajor.npz",Apsd)
save_sp("VQ_full_Apsd_colmajor.npz",Apsd_col)
save_sp("VQ_red4208_Apsd_rowmajor.npz",Apsd_red)
save_sp("VQ_red4208_Apsd_colmajor.npz",Apsd_col_red)
save_sp("VQ_full_Aineq44.npz",Aineq)
save_sp("VQ_red4208_Aineq44.npz",Aineq_red)
save_sp("VQ_full_Aeq749.npz",Aeq749)
save_sp("VQ_full_Aeq793_all.npz",E793)
save_sp("VQ_T_4208_float.npz",T)
save_np("VQ_full_q.npy",qraw)
save_np("VQ_full_bpsd.npy",bpsd)
save_np("VQ_full_bineq.npy",bineq)
save_np("VQ_red4208_q.npy",qred)
save_np("VQ_red4208_bpsd.npy",bpsd)
save_np("VQ_red4208_bineq.npy",bineq)
save_np("VQ_psd_dims.npy",np.array(dims,dtype=np.int64))
save_np("VQ_svec_col_row_perm.npy",perm)
save_np("VQ_eq749_row_indices.npy",np.array(keep,dtype=np.int64))
(OUT/"VQ_psd_labels.json").write_text(json.dumps({"n_blocks":len(labels),"dims":dims,"labels":labels,
    "old_k_blocks":22,"vq_blocks":10,"rowmajor_convention":"upper-triangle sqrt2, realified; rows i outer j>=i",
    "colmajor_convention":"upper-triangle sqrt2, realified; rows j outer i<=j (CLARABEL PSDTriangleConeT)",
    "psd_rows_total":int(sum(d*(d+1)//2 for d in dims))},indent=1))
# also copy VQ block coefficient rows for independent rebuild
Vsave={f"R{k}":V[f"R{k}"] for k in range(10)}
np.savez_compressed(OUT/"VQ_blocks_rowmajor.npz",**Vsave)
(OUT/"VQ_blocks_meta.json").write_text(json.dumps(vmeta,indent=1))
# arrays summary + hashes
summary={
 "sign_convention":"PSD rows A=-R with R x = svec(B(x)); slack b-Ax=+svec(B(x)). VQ rows corrected to -R (initial export had +R; erratum).",
 "exported_utc":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),
 "n_vars":NVAR,"psd_blocks":len(labels),"psd_dims":dims,"psd_rows_total":33048,
 "old_k_psd_rows":19496,"vq_psd_rows":13552,
 "Apsd_rowmajor_nnz":int(Apsd.nnz),"Apsd_colmajor_nnz":int(Apsd_col.nnz),
 "Apsd_old_nnz":int(Apsd_old.nnz),"Apsd_vq_nnz":int(Apsd_vq.nnz),
 "Aineq_nnz":int(Aineq.nnz),"Aeq749_nnz":int(Aeq749.nnz),
 "Apsd_red_rowmajor_nnz":int(Apsd_red.nnz),"Apsd_red_colmajor_nnz":int(Apsd_col_red.nnz),
 "Aineq_red_nnz":int(Aineq_red.nnz),
 "b_psd_nonzero":[int(i) for i in np.flatnonzero(bpsd)],"b_psd_values":[float(x) for x in bpsd[bpsd!=0]],
 "b_ineq_nonzero":[int(i) for i in np.flatnonzero(bineq)],"b_ineq_values":[float(x) for x in bineq[bineq!=0]],
 "q_nonzero":[int(i) for i in np.flatnonzero(qraw)],"q_values":[float(x) for x in qraw[qraw!=0]],
 "reduced_n_vars":4208,"T_denominators":[1,2,4,8],
 "hash_kind":"sha256 of exact on-disk file bytes",
 "files":{name:{"sha256":sha_file(pth),"bytes":pth.stat().st_size} for name,pth in files.items()},
 "extra_files":{},
}
for extra in ["VQ_psd_labels.json","VQ_blocks_rowmajor.npz","VQ_blocks_meta.json"]:
    pth=OUT/extra; summary["extra_files"][extra]={"sha256":sha_file(pth),"bytes":pth.stat().st_size}
(OUT/"VQ_MODEL_SHA256.json").write_text(json.dumps(summary,indent=1))
print("wrote model to",OUT,"files",len(files)+3)
print("key hashes:",{k:summary["files"][k]["sha256"] for k in ["VQ_full_Apsd_rowmajor.npz","VQ_full_Apsd_colmajor.npz","VQ_full_Aeq749.npz","VQ_full_Aineq44.npz","VQ_red4208_Apsd_colmajor.npz"]})
