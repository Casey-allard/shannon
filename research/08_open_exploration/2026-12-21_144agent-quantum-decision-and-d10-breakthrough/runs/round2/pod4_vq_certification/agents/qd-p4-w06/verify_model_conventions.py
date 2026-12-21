#!/usr/bin/env python3
"""Independent model-convention / sign / coefficient-hygiene verification for
Pod1 Round-2 VQ re-export (corrected-sign manifest, 2026-12-21T16:23:35Z)."""
import json, hashlib, math
from pathlib import Path
import numpy as np
import scipy.sparse as sp

CAMPAIGN = Path(__file__).resolve().parents[5]
MOD = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
OUT = Path(__file__).resolve().parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
R1 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"

def sha(p):
    h=hashlib.sha256()
    with open(p,"rb") as f:
        for c in iter(lambda:f.read(1<<20), b""): h.update(c)
    return h.hexdigest()

def psd_min_eigs(v, dims, order):
    out=[]; off=0
    for d in dims:
        cnt=d*(d+1)//2; vv=v[off:off+cnt]; M=np.zeros((d,d)); r=0
        if order=="row":
            for i in range(d):
                for j in range(i,d):
                    val=vv[r]/math.sqrt(2) if i!=j else vv[r]; M[i,j]=M[j,i]=val; r+=1
        else:
            for j in range(d):
                for i in range(j+1):
                    val=vv[r]/math.sqrt(2) if i!=j else vv[r]; M[i,j]=M[j,i]=val; r+=1
        out.append(float(np.linalg.eigvalsh(M)[0])); off+=cnt
    return out

res={}
with open(MOD/"VQ_MODEL_SHA256.json") as f:
    sha_meta=json.load(f)
res["manifest_exported_utc"]=sha_meta.get("exported_utc")
res["manifest_sign_convention"]=sha_meta.get("sign_convention")
mis=[fn for fn,m in sha_meta["files"].items() if sha(MOD/fn)!=m["sha256"]]
res["sha256_files_checked"]=len(sha_meta["files"]); res["sha256_mismatches"]=mis
for fn in ["VQ_full_Apsd_rowmajor.npz","VQ_full_Apsd_colmajor.npz","VQ_red4208_Apsd_rowmajor.npz","VQ_red4208_Apsd_colmajor.npz"]:
    res["file_sha256_"+fn]=sha(MOD/fn)

dims=np.load(MOD/"VQ_psd_dims.npy").tolist()
with open(MOD/"VQ_psd_labels.json") as f:
    labels=json.load(f)["labels"]
Arow=sp.load_npz(MOD/"VQ_full_Apsd_rowmajor.npz").tocsr()
Acol=sp.load_npz(MOD/"VQ_full_Apsd_colmajor.npz").tocsr()
perm=np.load(MOD/"VQ_svec_col_row_perm.npy")
res["colmajor_equals_rowmajor_perm"]=bool((Acol!=Arow[perm,:]).nnz==0)
d=Arow.data
res["coefficient_hygiene"]={
  "nnz":int(Arow.nnz),"abs_min_nonzero":float(np.abs(d).min()),"abs_max":float(np.abs(d).max()),
  "count_abs_lt_1e-12":int((np.abs(d)<1e-12).sum()),
  "oldK_nnz":int(Arow[:19496].nnz),"vq_nnz":int(Arow[19496:].nnz),
  "vq_count_abs_lt_1e-12":int((np.abs(Arow[19496:].data)<1e-12).sum()),
  "vq_abs_min_nonzero":float(np.abs(Arow[19496:].data).min()),
  "vq_abs_max":float(np.abs(Arow[19496:].data).max()),
  "cleaned_nnz_at_1e-12":int((np.abs(d)>=1e-12).sum()),
  "note":"VQ rows still contain float32 underflow noise below 1e-12 (2,695,369 entries); CLARABEL runs drop |a|<1e-12 (cleaned nnz 780,871)."
}
# sign check: new exported VQ tail should equal -R from round1 vq_blocks (row-major)
with open(R1/"vq_blocks_meta.json") as f:
    vmeta=json.load(f)["blocks"]
V=np.load(R1/"vq_blocks.npz")
off_rows=0; maxdiff=0.0
Arow_tail=Arow.tocsr()[19496:]
for k,m in enumerate(vmeta):
    rows=m["rows"]; R=np.asarray(V[f"R{k}"],dtype=float)
    diff=(Arow_tail[off_rows:off_rows+rows] + R)  # new = -R => sum should be 0
    arr=np.asarray(diff) if not sp.issparse(diff) else diff.data
    if arr.size: maxdiff=max(maxdiff,float(np.max(np.abs(arr))))
    off_rows+=rows
res["new_VQ_tail_equals_minus_old_R_maxabsdiff"]=maxdiff
res["new_VQ_tail_is_minus_R"]=bool(maxdiff==0.0)
# at Round-1 SCS VQ candidate x: corrected slack b - A_new x = +K_V(x) on VQ rows
x=np.load(R1/"scs_vq_x.npz")["x"]
bpsd=np.load(MOD/"VQ_full_bpsd.npy")
slack=bpsd - Acol@x
me=psd_min_eigs(slack,dims,"col")
res["at_round1_scs_vq_candidate"]={"x0":float(x[0]),"slack_min_eig_global":float(min(me)),
  "per_block":dict(zip(labels,me))}
# T checks
T=sp.load_npz(MOD/"VQ_T_4208_float.npz").tocsr()
Aeq=sp.load_npz(MOD/"VQ_full_Aeq749.npz").tocsr()
res["Aeq749_T_max_abs"]=float(np.max(np.abs((Aeq@T).toarray()))) if (Aeq@T).nnz else 0.0
res["T_shape"]=list(T.shape)
Ared_row=sp.load_npz(MOD/"VQ_red4208_Apsd_rowmajor.npz").tocsr()
D=(Ared_row-Arow@T)
res["reduced_row_equals_full_T_row_maxabs"]=float(np.max(np.abs(D.data))) if D.nnz else 0.0
with open(OUT/"model_convention_verification.json","w") as f: json.dump(res,f,indent=1)
print(json.dumps(res,indent=1)[:3500])
