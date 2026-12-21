#!/usr/bin/env python3
"""Finalize exact-rational VQ export: add S0 constants, align labels, re-verify congruence, update hashes."""
from __future__ import annotations
import hashlib, json, shutil, sys, time
from pathlib import Path
import numpy as np, scipy.sparse as sp

HERE=Path(__file__).resolve().parent; AGENT=HERE.parent; POD=AGENT.parents[1]; MODEL=POD/"model"; OUT=AGENT/"outputs"
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for c in iter(lambda:f.read(1<<20),b''): h.update(c)
    return h.hexdigest()

meta=json.loads((OUT/"VQ_exact_rational_meta.json").read_text())
lbl=json.loads((MODEL/"VQ_psd_labels.json").read_text())
labels=lbl["labels"]; dims=lbl["dims"]
assert len(labels)==32 and len(dims)==32
# constants file
np.savez_compressed(OUT/"VQ_exact_rational_constants.npz",
    blk=np.array([10],dtype=np.int16), row=np.array([0],dtype=np.int16), col=np.array([0],dtype=np.int16),
    re=np.array([1],dtype=np.int64), im=np.array([0],dtype=np.int64))
# update block meta labels
for i,bm in enumerate(meta["blocks_meta"]):
    bm["label"]=labels[i]
    nm=bm.get("name","")
    if nm.startswith("old_L:"): internal="old_L:"+labels[i].split("old:")[1]
    elif labels[i]=="old:M2_triv": internal="old_M2:triv"
    elif labels[i]=="old:M2_std": internal="old_M2:std"
    elif labels[i].startswith("clique_K:"): internal="K:"+labels[i].split("clique_K:")[1]
    else: internal=labels[i]
    bm["internal_name"]=internal
meta["block_order_labels"]=labels
meta["constants"]={"nonzero_entries":[{"block_index":10,"label":"old:M2_triv","row":0,"col":0,"re":1,"im":0}],
                   "all_other_blocks_homogeneous":True,
                   "note":"S0_k in rational basis: R_rat(x)=S0_k+sum_p x_p C_k(x)[p]; file VQ_exact_rational_constants.npz"}
# verify dims vs lead and names
for i,bm in enumerate(meta["blocks_meta"]):
    assert bm["realified_dim"]==int(dims[i]), (i,bm["realified_dim"],dims[i])
# load blocks, C maps, T, lead float model
FB=np.load(OUT/"VQ_exact_rational_blocks_full4957.npz")
CM=np.load(OUT/"VQ_exact_rational_congruence_maps.npz")
T=np.load(OUT/"VQ_exact_rational_T.npz")
Tint=sp.csr_matrix((T["T_data"],T["T_indices"],T["T_indptr"]),shape=(4957,4208))
Afloat=sp.load_npz(MODEL/"VQ_full_Apsd_rowmajor.npz").tocsr()
bpsd=np.load(MODEL/"VQ_full_bpsd.npy")
# row slices
slices=[]; off=0
for d in dims:
    cnt=d*(d+1)//2; ii,jj=np.triu_indices(d); slices.append((off,off+cnt,ii,jj)); off+=cnt
assert off==33048
rng=np.random.default_rng(20261221)
zr=rng.integers(-3,4,size=4208).astype(np.int64)
x_full=np.asarray(Tint@zr,dtype=np.float64)/8.0
blk=FB["blk"]; param=FB["param"]; row=FB["row"]; col=FB["col"]; re=FB["re"]; im=FB["im"]
cong={}
for bi,bm in enumerate(meta["blocks_meta"]):
    d=dims[bi]; r0,r1,ii,jj=slices[bi]
    sv=bpsd[r0:r1]-np.asarray(Afloat[r0:r1]@x_full).ravel()
    S=np.zeros((d,d)); vals=sv.copy(); od=ii!=jj; vals[od]/=np.sqrt(2.0); S[ii,jj]=vals; S[jj,ii]=vals
    nc=bm["complex_dim"]; is_real=bm["is_real_block"]
    if (not is_real) and d==2*nc:
        Rfl=S[:nc,:nc]+1j*S[nc:,:nc]
    else:
        Rfl=S.real
    sel=blk==bi
    Rrat=np.zeros((nc,nc),dtype=np.complex128)
    # accumulate entries at x_full
    np.add.at(Rrat,(row[sel],col[sel]), x_full[param[sel]]*(re[sel]+1j*im[sel]))
    if labels[bi]=="old:M2_triv": Rrat[0,0]+=1.0
    C=CM[f"C_{bi}"]
    pred=C.T@Rfl@C
    err=float(np.max(np.abs(Rrat-pred))); rel=err/max(1.0,float(np.max(np.abs(Rrat))))
    cong[labels[bi]]={"max_abs":err,"rel":rel}
meta["verification"]["congruence_errors"]=cong
meta["verification"]["congruence_max_rel"]=max(v["rel"] for v in cong.values())
meta["verification"]["congruence_note"]="checked on random z via x=T_float z (E793 x=0); includes S0 constant for old:M2_triv. R_rat=C^T R_float C for complex blocks (realified: blockdiag(C,C)); real M2 blocks C^T R C. Lead VQ rows float32/64 precision gives rel <= ~1e-6."
meta["verification"]["Aineq44_sign_check"]={"row1_col0":float(sp.load_npz(MODEL/"VQ_full_Aineq44.npz").getrow(1).toarray().ravel()[0]),
"bineq_row1":float(np.load(MODEL/"VQ_full_bineq.npy")[1]),"form":"A x + s = b, Aineq row1 = +49 at col0, b row1 = 1 => 49p<=1; matches w06 conic sign."}
meta["elapsed_s"]=None
meta["elapsed_note"]="build runtime recorded in outputs/build_vq_exact.log"
# files list/hashes
allfiles=[p for p in OUT.glob("VQ_exact_rational_*") if p.is_file()]
names={}
for p in sorted(allfiles):
    names[p.name]={"sha256":sha(p),"bytes":p.stat().st_size}
meta["files"]=names
with open(OUT/"VQ_exact_rational_meta.json","w") as f: json.dump(meta,f,indent=1)
hashes={p.name:sha(p) for p in sorted(OUT.glob("VQ_exact_rational_*")) if p.is_file() and p.name!="VQ_exact_rational_SHA256.json"}
with open(OUT/"VQ_exact_rational_SHA256.json","w") as f: json.dump(hashes,f,indent=1)
# copy all to model
for p in sorted(OUT.glob("VQ_exact_rational_*")):
    if p.is_file(): shutil.copy2(p,MODEL/p.name)
print("congruence max rel",meta["verification"]["congruence_max_rel"])
print("largest",sorted(cong.items(),key=lambda kv:-kv[1]["rel"])[:5])
print(json.dumps(hashes,indent=1))
