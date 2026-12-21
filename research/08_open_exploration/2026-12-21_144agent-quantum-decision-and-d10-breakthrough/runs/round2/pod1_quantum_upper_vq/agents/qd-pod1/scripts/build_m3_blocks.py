#!/usr/bin/env python3
"""Round-2 lead: build symmetry-reduced rows of the VALID M3 Gram localizer
  M3 = Gram{ H w, B_0(Q0) w, V_Q w } = [[HH,HA,HA_V],[HA*,AA,AA],[HA_V*,AA,AA_V]]
for w in the H0-adapted basis Q (10 blocks).  M3 is a principal compression of the
full channel Gram Gram{Hw,B_0w,...,B_{m-1}w}, hence valid for every protocol.
All entries are entries of the realified K_0 block or V_Q block, so each new svec row
is a scalar multiple of a single existing svec row (A=-R convention preserved)."""
import json, time
from pathlib import Path
import numpy as np, scipy.sparse as sp

HERE=Path(__file__).resolve().parents[1]  # agents/qd-pod1
MODEL=HERE.parents[1]/"model"
A=sp.load_npz(MODEL/"VQ_full_Apsd_rowmajor.npz").tocsr()
dims=np.load(MODEL/"VQ_psd_dims.npy").tolist()
labels=json.loads((MODEL/"VQ_psd_labels.json").read_text())["labels"]
starts=np.concatenate([[0],np.cumsum([d*(d+1)//2 for d in dims])]).astype(np.int64)

def rm_idx(d,i,j):
    if i>j: i,j=j,i
    return i*d - i*(i-1)//2 + (j-i)

def build_block(k):
    d=dims[12+k]; b=d//4; nc=2*b
    k0=12+k; kv=22+k
    assert dims[kv]==d and labels[k0].startswith("clique_K:") and labels[kv].startswith("VQ:")
    # source global offsets for svec rows of K0 block and VQ block
    offK=starts[k0]; offV=starts[kv]
    # map (p,q) block -> (family, entry type Re/Im, i, j, sign) for P[p,q][a,c]
    def comp_entry(p,q,a,c,im):
        # returns family ('K'/'V'), realified-matrix indices (ri,rj), sign
        if (p,q)==(0,0): fam,i,j='K', (a if not im else nc+a), c
        elif (p,q)==(0,1): fam,i,j='K', (a if not im else nc+a), b+c
        elif (p,q)==(1,1): fam,i,j='K', (b+a if not im else nc+b+a), b+c
        elif (p,q)==(0,2): fam,i,j='V', (a if not im else nc+a), b+c
        elif (p,q)==(2,2): fam,i,j='V', (b+a if not im else nc+b+a), b+c
        elif (p,q)==(1,2) or (p,q)==(2,1): fam,i,j='K', (b+a if not im else nc+b+a), b+c   # AA
        elif (p,q)==(1,0): # HA^dagger: Re HA[c,a], Im -Im HA[c,a]
            fam,i,j='K', (c if not im else nc+c), b+a; return fam,i,j,(-1.0 if im else 1.0)
        elif (p,q)==(2,0): # HA_V^dagger
            fam,i,j='V', (c if not im else nc+c), b+a; return fam,i,j,(-1.0 if im else 1.0)
        else: raise ValueError((p,q))
        return fam,i,j,1.0
    D3=6*b
    src_global=[]; scales=[]
    for I in range(D3):
        for J in range(I,D3):
            if I<3*b and J<3*b:
                rr,cc=I,J; im=False; sgn=1.0
            elif I<3*b and J>=3*b:
                rr,cc=I,J-3*b; im=True; sgn=-1.0
            else:
                rr,cc=I-3*b,J-3*b; im=False; sgn=1.0
            p,q=rr//b,cc//b; a,c=rr%b,cc%b
            fam,ri,rj,s2=comp_entry(p,q,a,c,im)
            r=rm_idx(d,ri,rj)
            src_global.append((offK if fam=='K' else offV)+r)
            fac=np.sqrt(2.0) if I!=J else 1.0
            coef=(1.0/np.sqrt(2.0)) if ri!=rj else 1.0
            scales.append(float(fac*sgn*s2*coef))
    rows_per=len(src_global); assert rows_per==D3*(D3+1)//2
    return np.array(src_global,dtype=np.int64), np.array(scales,dtype=np.float64), D3

all_src=[]; all_sc=[]; new_dims=[]; new_labels=[]; base=0
for k in range(10):
    src,sc,D3=build_block(k)
    all_src.append(src); all_sc.append(sc); new_dims.append(D3)
    new_labels.append("M3:"+labels[22+k].split(":",1)[1])
    print("M3 block",new_labels[-1],"dim",D3,"rows",len(src),flush=True)
all_src=np.concatenate(all_src); all_sc=np.concatenate(all_sc)
M=len(all_src)
t0=time.time()
A_M3=(sp.diags(all_sc) @ A[all_src,:]).tocsr(); A_M3.eliminate_zeros()
print("A_M3",A_M3.shape,"nnz",A_M3.nnz,"build t",round(time.time()-t0,1),flush=True)
sp.save_npz(MODEL/"VQM3_full_A_M3_rowmajor.npz",A_M3)
np.save(MODEL/"VQM3_M3_dims.npy",np.array(new_dims,dtype=np.int64))
( MODEL/"VQM3_M3_meta.json").write_text(json.dumps({"labels":new_labels,"dims":new_dims,"rows_per_block":[d*(d+1)//2 for d in new_dims],"total_rows":int(M),
   "construction":"M3=Gram{Hw,B_0(Q0)w,V_Q w} in the same H0 basis Q as clique_K/VQ blocks; each svec row is a scaled copy of a clique_K or VQ svec row; A=-R convention.","A_M3_nnz":int(A_M3.nnz)},indent=1))
# validate at corrected SCS x: slack=-A_M3 x should be svec(M3_real) with min eigs matching m3_gram_probe
x=np.asarray(np.load(HERE/"outputs/scs_corrF1_xy.npz")["x"]).ravel()
res={}
for k in range(10):
    d=new_dims[k]; v=-(A_M3[sum(new_dims[:k])*(0):0]).toarray() if False else None
# compute block slices
offs=np.concatenate([[0],np.cumsum([d*(d+1)//2 for d in new_dims])]).astype(int)
out={}
for k in range(10):
    d=new_dims[k]; v=-(A_M3[offs[k]:offs[k+1],:]@x)
    Mx=np.zeros((d,d)); r=0
    for i in range(d):
        for j in range(i,d):
            val=v[r]/np.sqrt(2.0) if i!=j else v[r]; Mx[i,j]=val; Mx[j,i]=val; r+=1
    ev=np.linalg.eigvalsh(Mx); out[new_labels[k]]={"min":float(ev[0]),"max":float(ev[-1]),"nneg":int(np.sum(ev<-1e-7))}
    print(" validate",new_labels[k],"min",ev[0],"max",ev[-1])
(MODEL/"VQM3_validation_at_corrF1.json").write_text(json.dumps({"at_x":"scs_corrF1_xy","blocks":out},indent=1))
# also combined dims/labels for convenience
np.save(MODEL/"VQM3_psd_dims.npy",np.array(dims+new_dims,dtype=np.int64))
( MODEL/"VQM3_psd_labels.json").write_text(json.dumps({"labels":labels+new_labels,"dims":dims+new_dims,"n_blocks":len(dims)+10,"vq3_blocks":10,"rowmajor":"upper-tri sqrt2 realified","total_rows":int(sum(d*(d+1)//2 for d in dims+new_dims))},indent=1))
print("saved M3 additions")
