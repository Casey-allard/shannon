#!/usr/bin/env python3
"""Deduplicate witness fibers up to translation; test if any known independent
set translate (or any fiber-class translate) fits inside each unique allowed
mask of the 134753 witness.  A fit of size>current fiber size is an immediate
valid single-coset improvement."""
from pathlib import Path
import json,time,sys
import numpy as np
RD=Path(__file__).resolve().parent
N=16807; POW=np.array([7**k for k in range(5)],dtype=np.int64)
def dec(idx): return np.stack([(idx//(7**k))%7 for k in range(5)],axis=-1)
def enc(d): return (np.asarray(d,dtype=np.int64)*POW).sum(axis=-1)
z=np.load(RD/'structure_data.npz')
used=z['used']; counts=z['counts']; offs=z['fiber_offs']; flat=z['fiber_flat']; allowed=np.unpackbits(z['allowed_packed'],axis=1).astype(bool)[:,:N]
# unique allowed masks
mask_groups={}
for i in range(len(used)):
    key=allowed[i].tobytes()
    mask_groups.setdefault(key,[]).append(i)
print('unique allowed masks',len(mask_groups),'group sizes',sorted([len(v) for v in mask_groups.values()],reverse=True))
mask_list=[]; mask_info=[]
for key,idxs in mask_groups.items():
    m=np.frombuffer(key,dtype=bool).copy()
    mid=len(mask_list); mask_list.append(m)
    fs=counts[idxs[0]]
    mask_info.append({'mask_id':mid,'n_cosets':len(idxs),'fiber_size':int(fs),'allowed_size':int(m.sum()),'coset_indices':[int(x) for x in idxs[:10]],'all_idxs':[int(x) for x in idxs]})
    print(' mask',mid,'n',len(idxs),'fsize',int(fs),'allowed',int(m.sum()))
# dedupe fibers up to translation
def norm_translation(fib):
    d=dec(fib); c=d[0]; nd=enc((d-c)%7); return tuple(sorted(int(x) for x in nd))
classes={}
for i in range(len(used)):
    fib=flat[offs[i]:offs[i+1]]
    key=(len(fib),norm_translation(fib))
    if key not in classes: classes[key]={'size':len(fib),'rep':fib.copy(),'count':0,'coset_i':[]}
    classes[key]['count']+=1; classes[key]['coset_i'].append(i)
print('unique fiber translation classes:',len(classes))
for (sz,_),v in sorted(classes.items()):
    print('  class size',sz,'count',v['count'],'first coset',int(used[v['coset_i'][0]]))
# canonical prior sets as extra candidates
with open(RD/'inputs/prior_w09_base_data.json') as f: bd=json.load(f)
extra={}
for name in ['canonical_PS_I5','B5','X05','XH5','XV5','X5']:
    pts=enc(np.asarray(bd[name],dtype=np.int64))
    extra[name]=pts
    print('canonical',name,len(pts))
cands=[]
for (sz,key),v in sorted(classes.items()):
    cands.append((f'fiber_class_sz{sz}_n{v["count"]}',v['rep']))
for name,pts in extra.items():
    cands.append(('canon_'+name,pts))
# dedupe candidate sets up to translation as well to avoid repeats
seen={}
cand2=[]
for name,pts in cands:
    key=(len(pts),norm_translation(pts))
    if key in seen: continue
    seen[key]=name; cand2.append((name,pts))
print('unique candidate sets up to translation:',len(cand2))
# test each candidate translate against each mask if size>mask fiber_size
results=[]
t0=time.time()
for mid,m in enumerate(mask_list):
    k=mask_info[mid]['fiber_size']
    # skip full-grid mask for now (isolated 367 cosets) - test only large but <full allowed
    for name,pts in cand2:
        if len(pts)<=k: continue
        pts_d=dec(pts)
        # all shifts; chunk 1024
        good=[]
        batch=1024
        for st in range(0,N,batch):
            shifts=np.arange(st,min(st+batch,N))
            sh=dec(shifts)  # (b,5)
            idx=enc((pts_d[None,:,:]+sh[:,None,:])%7) # (b,len,5?) careful enc returns shape (b,len)
            hit=m[idx]
            ok=np.flatnonzero(hit.all(axis=1))
            if ok.size: good.extend((st+ok).tolist())
        if good:
            results.append({'mask_id':mid,'fiber_size':k,'allowed_size':int(m.sum()),'candidate':name,'candidate_size':len(pts),'num_translations_fitting':len(good),'first_shifts':good[:10]})
            print('FIT mask',mid,'k',k,'candidate',name,'size',len(pts),'translations',len(good))
    print('mask',mid,'done at',round(time.time()-t0,1),flush=True)
with open(RD/'translation_fit_results.json','w') as f: json.dump({'mask_info':mask_info,'candidates':[n for n,_ in cand2],'fits':results,'seconds':round(time.time()-t0,2)},f,indent=1)
print('total fits',len(results),'seconds',round(time.time()-t0,2))
