#!/usr/bin/env python3
r"""Phase34 search n18 shears over s=(phi_i.v)∈F7^5 for four K15 split bases.
Depends only on s because D3L={0,±v}; all shears hitting. Search sparse/random/
hillclimb; save witnesses full6x18."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
import importlib.util
spec=importlib.util.spec_from_file_location('np_eval',HERE/'02_np_eval.py'); N=importlib.util.module_from_spec(spec); spec.loader.exec_module(N)
P=7; U1=N.U1; LN=N.LN
out={'notes':'s_i=phi_i.v (v=(1,1,6)); D18 depends only on s; phi_i=(s_i,0,0) realizes; all shears hitting (t!=0 tL hits last3; t=0 K15 hits).','keys':{}}
def run_key(nm,rows6,rows9,rng):
    S6,S9,W6,W9,*_=N.build(rows6,rows9); cache={}; evals=0
    def ev(s):
        nonlocal evals
        st=tuple(int(x)%P for x in s)
        if st in cache: return cache[st]
        d,w,c=N.make_D_arrays(S6,S9,st)
        if d is None: r={'valid':False}; cache[st]=r; return r
        r=N.evald(d,w); r['valid']=True; r['s']=list(st); r['counts']=c; r['Phi']=[[int(x)%P,0,0] for x in st]; evals+=1; cache[st]=r; return r
    t0=time.time(); r0=ev([0,0,0,0,0]); print(nm,'baseline R2',r0['R2'],'Rphi',r0['R_phi'],'D',r0['Dsize'],flush=True)
    bestR2=(r0['R2'],r0['s']); bestPhi=(r0['R_phi'],r0['s']); bestfull=(r0['R_full'],r0['s']); bestRJ=(r0['R_J'],r0['s'])
    def consider(r):
        nonlocal bestR2,bestPhi,bestfull,bestRJ
        if not r.get('valid'): return
        if r['R2']<bestR2[0]: bestR2=(r['R2'],r['s'])
        if r['R_phi']<bestPhi[0]: bestPhi=(r['R_phi'],r['s'])
        if r['R_full']<bestfull[0]: bestfull=(r['R_full'],r['s'])
        if r['R_J']<bestRJ[0]: bestRJ=(r['R_J'],r['s'])
    # sparse support<=2
    sparse=set()
    for k in range(0,3):
        for pos in itertools.combinations(range(5),k):
            for vals in itertools.product(range(P),repeat=k):
                s=[0]*5
                for pp,vv in zip(pos,vals): s[pp]=vv
                if any(s): sparse.add(tuple(s))
    for s in sparse: consider(ev(s))
    print(' sparse done',len(sparse),'evals',evals,'bestR2',bestR2,'sec',round(time.time()-t0,1),flush=True)
    # random sample
    Nrand=600
    for _ in range(Nrand):
        s=rng.integers(0,P,size=5).tolist(); consider(ev(s))
    print(' random done',Nrand,'evals',evals,'bestR2',bestR2,'bestPhi',bestPhi,'sec',round(time.time()-t0,1),flush=True)
    # hillclimb R2 from baseline and best; single-coordinate changes
    def hill(start,obj='R2',maxsteps=12):
        nonlocal bestR2,bestPhi,bestfull,bestRJ
        s=list(start); r=ev(s); cur=r[obj]
        for step in range(maxsteps):
            best=(cur,None,None)
            for j in range(5):
                for vv in range(P):
                    if vv==s[j]: continue
                    s2=s[:]; s2[j]=vv; r2=ev(s2)
                    if r2.get('valid') and r2[obj]<best[0]-1e-14: best=(r2[obj],s2,r2)
            if best[1] is None: break
            cur,s,r=best; consider(r)
        return cur,s
    h2=hill(r0['s'],'R2'); hp=hill(bestPhi[1],'R_phi'); h2b=hill(bestR2[1],'R2')
    print(' hill done evals',evals,'bestR2',bestR2,'bestPhi',bestPhi,'hill2',h2[0],'hillp',hp[0],'sec',round(time.time()-t0,1),flush=True)
    rec={'rows6':rows6,'rows9':rows9,'baseline':r0,'best_R2':{'value':bestR2[0],'s':bestR2[1]},'best_Rphi':{'value':bestPhi[0],'s':bestPhi[1]},'best_Rfull':{'value':bestfull[0],'s':bestfull[1]},'best_RJ':{'value':bestRJ[0],'s':bestRJ[1]},'evals':evals,'cache_size':len(cache),'seconds':round(time.time()-t0,1),'hill':{'R2':h2,'Rphi':hp,'R2_from_best':h2b}}
    # attach witness records
    for k in ['best_R2','best_Rphi','best_Rfull','best_RJ']:
        rr=ev(rec[k]['s']); rec[k].update({kk:rr[kk] for kk in ['Dsize','R_J','R2','R_phi','R_full','Ea','C_full','target','counts','Phi']})
    out['keys'][nm]=rec
    with open(OUT/'03_search_shears.json','w') as f: json.dump(out,f,indent=2)
    return rec
rng=np.random.default_rng(20261234)
# keys: mapped explicitly
keys={'n6bestR2_n9bestR2':([N.v6best1,N.v6best2],N.n9bestR2),'n6bestR2_n9bestRphi':([N.v6best1,N.v6best2],N.n9bestRphi),'n6lead_n9bestR2':([N.v6lead1,N.v6lead2],N.n9bestR2),'n6lead_n9bestRphi':([N.v6lead1,N.v6lead2],N.n9bestRphi)}
for nm,(r6,r9) in keys.items(): run_key(nm,r6,r9,rng)
print('DONE',flush=True)
