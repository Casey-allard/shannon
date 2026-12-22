#!/usr/bin/env python3
r"""Phase36 search n21 shears s∈F7^6 for K18 block candidates."""
import itertools,json,math,sys,time,importlib.util
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
spec=importlib.util.spec_from_file_location('setup',HERE/'01_setup_bench.py'); S=importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
P=7; rng=np.random.default_rng(20261235)
# define K18 candidates using setup symbols
K18s={
 'n9bestR2_x2':[S.n9bestR2,S.n9bestR2],
 'n6bestR2_n9bestRphi_line':[S.n6best,S.n9bestRphi,[S.L3]],
 'n9bestR2_n9bestRphi':[S.n9bestR2,S.n9bestRphi],
 'n6bestR2_n9bestR2_line':[S.n6best,S.n9bestR2,[S.L3]],
 'n9leadK6line_x_n9Kstarline':[S.K9_leadK6plusline,S.K9_Kstar],
}
out={'setup':'s_i=phi_i.v; all shears hitting; numpy D-trie n21; Dsize grows with s','keys':{}}
budget={'n9bestR2_x2':200,'n6bestR2_n9bestRphi_line':120,'n9bestR2_n9bestRphi':40,'n6bestR2_n9bestR2_line':40,'n9leadK6line_x_n9Kstarline':40}
for nm,bl in K18s.items():
    rows,info=S.build_K18(bl); cache={}; evalcnt=[0]; t0=time.time()
    def ev(s):
        st=tuple(int(x)%P for x in s)
        if st in cache: return cache[st]
        d,w=S.make_D(rows,info,st)
        if d is None: r={'valid':False}; cache[st]=r; return r
        r=S.evald(d,w); r['valid']=True; r['s']=list(st); cache[st]=r; evalcnt[0]+=1; return r
    r0=ev([0]*6); print('KEY',nm,'baseline R2',r0['R2'],'Rphi',r0['R_phi'],'D',r0['Dsize'],flush=True)
    best={'R2':(r0['R2'],r0['s']),'R_phi':(r0['R_phi'],r0['s']),'R_J':(r0['R_J'],r0['s']),'R_full':(r0['R_full'],r0['s'])}
    def consider(r):
        if not r.get('valid'): return
        for k in best:
            if r[k]<best[k][0]: best[k]=(r[k],r['s'])
    # sparse support<=1
    for j in range(6):
        for v in range(P):
            if v==0: continue
            s=[0]*6; s[j]=v; consider(ev(s))
    print(' sparse1 done evals',evalcnt,'bestR2',best['R2'],'bestPhi',best['R_phi'],'sec',round(time.time()-t0,1),flush=True)
    # random
    for _ in range(budget[nm]):
        consider(ev(rng.integers(0,P,size=6).tolist()))
    print(' random done evals',evalcnt,'bestR2',best['R2'],'bestPhi',best['R_phi'],'sec',round(time.time()-t0,1),flush=True)
    # hillclimb R2 and Rphi (single-coordinate s changes), from baseline and best
    def hill(start,obj,maxsteps=5):
        s=list(start); r=ev(s); cur=r[obj]
        for step in range(maxsteps):
            bv=(cur,None,None)
            for j in range(6):
                for v in range(P):
                    if v==s[j]: continue
                    s2=s[:]; s2[j]=v; r2=ev(s2)
                    if r2.get('valid') and r2[obj]<bv[0]-1e-13: bv=(r2[obj],s2,r2)
            if bv[1] is None: break
            cur,s,r=bv; consider(r)
        return cur,s
    h2=hill(r0['s'],'R2'); hp=hill(best['R_phi'][1],'R_phi'); h2b=hill(best['R2'][1],'R2')
    print(' hill done evals',evalcnt,'bestR2',best['R2'],'bestPhi',best['R_phi'],'h2',h2[0],'hp',hp[0],'sec',round(time.time()-t0,1),flush=True)
    rec={'rows18':rows,'baseline':{k:r0[k] for k in ['Dsize','R2','R_phi','R_J','R_full','Ea','C_full','target']},'best':{},'evals':evalcnt[0],'seconds':round(time.time()-t0,1)}
    for k in best:
        rr=ev(best[k][1]); rec['best'][k]={'s':best[k][1],'value':best[k][0],**{x:rr[x] for x in ['Dsize','R2','R_phi','R_J','R_full','Ea','C_full','target']}}
    out['keys'][nm]=rec
    with open(OUT/'02_search_shears.json','w') as f: json.dump(out,f,indent=2)
print('DONE',flush=True)
