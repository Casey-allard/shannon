#!/usr/bin/env python3
r"""Phase39: validate n12bestR2; n21 direct best n12bestR2+n9bestR2 coordinate-permutation
hillclimb; new K18 keys F=n12bestR2+n6bestR2, G=n6best^3 sheared to n21."""
import itertools,json,math,sys,time,importlib.util
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
spec=importlib.util.spec_from_file_location('setup36',root/'phase36/pod_s_spectral/w2_n21_shears/scripts/01_setup_bench.py'); S=importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
P=7
Kstar_ordered=[[0,2,3,1,1,0],[1,5,3,2,0,2]]
base=[Kstar_ordered[0]+[0]*6,Kstar_ordered[1]+[0]*6,[0]*6+Kstar_ordered[0],[0]*6+Kstar_ordered[1]]
order=[6,9,7,0,8,3,4,5,2,11,10,1]
n12best=[[r[i] for i in order] for r in base]
D12=T.D_kernel(n12best,12); ev12=T.eval_D(D12); print('n12best validate D',len(D12),'R2',ev12['R2'],'Rphi',ev12['R_phi'],'RJ',ev12['R_J'],flush=True)
n9best=S.n9bestR2; D9=T.D_kernel(n9best,9); ev9=T.eval_D(D9)
# direct n21 n12best x n9best
D12a=np.array(D12,dtype=np.int64); D9a=np.array(D9,dtype=np.int64)
D21=np.empty((len(D12a)*len(D9a),21),dtype=np.int64)
rows=[]; i=0
for a in D12a:
    for b in D9a:
        D21[i,:12]=a; D21[i,12:]=b; i+=1
wt=np.sum(D21!=0,axis=1); w=S.U1**wt
r0=S.evald(D21,w); print('direct baseline D',len(D21),'R2',r0['R2'],'Rphi',r0['R_phi'],'RJ',r0['R_J'],'Rfull',r0['R_full'],'Ea',r0['Ea'],flush=True)
out={'n12best_rows':n12best,'n12_validate':{k:ev12[k] for k in ['Dsize','R2','R_phi','R_J']},'direct_n21':{'D':len(D21),'baseline':{k:r0[k] for k in ['R2','R_phi','R_J','R_full','Ea','C_full','target']}}}
# permutation hillclimb on direct K: objective R2, swaps; track best phi too
perm=list(range(21)); cur=r0; bestR2=(r0['R2'],perm[:]); bestPhi=(r0['R_phi'],perm[:]); evals=1; t0=time.time()
# first evaluate all swaps greedy up to 4 improving steps or time 45s
for step in range(4):
    if time.time()-t0>45: break
    best=(cur['R2'],None,None)
    for a in range(21):
        for b in range(a+1,21):
            pp=perm[:]; pp[a],pp[b]=pp[b],pp[a]; rr=S.evald(D21[:,pp],w); evals+=1
            if rr['R2']<best[0]-1e-14: best=(rr['R2'],pp,rr)
            if rr['R_phi']<bestPhi[0]: bestPhi=(rr['R_phi'],pp[:])
    if best[1] is None: break
    perm=best[1]; cur=best[2]
    if cur['R2']<bestR2[0]: bestR2=(cur['R2'],perm[:])
    print('perm step',step,'R2',cur['R2'],'Rphi',cur['R_phi'],'evals',evals,'sec',round(time.time()-t0,1),flush=True)
out['direct_n21']['perm_search']={'evals':evals,'best_R2':bestR2[0],'best_R2_perm':bestR2[1],'best_Rphi_seen':bestPhi[0],'best_Rphi_perm':bestPhi[1],'final_R2':cur['R2'],'final_Rphi':cur['R_phi'],'final_RJ':cur['R_J'],'final_Rfull':cur['R_full'],'final_Ea':cur['Ea'],'final_D':cur['Dsize'],'seconds':round(time.time()-t0,1)}
json.dump(out,open(OUT/'01_perm_direct.json','w'),indent=2)
# new K18 keys F,G via phase36 block evaluator
rng=np.random.default_rng(20261239)
keys={'n12best_n6bestR2':[n12best,S.n6best],'n6bestR2_cubed':[S.n6best,S.n6best,S.n6best]}
out['newkeys']={}
for nm,bl in keys.items():
    t1=time.time(); rows,info=S.build_K18(bl); cache={}; evalc=[0]
    def ev(s):
        st=tuple(int(x)%P for x in s)
        if st in cache: return cache[st]
        d,w2=S.make_D(rows,info,st)
        if d is None: r={'valid':False}; cache[st]=r; return r
        rr=S.evald(d,w2); rr['valid']=True; rr['s']=list(st); cache[st]=rr; evalc[0]+=1; return rr
    r0k=ev([0]*6); print('KEY',nm,'D',r0k['Dsize'],'R2',r0k['R2'],'Rphi',r0k['R_phi'],flush=True)
    best={'R2':(r0k['R2'],r0k['s']),'R_phi':(r0k['R_phi'],r0k['s']),'R_J':(r0k['R_J'],r0k['s']),'R_full':(r0k['R_full'],r0k['s'])}
    def consider(r):
        if not r.get('valid'): return
        for k in best:
            if r[k]<best[k][0]: best[k]=(r[k],r['s'])
    for j in range(6):
        for v in range(1,P):
            s=[0]*6; s[j]=v; consider(ev(s))
    for _ in range(35): consider(ev(rng.integers(0,P,size=6).tolist()))
    # one-step hillclimb on R2 and Rphi from best
    for obj in ['R2','R_phi']:
        s=list(best[obj][1]); cur=ev(s)[obj]
        for step in range(3):
            b=(cur,None,None)
            for j in range(6):
                for v in range(P):
                    if v==s[j]: continue
                    s2=s[:]; s2[j]=v; rr=ev(s2)
                    if rr.get('valid') and rr[obj]<b[0]-1e-14: b=(rr[obj],s2,rr)
            if b[1] is None: break
            cur,s,rr=b; consider(rr)
    rec={'baseline':{k:r0k[k] for k in ['Dsize','R2','R_phi','R_J','R_full','Ea','C_full','target']},'best':{}}
    for k in best:
        rr=ev(best[k][1]); rec['best'][k]={'s':best[k][1],'value':best[k][0],**{x:rr[x] for x in ['Dsize','R2','R_phi','R_J','R_full','Ea','C_full','target']}}
    rec['evals']=evalc[0]; rec['seconds']=round(time.time()-t1,1); out['newkeys'][nm]=rec
    print(' newkey done',nm,'bestR2',best['R2'],'bestPhi',best['R_phi'],'evals',evalc[0],'sec',rec['seconds'],flush=True)
    with open(OUT/'02_newkeys.json','w') as f: json.dump(out,f,indent=2)
    with open(OUT/'01_perm_direct.json','w') as f: json.dump(out,open(OUT/'01_perm_direct.json').read(),indent=2) if False else json.dump(out,f,indent=2)
print('DONE',flush=True)
