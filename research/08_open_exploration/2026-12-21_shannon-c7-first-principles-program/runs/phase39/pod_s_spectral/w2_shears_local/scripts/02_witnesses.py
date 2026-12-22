#!/usr/bin/env python3
r"""Phase39 witnesses: validate rank7/hitting823542 for direct best, best Rphi perm, new shear bests."""
import itertools,json,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
import importlib.util
spec=importlib.util.spec_from_file_location('setup36',root/'phase36/pod_s_spectral/w2_n21_shears/scripts/01_setup_bench.py'); S=importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
d=json.load(open(OUT/'01_perm_direct.json')); n12=d['n12best_rows']; n9=S.n9bestR2
coeff=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int64)
def hit(rows):
    A=np.array(rows,dtype=np.int64); V=(coeff@A)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True
    return bool(np.all(ok)),int(np.sum(~ok))
def rows_direct(perm=None):
    base=[list(r)+[0]*9 for r in n12]+[[0]*12+list(r) for r in n9]
    if perm is None: return base
    return [[r[i] for i in perm] for r in base]
out={'coverage':'direct baseline, best Rphi single-swap perm, F bestR2, G bestR2 witnesses; hitting over all7^7-1 nonzero coeffs; rank7'}
# direct baseline
r0=rows_direct(); ok,bad=hit(r0); out['direct_baseline']={'rows_7x21':r0,'rank':T.rank_mod(r0,21),'hitting':ok,'bad':bad,'Dsize':4719,'R2':.050201623218155245,'R_phi':1.1712756751625135,'R_J':-0.015467806187353439,'R_full':.09951800702588764,'Ea':6.342027070757481}; print('direct baseline hit',ok,'rank',out['direct_baseline']['rank'],flush=True)
# best Rphi permutation value: already bestPhi from search; reconstruct
perm=d['direct_n21']['perm_search']['best_Rphi_perm']; rp=rows_direct(perm); okp,badp=hit(rp)
# evaluate permuted D
D12=T.D_kernel(n12,12); D9=T.D_kernel(n9,9); D21=np.empty((len(D12)*len(D9),21),dtype=np.int64); i=0
for a in D12:
    for b in D9: D21[i,:12]=a; D21[i,12:]=b; i+=1
w=S.U1**np.sum(D21!=0,axis=1); rr=S.evald(D21[:,perm],w)
out['direct_bestRphi_perm']={'perm':perm,'rows_7x21':rp,'rank':T.rank_mod(rp,21),'hitting':okp,'bad':badp,'Dsize':rr['Dsize'],'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'Ea':rr['Ea']}; print('direct bestRphi perm',perm,'hit',okp,'R2',rr['R2'],'Rphi',rr['R_phi'],flush=True)
# new keys witnesses
keys={'n12best_n6bestR2':[n12,S.n6best],'n6bestR2_cubed':[S.n6best,S.n6best,S.n6best]}
for nm,bl in keys.items():
    rows18,info=S.build_K18(bl); rec=d['newkeys'][nm]; s=rec['best']['R2']['s']; Phi=[[int(x)%7,0,0] for x in s]
    rows=[list(rows18[i])+Phi[i] for i in range(6)]+[[0]*18+[1,2,3]]
    ok,bad=hit(rows); out[nm+'_bestR2']={'s':s,'Phi':Phi,'rows_7x21':rows,'rank':T.rank_mod(rows,21),'hitting':ok,'bad':bad,**{k:rec['best']['R2'][k] for k in ['Dsize','R2','R_phi','R_J','R_full','Ea']}}
    print(nm,'bestR2 s',s,'hit',ok,'rank',out[nm+'_bestR2']['rank'],'D',rec['best']['R2']['Dsize'],'R2',rec['best']['R2']['R2'],flush=True)
with open(OUT/'03_witnesses.json','w') as f: json.dump(out,f,indent=2)
print('DONE',flush=True)
