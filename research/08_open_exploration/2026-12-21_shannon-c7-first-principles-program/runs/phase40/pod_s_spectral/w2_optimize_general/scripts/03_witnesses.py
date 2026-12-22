#!/usr/bin/env python3
import itertools,json,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
ex=json.load(open(root/'phase39/pod_s_spectral/w1_general_covers/outputs/01_explore_greedy.json')); chosen=np.array(ex['chosen'],dtype=int)
G=np.zeros((7,21),dtype=int); G[:,:7]=np.eye(7,dtype=int); G[:,7:]=chosen.T%7
rec=json.load(open(OUT/'02_best_swaps_recovered.json'))
coeff=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int64)
out={'original_G':G.tolist(),'note':'perm new[j]=old[perm[j]]; hitting invariant; verified all823542 nonzero'}
for lab in ['best_R2','best_Rphi']:
    perm=rec[lab]['perm']; rows=[[int(G[i,p]) for p in perm] for i in range(7)]; A=np.array(rows,dtype=np.int64)
    V=(coeff@A)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; bad=int(np.sum(~ok))
    out[lab]={'perm':perm,'rows_7x21':rows,'rank':T.rank_mod(rows,21),'hitting':bool(bad==0),'bad_nonzero':bad,'values':rec[lab]}
    print(lab,'rank',out[lab]['rank'],'bad',bad,'R2',rec[lab]['value'],flush=True)
json.dump(out,open(OUT/'03_witnesses.json','w'),indent=2); print('DONE')
