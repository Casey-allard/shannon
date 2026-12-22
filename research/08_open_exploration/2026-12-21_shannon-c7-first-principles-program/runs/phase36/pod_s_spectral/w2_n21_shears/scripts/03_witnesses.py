#!/usr/bin/env python3
r"""Build full7x21 witness rows/φ for Phase36 best shears, verify rank7 and hitting over all7^7-1."""
import itertools,json,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
sys.path.insert(0,str(HERE.parents[3]/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
d=json.load(open(OUT/'02_search_shears.json'))
coeff=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int64)
def build(rows18,s):
    Phi=[[int(x)%7,0,0] for x in s]
    rows=[list(rows18[i])+Phi[i] for i in range(6)]+[[0]*18+[1,2,3]]
    return rows,Phi
def hit_vec(rows):
    A=np.array(rows,dtype=np.int64); V=(coeff@A)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True
    return bool(np.all(ok)),int(np.sum(~ok))
out={'method':'rows (v_i|phi_i) i=1..6 from K18 basis rows + (0_18|(1,2,3)); phi_i=(s_i,0,0); s_i=phi_i.v; all shears hitting','keys':{}}
for nm,k in d['keys'].items():
    out['keys'][nm]={}
    for lab in ['baseline','best']:
        if lab=='baseline':
            s=[0]*6; val={x:k['baseline'][x] for x in ['Dsize','R2','R_phi','R_J','R_full','Ea','C_full','target']}; val['s']=s
        else:
            # store each objective witness
            for obj in ['R2','R_phi','R_J','R_full']:
                b=k['best'][obj]; s=b['s']; rows,Phi=build(k['rows18'],s); ok,bad=hit_vec(rows)
                out['keys'][nm]['best_'+obj]={'s':s,'Phi':Phi,'rows_7x21':rows,'rank':T.rank_mod(rows,21),'hitting':ok,'bad_coeffs':bad,**{x:b[x] for x in ['Dsize','R2','R_phi','R_J','R_full','Ea','C_full','target']}}
                print(nm,obj,'s',s,'D',b['Dsize'],'R2',b['R2'],'Rphi',b['R_phi'],'rank',T.rank_mod(rows,21),'hit',ok,flush=True)
            continue
        rows,Phi=build(k['rows18'],s); ok,bad=hit_vec(rows)
        out['keys'][nm]['baseline']={'s':s,'Phi':Phi,'rows_7x21':rows,'rank':T.rank_mod(rows,21),'hitting':ok,'bad_coeffs':bad,**val}
        print(nm,'baseline','D',val['Dsize'],'R2',val['R2'],'Rphi',val['R_phi'],'rank',T.rank_mod(rows,21),'hit',ok,flush=True)
with open(OUT/'03_witnesses.json','w') as f: json.dump(out,f,indent=2)
print('DONE')
