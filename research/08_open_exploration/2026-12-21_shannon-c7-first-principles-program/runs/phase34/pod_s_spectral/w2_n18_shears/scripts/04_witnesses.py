#!/usr/bin/env python3
r"""Build full 6x18 witness matrices for best R2/Rphi per K15 key and verify rank/hitting."""
import itertools,json,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
sys.path.insert(0,str(HERE.parents[3]/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
d=json.load(open(OUT/'03_search_shears.json'))
def build_rows(rec,s):
    r6=rec['rows6']; r9=rec['rows9']; basis=[]
    for r in r6: basis.append(list(r)+[0]*9)
    for r in r9: basis.append([0]*6+list(r))
    Phi=[[int(x)%7,0,0] for x in s]
    rows=[basis[i]+Phi[i] for i in range(5)]+[[0]*15+[1,2,3]]
    return rows,Phi
def hit_vec(rows):
    coeff=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int64); rows=np.array(rows,dtype=np.int64)
    V=(coeff@rows)%7
    ok=np.any((V==3)|(V==4),axis=1)
    # exclude zero vector
    ok[0]=True
    return bool(np.all(ok)), int(np.sum(~ok))
out={'method':'full6x18 rows generated from K15 basis (v_i | phi_i) i=1..5 plus (0_15|(1,2,3)); phi_i=(s_i,0,0); s_i=phi_i.v, v=(1,1,6)','keys':{}}
for nm,k in d['keys'].items():
    out['keys'][nm]={}
    for lab in ['best_R2','best_Rphi','best_Rfull','best_RJ']:
        s=k[lab]['s']; rows,Phi=build_rows(k,s); ok,bad=hit_vec(rows)
        rec={'s':s,'Phi':Phi,'rows_6x18':rows,'rank':T.rank_mod(rows,18),'hitting':ok,'hitting_bad_coeffs':bad,
             'Dsize':k[lab]['Dsize'],'R2':k[lab]['R2'],'R_phi':k[lab]['R_phi'],'R_J':k[lab]['R_J'],'R_full':k[lab]['R_full'],'Ea':k[lab]['Ea'],'C_full':k[lab]['C_full'],'target':k[lab]['target']}
        out['keys'][nm][lab]=rec
        print(nm,lab,'s',s,'rank',rec['rank'],'hitting',ok,'D',rec['Dsize'],'R2',rec['R2'],'Rphi',rec['R_phi'],flush=True)
with open(OUT/'04_witnesses.json','w') as f: json.dump(out,f,indent=2)
print('DONE')
