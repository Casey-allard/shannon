#!/usr/bin/env python3
import itertools,json,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
n6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64); n9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K12neg=np.array(json.load(open(root/'phase46/pod_s_spectral/w2_K9_mut_shears/outputs/02_verified_negative.json'))['verified_negative_R2']['K12_rows'],dtype=np.int64)
def hit(rows,n):
 co=np.array(list(itertools.product(range(7),repeat=len(rows))),dtype=np.int64); V=(co@np.array(rows,dtype=np.int64))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
def verify(name,rows,vals):
 ok,bad=hit(rows,len(rows[0])); rec={'n':len(rows[0]),'K_rows':[list(map(int,r)) for r in rows],'rank':T.rank_mod([list(map(int,r)) for r in rows],len(rows[0])),'hitting':ok,'bad':bad,**vals}; print(name,'n',rec['n'],'rank',rec['rank'],'hit',ok,'bad',bad,flush=True); return rec
out={}
# n15 product rows
r15=[list(n6[0])+[0]*9,list(n6[1])+[0]*9,[0]*6+list(n9[0]),[0]*6+list(n9[1]),[0]*6+list(n9[2])]
out['n15_product_n6min_n9phi']=verify('n15prod',r15,{'D':451,'R2':.43340627760105077,'R_phi':.7265301954854206,'R_J':None,'R_full':None})
# n18 n9phi^2
r18=[list(n9[0])+[0]*9,list(n9[1])+[0]*9,list(n9[2])+[0]*9,[0]*9+list(n9[0]),[0]*9+list(n9[1]),[0]*9+list(n9[2])]
out['n18_n9phi_squared']=verify('n18n9sq',r18,{'D':1681,'R2':.5229029753030008,'R_phi':.8593655822778619})
# n15 shear of negative n12 for best Rphi s=[5,2,0,3] and best R2 s=[0,0,0,2]
for lab,s in [('n15_neg12_bestRphi',[5,2,0,3]),('n15_neg12_bestR2',[0,0,0,2])]:
 Phi=[[int(x),0,0] for x in s]; rows=[list(K12neg[i])+Phi[i] for i in range(4)]+[[0]*12+[1,2,3]]
 vals={'s':s}
 if lab.endswith('bestRphi'): vals.update({'D':609,'R2':0.12950665812836526,'R_phi':0.7709314767377458,'R_J':0.007169092948081435,'R_full':-0.3607250401643731})
 else: vals.update({'D':523,'R2':-0.014817757157220779,'R_phi':0.841804708941229,'R_J':-0.08303055841054974,'R_full':-0.20702489368318222})
 out[lab]=verify(lab,rows,vals)
json.dump(out,open(OUT/'02_witnesses.json','w'),indent=2); print('DONE')
