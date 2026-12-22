#!/usr/bin/env python3
import itertools,json,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
d=json.load(open(OUT/'01_partial.json'))
n6=[[0,1,0,1,2,3],[1,2,2,0,5,3]]; n9=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
Kstar_ordered=[[0,2,3,1,1,0],[1,5,3,2,0,2]]; base=[Kstar_ordered[0]+[0]*6,Kstar_ordered[1]+[0]*6,[0]*6+Kstar_ordered[0],[0]*6+Kstar_ordered[1]]; order=[6,9,7,0,8,3,4,5,2,11,10,1]
n12=[[r[i] for i in order] for r in base]
coeff=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int64)
def hit(rows):
 A=np.array(rows,dtype=np.int64); V=(coeff@A)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(np.all(ok)),int(np.sum(~ok))
out={'baseline_values':'direct base D429 R2 .028246190992527342; not beaten by family(a) or direct order-single-swaps'}
# direct base
rows0=[n6[0]+[0]*9,n6[1]+[0]*9,[0]*6+n9[0],[0]*6+n9[1],[0]*6+n9[2]]; ok,bad=hit(rows0); out['direct_base']={'rows_5x15':rows0,'rank':T.rank_mod(rows0,15),'hitting':ok,'bad':bad,'D':429,'R2':0.028246190992527342,'R_phi':0.8438536249769721,'R_J':-0.032391485443098667,'R_full':0.051346895947340876}
# direct best Rphi perm witness
perm=d['direct_perm']['best_Rphi_perm']; rowsp=[[r[i] for i in perm] for r in rows0]; okp,badp=hit(rowsp); out['direct_bestRphi_perm']={'perm':perm,'rows_5x15':rowsp,'rank':T.rank_mod(rowsp,15),'hitting':okp,'bad':badp,'D':429,'R2':0.24520461342836786,'R_phi':0.7962926500708414}
# shear witnesses
for lab,s in [('best_R2',[2,5,0,0]),('best_Rphi',[6,4,0,5])]:
 Phi=[[int(x)%7,0,0] for x in s]; rows=[n12[i]+Phi[i] for i in range(4)]+[[0]*12+[1,2,3]]; okk,badk=hit(rows)
 top=d['n12_shear_scan']['top_R2'] if lab=='best_R2' else d['n12_shear_scan']['top_Rphi']
 # find matching s entry
 ent=next((z for z in top if list(z['s'])==s),None)
 out[lab]={'s':s,'Phi':Phi,'rows_5x15':rows,'rank':T.rank_mod(rows,15),'hitting':okk,'bad':badk,'entry':ent}
 print(lab,s,'rank',out[lab]['rank'],'hit',okk,'entry',ent,flush=True)
json.dump(out,open(OUT/'03_witnesses.json','w'),indent=2); print('DONE')
