#!/usr/bin/env python3
r"""Phase38 Family B: 49 common-base shear crystals K_s=(v_i|(s_i,0,0)), L=(1,2,3)."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parents[3]/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN; TH=7/(1+2*U1); m=TH**(-9); Hsize=7**6
D9=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int64); W9=U1**np.sum(D9!=0,axis=1)
v1=[4,5,0,2,5,1]; v2=[5,3,4,5,5,6]; L=[0,0,0,0,0,0,1,2,3]
def Krows(s0,s1): return [[4,5,0,2,5,1,s0,0,0],[5,3,4,5,5,6,s1,0,0],L]
def evalsingle(s0,s1):
    rows=Krows(s0,s1); mask=np.ones(len(D9),bool)
    for r in rows: mask &= ((D9@np.array(r,dtype=np.int64))%P)==0
    d=D9[mask]; w=W9[mask]; r=T.eval_D([tuple(x) for x in d])
    Cfull=float(np.sum((w/w.sum())**2)); Rfull=-math.log(Cfull)-r['target']; 
    return {'s':[s0,s1],'Dsize':len(d),'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':Rfull,'Ea':r['target']/LN,'C_full':Cfull,'target':r['target']}
sing={}
for s0 in range(P):
    for s1 in range(P): sing[f'{s0},{s1}']=evalsingle(s0,s1)
print('C0 actual s=(1,6):',sing['1,6'],'R2/Rphi expected .006290759/.516431575')
print('s=(1,0):',sing['1,0'])
print('C4 actual s=(0,0):',sing['0,0'],'expected .125286164/.483797850')
bestR2=min(sing.values(),key=lambda z:z['R2']); bestPhi=min(sing.values(),key=lambda z:z['R_phi']); bestRJ=min(sing.values(),key=lambda z:z['R_J']); bestRf=min(sing.values(),key=lambda z:z['R_full'])
out={'K_formula':'rows (v1|(s0,0,0)),(v2|(s1,0,0)),(0|L); all49 hitting; values near-identical to general phi with s_i=phi_i.v. s=(1,6) equals C0 values; s=(0,0) equals C4.','singles':sing,'best':{'R2':bestR2,'R_phi':bestPhi,'R_J':bestRJ,'R_full':bestRf}}
json.dump(out,open(OUT/'01_familyB_singles.json','w'),indent=2)
print('bestR2',bestR2['s'],bestR2['R2'],'bestPhi',bestPhi['s'],bestPhi['R_phi'],'bestRJ',bestRJ['s'],bestRJ['R_J'])
