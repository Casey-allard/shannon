#!/usr/bin/env python3
"""Phase-75 own: validate n21 D7633 canonical; construct n24=n21⊕line; full RREF/brute/MITM/trie/additivity."""
import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from own_eval_generic_phase75 import evalk
ROOT=Path(__file__).resolve().parents[1]
K21=[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]]
LINE=[[1,2,3]]
def blockdiag(A,B):
 nA=len(A[0]);mB=len(B[0]);return [r+[0]*mB for r in A]+[[0]*nA+r for r in B]
out={};t=time.time();r21=evalk(K21);out['n21_D7633_own']=r21;print('OWN n21',{k:r21[k] for k in ['rank','pivots','D','hitting','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull','walls']},flush=True)
rline=evalk(LINE);out['line_own']=rline;print('OWN line',{k:rline[k] for k in ['rank','pivots','D','hitting','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull','walls']},flush=True)
K24=blockdiag(K21,LINE);r24=evalk(K24);out['n24_own_full']=r24;print('OWN n24 full',{k:r24[k] for k in ['rank','pivots','D','hitting','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull','walls']},'hist',r24['weight_hist'],flush=True);print('EC',r24['EC'])
sums={k:r21[k]+rline[k] for k in ['R_phi','R2','RJ','Rfull','Ea','target']};sums['Z']=r21['Z']*rline['Z'];sums['Cfull']=r21['Cfull']*rline['Cfull'];out['additivity_expected']=sums;out['additivity_diff']={k:r24[k]-sums[k] for k in sums};out['K24']=K24;out['wall_total']=round(time.time()-t,2);json.dump(out,open(ROOT/'outputs'/'own_propagation_phase75.json','w'),indent=1)
