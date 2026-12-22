#!/usr/bin/env python3
"""Independent verification NEW n27 = n18 D2069 (+) n9 K_ORDER D47: blockdiag rank/piv/D97243/histconv/full direct D syndrome/trie/hit brute + exact additive + n48 equivalence."""
import sys,json,time,math
from decimal import Decimal,getcontext
from collections import Counter
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_n18new_eval import rref,D_mitm,stats;from own_eval_generic_phase75 import brute_hitting_chunked
getcontext().prec=240
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';P=Path('outputs');load=lambda p:json.load(open(p))
F=load(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json');K18=F['n18_D2069']['K'];K9=load(P/'own_baseline_KORDER_phase90.json')['K']
K27=[r+[0]*9 for r in K18]+[[0]*18+r for r in K9];R,piv=rref(K27);print('K27 RREF==K',R==K27,'rank',len(R),'piv',piv,'n',len(K27[0]),flush=True)
D18=D_mitm(K18);D9=D_mitm(K9);print('factorDs',len(D18),len(D9),flush=True);u=1/(2*math.cos(math.pi/7))
t0=time.time();D27=[(d18+d9,w18+w9,u**(w18+w9)) for d18,w18,_ in D18 for d9,w9,_ in D9];print('D27 product len',len(D27),'build sec',round(time.time()-t0,2),flush=True)
# verify every D27 vector has zero syndrome wrt RREF rows / kernel of rowspace? D vectors in kernel of K rows = orthogonal to rowspace? D_mitm condition sum R[t][j]*d[j]=0 => R * d^T=0, i.e. d orthogonal to rowspace rows R.
A=np.array(R,dtype=np.int32);M=np.array([d for d,w,t in D27],dtype=np.int32);syn=(M@A.T)%7;print('D27 all syndromes zero?',bool(np.all(syn==0)),'count',len(M),flush=True)
h18=Counter(w for d,w,t in D18);h9=Counter(w for d,w,t in D9);h27=Counter(w for d,w,t in D27);conv=Counter();
for w1,c1 in h18.items():
 for w2,c2 in h9.items():conv[w1+w2]+=c1*c2
print('hist convolve equal?',dict(sorted(h27.items()))==dict(sorted(conv.items())),'sum',sum(h27.values()),'hist',dict(sorted(h27.items())),flush=True)
st=stats(D27,27);print('FULL TRIE D27',{k:st[k] for k in ['D','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull']},flush=True)
t0=time.time();hit=brute_hitting_chunked(R);print('FULL BRUTE HITTING n27',hit,'sec',round(time.time()-t0,2),flush=True)
# exact additive from own phase89 factors
f=load(root+'/runs/phase89/pod_v_verify/c7-v-w1/outputs/own_additive_n48_n51_n54_phase89.json');n18=f['factors_exact']['n18'];n9=f['factors_exact']['n9'];n21=f['factors_exact']['n21'];n48=f['n48']['exact_additive']
ex={k:str(Decimal(n18[k])+Decimal(n9[k])) for k in ['R_phi','R2','RJ','Rfull','Ea','target']};ex['Cfull']=str(Decimal(n18['Cfull'])*Decimal(n9['Cfull']));ex['Z']=str(Decimal(n18['Z'])*Decimal(n9['Z']));ex['HminusL']=str(Decimal(ex['Z']).ln());old='1.24374521450947723254340422972370701946694620926202771671489840924906060680251687810200696657591728'
ex['delta_vs_old_n27_exact']=str(Decimal(ex['R_phi'])-Decimal(old))
# compare w5 targets exact Rphi prefix
try:
 w5=load(root+'/runs/phase90/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase90_propagation_audit_baseline.json');t=w5['targets']['n27'];print('w5 target Rphi',str(t.get('decimal_additive_prediction',{}).get('R_phi'))[:250]);print('own Rphi',ex['R_phi'][:250]);print('prefix matches w5?',ex['R_phi'].startswith(str(t.get('decimal_additive_prediction',{}).get('R_phi'))[:160]))
except Exception as e:print('w5 read',e)
print('OWN EXACT N27',json.dumps(ex,indent=1)[:2200],flush=True)
# n48 equivalence
n48sum={k:str(Decimal(ex[k])+Decimal(n21[k])) for k in ['R_phi','R2','RJ','Rfull','Ea','target']};n48sum['Cfull']=str(Decimal(ex['Cfull'])*Decimal(n21['Cfull']));n48sum['Z']=str(Decimal(ex['Z'])*Decimal(n21['Z']));n48sum['HminusL']=str(Decimal(n48sum['Z']).ln())
print('n48 equiv Rphi',n48sum['R_phi']);print('equals own phase89 n48 Rphi?',n48sum['R_phi']==str(Decimal(n48['R_phi'])) or Decimal(n48sum['R_phi'])==Decimal(n48['R_phi']));print('phase89 n48 Rphi',n48['R_phi'])
out={'K27':K27,'RREF_equals_K':R==K27,'rank':len(R),'pivots':piv,'D':len(D27),'D_formula':'2069*47=97243','D_all_syndrome_zero':bool(np.all(syn==0)),'hist':dict(sorted(h27.items())),'hist_convolution_equal':dict(sorted(h27.items()))==dict(sorted(conv.items())),'full_trie_float':{k:st[k] for k in ['D','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull']},'full_brute_hitting':hit,'hit_theorem':'n18 hit117648bad0,n9 hit342bad0,zero allowed; all7^9−1=40353606 nonzero hit by direct-sum','exact_additive':ex,'old_n27_exact':old,'n48_equivalence':{'formula':'n21D7721 (+) (n18 (+) n9) = n48 current','D':7721*97243,'rank':7+9,'pivots_expected':[0,1,2,3,4,7,11,21,22,23,24,26,30,39,41,43],'exact_Rphi':n48sum['R_phi'],'Rphi_equals_phase89_n48':Decimal(n48sum['R_phi'])==Decimal(n48['R_phi']),'phase89_n48_Rphi':n48['R_phi'],'full_metrics_equal':all(Decimal(n48sum[k])==Decimal(n48[k]) for k in ['R_phi','R2','RJ','Rfull','Ea','target','Cfull','Z'])}}
json.dump(out,open(P/'own_n27_new_record_phase90.json','w'),indent=1);print('written')
