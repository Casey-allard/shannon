import json,os,sys
from decimal import Decimal,getcontext
from collections import Counter
import numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0]); from collections import Counter
R0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase87'
w1=json.load(open(R0+'/pod_e_entropy/members/c7-e-w1/outputs/04_summary.json')); K9=w1['new_best']['K']; K9s=w1['other_strict_lower_candidates'][0]['K']
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
def blockdiag(Ks):
 n=sum(len(k[0]) for k in Ks); out=[]; off=0
 for K in Ks:
  w=len(K[0]); out += [[0]*off+r+[0]*(n-off-w) for r in K]; off+=w
 return out
def block_metrics(Ks):
 Ds=[mitm_D(k) for k in Ks]; D=[np.concatenate(x) for x in __import__('itertools').product(*Ds)]; # product only factors D small: n21*41=316k
 wt=[int(np.sum(d!=0)) for d in D]; hist=dict(sorted(Counter(wt).items())); m=trie_metrics(blockdiag(Ks),D); return D,hist,m
K30=blockdiag([K21,K9]); R,piv,rank=rref(K30); print('n30 blockdiag K21+new n9 RREF rank',rank,'piv',piv,'n',len(K30[0]))
_,Dhist,m=block_metrics([K21,K9]); print('n30 full D count',len(Dhist),'hist sum',sum(Dhist.values()),'metrics float',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('n30 hist',Dhist)
# hits factors
for nm,K in [('n21',K21),('n9winner',K9),('n9secondD47',K9s)]:
 r,p,rr=rref(K); rr,total,bad=brutehit(K); print(nm,'rank',rr,'piv',p,'nonzero',total,'bad',bad)
print('n30 rank10 nonzero tuples 7^10-1=',7**10-1,'bad0 by direct-sum theorem (n21 hit823542bad0 & n9 hit342bad0)')
# exact thresholds from corrected decimal JSON
d=json.load(open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase87_decimal_propagation.json')))
n21=Decimal(d['n21']['Rphi']); n30old=Decimal(d['n30_baseline']['Rphi']); n30new=Decimal(d['n30_candidate']['Rphi']); threshold=n30old-n21
print('threshold n30old-n21 exact',threshold); print('winner minus threshold',Decimal(d['n9_winner_D41']['Rphi'])-threshold); print('D47 minus threshold',Decimal(d['n9_second_D47']['Rphi'])-threshold); print('n30 delta',n30new-n30old)
out={'n30_rank':rank,'n30_pivots':piv,'n30_D':sum(Dhist.values()),'n30_hist':Dhist,'n30_float':{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']},'threshold_n30old_minus_n21':str(threshold),'winner_minus_threshold':str(Decimal(d['n9_winner_D41']['Rphi'])-threshold),'D47_minus_threshold':str(Decimal(d['n9_second_D47']['Rphi'])-threshold),'n30_delta_candidate_minus_old':str(n30new-n30old)}
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase87_supplemental_summary.json'),'w'),indent=1)
