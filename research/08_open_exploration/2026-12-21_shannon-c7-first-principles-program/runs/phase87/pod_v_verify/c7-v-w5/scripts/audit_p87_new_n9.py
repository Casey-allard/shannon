import numpy as np,itertools,math,json,os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
R0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase87'
w1=json.load(open(R0+'/pod_e_entropy/members/c7-e-w1/outputs/04_summary.json')); nb=w1['new_best']; out={}
def audit(lab,K,rep={}):
 R,piv,rank=rref(K); rr,total,bad=brutehit(K); DD=mitm_D(K); m=trie_metrics(K,DD); hist=dict(sorted(Counter(int(np.sum(d!=0)) for d in DD).items())); print('===',lab,'reported',rep,'rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(DD),'hist sum',sum(hist.values())); print('metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('hist',hist)
 out[lab]={'K':K,'RREF':R,'reported':rep,'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(DD),'hist':hist,'metrics':m}
audit('new_n9_winner_D41',nb['K'],{'pivots':nb.get('pivots'),'D':nb.get('D'),'Rphi200':nb.get('decimal200_R_phi')})
o=w1['other_strict_lower_candidates'][0]; audit('new_n9_second_D47',o['K'],{'pivots':o.get('pivots'),'D':o.get('D'),'Rphi200':o.get('decimal200_R_phi')})
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase87_new_n9_candidates.json'),'w'),indent=1)
