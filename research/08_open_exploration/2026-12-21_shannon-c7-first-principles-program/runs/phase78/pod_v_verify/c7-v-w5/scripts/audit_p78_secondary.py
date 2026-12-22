import numpy as np,itertools,math,json,os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
R0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase78'
cands={}
d=json.load(open(R0+'/pod_s_spectral/w2_order_edits/outputs/01_deep.json')); cands['w2_best_order_validated']=d['best_order_validated']['K_ordered_rows']
p=R0+'/pod_v_verify/c7-v-w2/outputs/pods_w2_bestR2_K.json'
if os.path.exists(p): cands['lead_secondary_bestR2']=json.load(open(p))
out={}
for label,K in cands.items():
 R,piv,rank=rref(K); rr,total,bad=brutehit(K); DD=mitm_D(K); m=trie_metrics(K,DD); hist=dict(sorted(Counter(int(np.sum(x!=0)) for x in DD).items())); print('===',label,'rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(DD)); print('metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('K',K)
 out[label]={'K':K,'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(DD),'hist':hist,'metrics':m}
json.dump(out,open(R0+'/pod_v_verify/c7-v-w5/outputs/independent_phase78_secondary.json','w'),indent=1)
