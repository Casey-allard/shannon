import numpy as np,itertools,math,json,os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
R0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase82'
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
L=[[1,2,3]]; K24=[r+[0,0,0] for r in K21]+[[0]*21+[1,2,3]]
w2=json.load(open(R0+'/pod_s_spectral/w2_column_replace/outputs/01_ils_summary.json')); Kcand=w2['ils']['best_Rphi']['K_rows']; print('w2 candidate kind',w2['ils']['best_Rphi']['kind'],'reported D',w2['ils']['best_Rphi']['D'],'reported Rphi',w2['ils']['best_Rphi']['Rphi'])
out={}
for lab,K in [('baseline_D23163',K24),('w2_best_col_shear_j5_k22',Kcand)]:
 R,piv,rank=rref(K); rr,total,bad=brutehit(K); D=mitm_D(K); m=trie_metrics(K,D); hist=dict(sorted(Counter(int(np.sum(d!=0)) for d in D).items())); print('===',lab,'rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(D),'hist sum',sum(hist.values())); print('metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('hist',hist)
 out[lab]={'K':K,'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(D),'hist':hist,'metrics':m}
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase82_n24_candidates.json'),'w'),indent=1)
