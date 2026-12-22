import numpy as np,itertools,math,json,os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
R0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase87'
w2=json.load(open(R0+'/pod_s_spectral/w2_n9_exhaustive/outputs/01_exhaustive.json')); out={}
def audit(lab,K,rep={}):
 R,piv,rank=rref(K); rr,total,bad=brutehit(K); DD=mitm_D(K); m=trie_metrics(K,DD); hist=dict(sorted(Counter(int(np.sum(d!=0)) for d in DD).items())); print('===',lab,'reported',rep,'rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(DD),'hist sum',sum(hist.values())); print('metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('hist',hist)
 out[lab]={'K':K,'reported':rep,'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(DD),'hist':hist,'metrics':m}
audit('baseline_D41_canonical',K9)
b=w2['best_Rphi']; audit('w2_bestRphi_col_shear',w2['best_validated']['K_rows'],{'Rphi':b.get('Rphi'),'R2':b.get('R2'),'RJ':b.get('RJ'),'D':b.get('D'),'cat':b.get('cat')})
p=w2['best_R2']['perm']; Kord=[[r[p[j]] for j in range(9)] for r in K9]; audit('w2_bestR2_order_swap36',Kord,{'perm':p,'Rphi':w2['best_R2'].get('Rphi'),'R2':w2['best_R2'].get('R2'),'RJ':w2['best_R2'].get('RJ'),'D':w2['best_R2'].get('D')})
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase87_n9_audit.json'),'w'),indent=1)
