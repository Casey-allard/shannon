import numpy as np,itertools,math,json,os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
K=[[0,0,1,0,0,3,0,2,6],[1,4,0,5,0,6,1,3,1],[0,0,0,0,1,3,5,6,4]]
R,piv,rank=rref(K); rr,total,bad=brutehit(K); DD=mitm_D(K); m=trie_metrics(K,DD); hist=dict(sorted(Counter(int(np.sum(d!=0)) for d in DD).items())); print('=== Kopt new n9 K',K,'rank',rank,'piv',piv,'RREF',R,'brute',total,'bad',bad,'D',len(DD),'hist sum',sum(hist.values())); print('float',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('hist',hist)
out={'K':K,'RREF':R,'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(DD),'hist':hist,'metrics':m}
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase88_kopt_n9_audit.json'),'w'),indent=1)
