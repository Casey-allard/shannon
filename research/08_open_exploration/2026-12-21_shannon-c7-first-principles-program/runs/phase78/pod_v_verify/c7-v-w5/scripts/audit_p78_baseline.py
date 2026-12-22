import numpy as np,itertools,math,json,os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
K=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
Kg=[r[:] for r in K]; Kg[0][20]=5
out={}
for label,KK in [('brief_K_row0col20_2',K),('w1_sign_gauge_row0col20_5',Kg)]:
 R,piv,rank=rref(KK); rr,total,bad=brutehit(KK); DD=mitm_D(KK); m=trie_metrics(KK,DD); wt=[int(np.sum(d!=0)) for d in DD]; hist=dict(sorted(Counter(wt).items())); print('===',label,'rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(DD),'hist',hist); print('metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('EC',m['EC'])
 out[label]={'K_input':KK,'RREF':R,'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(DD),'hist':hist,'metrics':m}
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase78_baseline.json'),'w'),indent=1)
