import numpy as np,os,sys,json,math,random
from collections import Counter
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
D18=mitm_D(K18); R,piv,rank=rref(K18); rr,total,bad=brutehit(K18); print('factor',rank,piv,'D',len(D18),'brute',total,'bad',bad)
orders={'identity':list(range(18)),'suffix_perm':list(range(9))+list(reversed(range(9,18))),'suffix_rand':list(range(9))+[17,9,16,10,15,11,14,12,13],'R2opt':[3,10,1,6,5,7,0,8,14,4,2,9,11,12,13,15,16,17],'RJopt':[3,10,5,7,1,6,2,13,4,14,0,8,9,11,12,13,15,16,17] if False else [3,10,5,7,1,6,2,13,4,14,0,8,9,11,12,15,16,17]}
out={}
for lab,perm in orders.items():
 Dp=np.array([[int(row[j]) for j in perm] for row in D18]); Kp=[[row[j] for j in perm] for row in K18]; m=trie_metrics(Kp,Dp); out[lab]={'order':perm,'Rphi':m['Rphi'],'R2':m['R2'],'RJ':m['RJ'],'Rfull':m['Rfull'],'Ea':m['Ea'],'target':m['target'],'Z':m['Z'],'Cfull':m['Cfull'],'HminusL':m['HminusL']}; print(lab,perm,'Rphi',repr(m['Rphi']),'R2',repr(m['R2']),'RJ',repr(m['RJ']),'Rfull',repr(m['Rfull']),'Ea',repr(m['Ea']),'target',repr(m['target']),'Z',repr(m['Z']),'Cfull',repr(m['Cfull']))
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase92_n18_orders.json'),'w'),indent=1)
