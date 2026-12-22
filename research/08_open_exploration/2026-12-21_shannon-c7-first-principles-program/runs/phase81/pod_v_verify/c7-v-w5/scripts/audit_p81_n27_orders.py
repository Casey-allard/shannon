import numpy as np,itertools,math,json,os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
R0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase81'
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
K27=[r+[0,0,0,0,0,0] for r in K21]+[[0]*21+[1,0,3,4,6,2],[0]*21+[0,1,0,3,2,0]]
D21=mitm_D(K21); D6=mitm_D(K6); D27=np.array([np.concatenate([a,b]) for a in D21 for b in D6],dtype=np.int8); print('D21',len(D21),'D6',len(D6),'D27',len(D27),'shape',D27.shape)
K27a=np.array(K27,dtype=np.int64); assert np.all((D27.astype(np.int64)@K27a.T)%7==0); print('all D27 kernel check OK; hist',dict(sorted(Counter(int(np.sum(d!=0)) for d in D27).items())))
def permK(K,order): return [[row[order[j]] for j in range(len(row))] for row in K]
def audit(label,order):
 K=permK(K27,order); Dp=D27[:,[order[j] for j in range(27)]].astype(np.int64); assert np.all((Dp@np.array(K,dtype=np.int64).T)%7==0)
 R,piv,rank=rref(K); m=trie_metrics(K,[row for row in Dp]); wt=[int(np.sum(row!=0)) for row in Dp]; hist=dict(sorted(Counter(wt).items())); print('===',label,'order',order,'rank',rank,'piv',piv,'D',len(Dp),'hist sum',sum(hist.values())); print('metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('EC',m['EC'])
 return {'label':label,'order':order,'rank':rank,'pivots':piv,'D':len(Dp),'hist':hist,'metrics':m,'K_ordered':K}
cands={'identity':list(range(27)),'n6_first':[21,22,23,24,25,26,0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20],'block9_11swap_n6last':[0,1,2,3,4,5,6,7,8,11,10,9,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26],'best_R2_order_blockn6last':[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20,21,22,23,24,25,26],'direct_random_interleave_w2':[0,21,1,2,3,4,22,5,6,23,7,8,24,9,10,25,11,12,13,14,15,26,16,17,18,19,20]}
out={}
for lab,order in cands.items(): out[lab]=audit(lab,order)
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase81_n27_orders.json'),'w'),indent=1)
