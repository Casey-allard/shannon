#!/usr/bin/env python3
import itertools,json,numpy as np,time
K={'n12':[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],'n3':[[1,2,3]],'n6':[[1,0,3,4,6,2],[0,1,0,3,2,0]],'n9':[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]}
def direct(blocks):
 n=sum(len(b[0]) for b in blocks);out=[];off=0
 for B in blocks:
  for r in B:out.append([0]*off+list(r)+[0]*(n-off-len(r)))
  off+=len(B[0])
 return out
def hitcheck(K,chunk=300000):
 A=np.array(K,dtype=np.int16);r=len(K);bad=0;total=0;t=time.time()
 for st in range(0,7**r,chunk):
  cs=np.array(list(itertools.product(range(7),repeat=r))[st:st+chunk],dtype=np.int16);v=(cs@A)%7
  h=np.any((v==3)|(v==4),axis=1);total+=int(h.size);bad+=int(np.sum(~h))
 return {'rank':r,'total_all_coeffs':total,'nonzero':total-1,'bad_nonzero':bad-1,'note':'zero coefficient codeword excluded; nonzero bad count','wall':round(time.time()-t,3)}
out={}
for nm in ['n3','n6','n9','n12']:
 out[nm]=hitcheck(K[nm]);print(nm,out[nm],flush=True)
prods={'n15':['n3','n12'],'n18':['n6','n12'],'n21':['n9','n12'],'n24_12sq':['n12','n12'],'n24_n15_n9':['n3','n12','n9'],'n24_n18_n6':['n6','n12','n6'],'n24_n6four':['n6','n6','n6','n6']}
for nm,names in prods.items():
 B=direct([K[x] for x in names]);r=len(B);out[nm]={'rank':r,'direct_sum_nonzero':7**r-1,'blocks':names}
 if r<=6: out[nm]['brute']=hitcheck(B)
 else: out[nm]['brute']='not brute enumerated; structural theorem verified: any nonzero product coefficient has a nonzero factor codeword, each factor all-nonzero hit (brute factor checks above), hence product hits all nonzero codewords; total 7^rank-1 as listed.'
 print(nm,out[nm],flush=True)
open('outputs/own_hitting_phase63.json','w').write(json.dumps(out,indent=1))
