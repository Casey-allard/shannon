import numpy as np,os,json,time,itertools,sys
from collections import Counter,defaultdict
D0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase94'; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FN={}; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0],FN); rref=FN['rref']; mitm_D=FN['mitm_D']; brutehit=FN['brutehit']; trie_metrics=FN['trie_metrics']
cand=json.load(open(D0+'/pod_e_entropy/members/c7-e-w1/outputs/03_candidate_new_best.json')); K=np.array(cand['candidate_rows'],dtype=np.int64)%7; print('candidate rows',K.shape)
R,piv,rank=rref(K.tolist()); print('Independent RREF rank',rank,'piv',piv,'reported',cand['rank'],cand['pivots'],'rrefSelf?',R==K.tolist())
K21c=K[:7,9:]; U=K[:7,:9]; K9c=K[7:, :9]; print('right21 rows equal canonical K21?',np.array_equal(K21c,np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64))); print('left K9 rows equal canonical K9?',np.array_equal(K9c,np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64))); print('U nonzero entries',np.argwhere(U!=0).tolist())
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]; K21=K21c.tolist(); D9=mitm_D(K9); print('D9',len(D9));
# verify factors hit
rr,total,bad=brutehit(K21); print('K21 brute',total,bad); rr9,total9,bad9=brutehit(K9); print('K9 brute',total9,bad9)
vals=(0,1,6)
# precompute ternary halves for x length21 under K21
indicesL=np.array(list(itertools.product(vals,repeat=10)),dtype=np.int8); indicesR=np.array(list(itertools.product(vals,repeat=11)),dtype=np.int8); print('halves',indicesL.shape,indicesR.shape)
K21a=np.array(K21,dtype=np.int64); sL=(indicesL.astype(np.int64)@K21a[:,:10].T)%7; sR=(indicesR.astype(np.int64)@K21a[:,10:].T)%7
# dictionaries syndrome tuple -> list row indices (or vectors)
dL=defaultdict(list); dR=defaultdict(list)
for i,s in enumerate(map(tuple,sL)): dL[s].append(i)
for i,s in enumerate(map(tuple,sR)): dR[s].append(i)
print('syndrome distinct L/R',len(dL),len(dR))
rows=[]; count_by_y={}; t=time.time()
Ua=np.array(U,dtype=np.int64)
for yi,y in enumerate(D9):
 b=tuple(int(v) for v in ((-Ua@y.astype(np.int64))%7)); cnt=0
 for s,li in dL.items():
  need=tuple((b[k]-s[k])%7 for k in range(7)); ri=dR.get(need)
  if not ri: continue
  for i in li:
   for j in ri: rows.append(np.concatenate([y,indicesL[i],indicesR[j]]))
  cnt+=len(li)*len(ri) if ri else 0
 count_by_y[yi]=cnt
print('D materialized',len(rows),'sec',round(time.time()-t,2),'reported D',cand['D_size'],'count0',count_by_y[0],'minmax counts',min(count_by_y.values()),max(count_by_y.values()))
D=np.array(rows,dtype=np.int8); uniq=len({r.tobytes() for r in D}); print('D rows',D.shape,'unique',uniq); # verify kernel K @ v =0 where v B-first coordinate vector
V=D.astype(np.int64); prod=(V@K.T)%7; print('kernel zero entries',int(np.sum(prod!=0)),'maxabs',int(np.max(np.abs(prod))))
hist=dict(sorted(Counter(int(np.sum(r!=0)) for r in D).items())); print('hist sum',sum(hist.values()),'hist',hist); print('saved D rows',D.shape,'total distinct weights',len(hist))
np.save(W+'/outputs/candidate_n30_D.npy',D); json.dump({'rank':rank,'pivots':piv,'K':K.tolist(),'U':U.tolist(),'D':len(D),'unique':uniq,'hist':hist,'counts_by_y':count_by_y,'reported':{k:cand.get(k) for k in ['rank','pivots','D_size','D_unique','kernel_ok','full_float','additive_float','full_minus_additive','record_baseline','delta']},'kernel_zero_entries':int(np.sum(prod!=0)),'factor_brutes':{'n21':{'total':total,'bad':bad},'n9':{'total':total9,'bad':bad9}},'hitting_theorem':'candidate rows [[U,K21],[K9,0]] B-first: coeff (a_x,a_y); right x=a_x K21. If a_x!=0 K21 factor brute bad0 gives symbol3/4 in right block; if a_x=0 then a_y!=0 K9 factor brute bad0 gives symbol3/4 in left block. Thus every nonzero F7^10 coeff hits => all7^10-1=282475248 bad0.'},open(W+'/outputs/independent_phase94_candidate_D.json','w'),indent=1)
# float trie direct
t=time.time(); m=trie_metrics(K.tolist(),D); print('float trie sec',round(time.time()-t,2)); print('full float',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('reported',cand['full_float']); json.dump(m,open(W+'/outputs/independent_phase94_candidate_float.json','w'),indent=1,default=float)
