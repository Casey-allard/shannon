import numpy as np,itertools,math,json,os,sys,time
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
R0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase83'
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
K27=[r+[0,0,0,0,0,0] for r in K21]+[[0]*21+[1,0,3,4,6,2],[0]*21+[0,1,0,3,2,0]]
# load candidates
cand={}
w1=json.load(open(R0+'/pod_s_spectral/w1_n27_gauge_sa/outputs/02_state.json')); w1b=json.load(open(R0+'/pod_s_spectral/w1_n27_gauge_sa/outputs/02_state_b.json')); w2=json.load(open(R0+'/pod_s_spectral/w2_n27_column_ils/outputs/01_ils_summary.json'))
for st,name in [(w1,'w1_D86735'),(w1b,'w1_D107291')]:
 for a in st['archive_top20']:
  if a.get('D')!=84931 and a.get('D'): cand[name]={'K':a['K'],'reported':{k:a.get(k) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full','D']}}
b=w2['ils']['best_Rphi']; cand['w2_D108283']={'K':b['K_rows'],'reported':{k:b.get(k) for k in ['Rphi','R2','RJ','D','kind']}}
# precompute ternary digits split 13/14
t0=time.time(); mA,mB=13,14; NA,NB=3**mA,3**mB
def gen(m,N):
 idx=np.arange(N,dtype=np.int64); out=np.empty((N,m),dtype=np.int8); p=1
 for j in range(m): out[:,j]=(idx//p)%3; p*=3
 return out
DA=gen(mA,NA); DB=gen(mB,NB); print('digits ready',time.time()-t0,'sizes',DA.shape,DB.shape,flush=True)
DA16=DA.astype(np.int16); DB16=DB.astype(np.int16); powers=np.array([7**i for i in range(9)],dtype=np.int32)
def mitm_np(K):
 KA=np.array(K,dtype=np.int16)[:,:mA].T; KB=np.array(K,dtype=np.int16)[:,mA:].T
 vals=np.array([0,1,6],dtype=np.int16); VA=vals[DA]; VB=vals[DB]
 sA=(VA@KA)%7; sB=(VB@KB)%7
 kA=(sA.astype(np.int32)*powers).sum(axis=1); kB=(sB.astype(np.int32)*powers).sum(axis=1)
 tA=(((-sA)%7).astype(np.int32)*powers).sum(axis=1)
 idx=np.argsort(kB); Bs=kB[idx]; Bu,starts,counts=np.unique(Bs,return_index=True,return_counts=True)
 pos=np.searchsorted(Bu,tA); ok=pos<len(Bu); ok[ok]&=Bu[pos[ok]]==tA[ok]
 ai=np.nonzero(ok)[0]; cc=counts[pos[ai]]; total=int(cc.sum()); a_idx=np.repeat(ai,cc); cum=np.cumsum(cc); offs=np.arange(total)-np.repeat(cum-cc,cc); b_idx=idx[np.repeat(starts[pos[ai]],cc)+offs]
 DD=np.concatenate([VA[a_idx],VB[b_idx]],axis=1); return DD
def full_hit(K,batch=1000000):
 Karr=np.array(K,dtype=np.int16); pows3=np.array([7**i for i in range(9)],dtype=np.int64); bad=0; total=0
 N=7**9-1
 for s in range(1,N+1,batch):
  e=min(N+1,s+batch); idx=np.arange(s,e,dtype=np.int64); digits=np.empty((len(idx),9),dtype=np.int16); p=1
  for j in range(9): digits[:,j]=(idx//p)%7; p*=7
  cod=(digits@Karr)%7; bad+=int(np.sum(~np.any((cod==3)|(cod==4),axis=1))); total+=len(idx)
 return total,bad
out={}
for lab,(K,rep) in [('baseline_D84931',(K27,{})),*[(k,(v['K'],v['reported'])) for k,v in cand.items()]]:
 t=time.time(); R,piv,rank=rref(K); DD=mitm_np(K); tD=time.time()-t; wt=np.sum(DD!=0,axis=1); hist=dict(sorted(Counter(wt.tolist()).items())); kern=bool(np.all((DD.astype(np.int16)@np.array(K,dtype=np.int16).T)%7==0)); m=trie_metrics(K,DD); t1=time.time(); total,bad=full_hit(K); t2=time.time(); print('===',lab,'reported',rep,'rank',rank,'piv',piv,'D',len(DD),'hist sum',sum(hist.values()),'kernel',kern,'mitm_sec',round(tD,2),'hit',total,'bad',bad,'hit_sec',round(t2-t1,2)); print('metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']},flush=True)
 out[lab]={'reported':rep,'K':K,'rank':rank,'pivots':piv,'D':len(DD),'hist':hist,'hist_sum':int(sum(hist.values())),'kernel_all_rows':kern,'hitting_total_nonzero':total,'hitting_bad_nonzero':bad,'metrics':m}
 json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase83_n27_candidates.json'),'w'),indent=1)
