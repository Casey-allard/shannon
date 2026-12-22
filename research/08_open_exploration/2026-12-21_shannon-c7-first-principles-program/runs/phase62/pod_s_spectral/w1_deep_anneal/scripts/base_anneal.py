"""01_evolution.py -- evolutionary/local/global search over n12 rank4 hitting subspaces
using split D-builder + fast vectorized stats. Checkpoints outputs/01_anneal_state.json."""
import importlib.util,itertools,json,math,os,time,random
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); os.makedirs(OUT,exist_ok=True)
spec=importlib.util.spec_from_file_location('fs',os.path.join(HERE,'fast_stats_m3.py')); fs=importlib.util.module_from_spec(spec); spec.loader.exec_module(fs); U1=fs.U1
D6=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int8); WT6=np.sum(D6!=0,axis=1)
CO=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
POW4=(7**np.arange(4,dtype=np.int32))
def rref(K):
 M=np.array(K,dtype=np.int64)%7; r=0; cols=[]
 for c in range(12):
  piv=None
  for i in range(r,4):
   if M[i,c]%7: piv=i; break
  if piv is None: continue
  if piv!=r: M[[r,piv]]=M[[piv,r]]
  inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(4):
   if i!=r and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[r])%7
  r+=1
  if r==4: break
 return M if r==4 else None
def hit_bad(K):
 Kv=(CO.astype(np.int16)@K)%7; return int(np.sum(~np.any((Kv==3)|(Kv==4),axis=1)))
def buildD(K):
 K1=K[:,:6]; K2=K[:,6:]
 synL=(D6.astype(np.int16)@K1.T)%7; synR=(D6.astype(np.int16)@K2.T)%7
 codeL=(synL.astype(np.int32)*POW4).sum(axis=1); negR=(((-synR)%7).astype(np.int32)*POW4).sum(axis=1)
 orderL=np.argsort(codeL,kind='stable'); orderR=np.argsort(negR,kind='stable'); cl=codeL[orderL]; cr=negR[orderR]
 i=j=0; partsL=[]; partsR=[]
 while i<len(cl) and j<len(cr):
  if cl[i]<cr[j]: i+=1; continue
  if cl[i]>cr[j]: j+=1; continue
  v=cl[i]; ii=i
  while i<len(cl) and cl[i]==v: i+=1
  jj=j
  while j<len(cr) and cr[j]==v: j+=1
  partsL.append(orderL[ii:i]); partsR.append(orderR[jj:j])
 ds=[]; ws=[]
 for idxL,idxR in zip(partsL,partsR):
  A=D6[idxL]; B=D6[idxR]; nb=len(B); ds.append(np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(len(A),1))])); ws.append(np.repeat(WT6[idxL],nb)+np.tile(WT6[idxR],len(A)))
 if not ds: return np.zeros((0,12),dtype=np.int8),np.zeros(0,dtype=int)
 return np.vstack(ds),np.concatenate(ws)
_cached={}
def evaluate(K):
 K=np.array(K,dtype=np.int64)%7; R=rref(K)
 if R is None: return None,{'reason':'rank<4'}
 key=R.astype(np.uint8).tobytes()
 if key in _cached: return _cached[key],{'cached':True}
 bad=hit_bad(R)
 if bad>0: return None,{'reason':'not_hitting','bad':bad}
 D,wt=buildD(R); w=np.array([U1**int(x) for x in wt]); st=fs.stats_fast(D,w,12)
 rec={'K':R.tolist(),'D':int(len(D)),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E_a':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'hit_bad':bad}
 _cached[key]=rec; return rec,{'cached':False}
SEEDS={
'D153_record':[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],
'D141_best':[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],
'D141_orig':[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]],
'D171':[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],
'D149_edit':[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]],
'D149_nonsemi':[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],
'D123_n9xL3':[[6,4,4,4,2,1,3,6,0,0,0,0],[6,6,1,4,2,2,0,3,4,0,0,0],[0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],
'D121_n6sq':[[0,0,0,1,2,3,0,0,0,0,0,0],[3,1,2,0,0,1,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,1,2,3],[0,0,0,0,0,0,3,1,2,0,0,1]],
'Kstar2':[[0,2,3,1,1,0,0,0,0,0,0,0],[1,5,3,2,0,2,0,0,0,0,0,0],[0,0,0,0,0,0,0,2,3,1,1,0],[0,0,0,0,0,0,1,5,3,2,0,2]],
'K6r2':[[0,2,0,6,4,0,0,0,0,0,0,0],[2,2,6,0,2,4,0,0,0,0,0,0],[0,0,0,0,0,0,0,2,0,6,4,0],[0,0,0,0,0,0,2,2,6,0,2,4]],
}
def mutate(K,pop,rng):
 R=np.array(K,dtype=np.int64)%7; typ=random.random()
 if typ<0.40:
  i=random.randrange(4); j=random.randrange(12); delta=random.choice([1,2,3,4,5,6]); R[i,j]=(int(R[i,j])+delta)%7
 elif typ<0.57:
  j,k=random.sample(range(12),2); R[:,[j,k]]=R[:,[k,j]]
 elif typ<0.69:
  perm=list(range(12)); random.shuffle(perm); R=R[:,perm]
 elif typ<0.89:
  # crossover: choose k rows from another parent P and (4-k) rows from current parent R
  P=np.array(random.choice(pop)['K'],dtype=np.int64)%7; R0=R.copy(); k=random.choice([1,2,3]); rowsP=random.sample(range(4),k); rowsR=random.sample(range(4),4-k); R=np.vstack([P[rowsP],R0[rowsR]])
 elif typ<0.97:
  # two entry edits
  for _ in range(2):
   i=random.randrange(4); j=random.randrange(12); R[i,j]=(int(R[i,j])+random.choice([1,2,3,4,5,6]))%7
 else:
  # row from random linear combination of parent plus random vector? random replacement from another parent
  P=np.array(random.choice(pop)['K'],dtype=np.int64)%7; i=random.randrange(4); R[i]=P[random.randrange(4)]
 return R
def save_state(path,iters,evals_proposals,valid_new,cache_n,archive,pop,start):
 def clean(rec):
  return {k:v for k,v in rec.items() if k!='K'}|{'K':rec['K']}
 state={'iters':iters,'proposals':evals_proposals,'valid_evaluated':valid_new,'unique_valid':cache_n,'seconds':round(time.time()-start,2),'best':archive[0] if archive else None,'archive_top50':archive[:50],'population_size':len(pop),'complete':False}
 if path.endswith('.json'):
  tmp=path+'.tmp'; json.dump(state,open(tmp,'w'),indent=1); os.replace(tmp,path)
 return state
def main():
 random.seed(20261260); np.random.seed(20261260); start=time.time(); pop=[]; archive=[]; seen=set(); valid_evals=0; proposals=0
 for nm,K in SEEDS.items():
  rec,info=evaluate(K)
  if rec:
   print('SEED',nm,'D',rec['D'],'Rphi',rec['R_phi'],'R2',rec['R2'],'bad',rec['hit_bad'],flush=True)
   seen.add(tuple(rec['K'][0])+tuple(rec['K'][1])+tuple(rec['K'][2])+tuple(rec['K'][3])); pop.append({'name':nm,'K':rec['K'],'R_phi':rec['R_phi'],'R2':rec['R2'],'D':rec['D'],'parent':None})
   archive.append(rec)
  else: print('SEED FAIL',nm,info,flush=True)
 archive=sorted(archive,key=lambda x:x['R_phi']); pop=sorted(pop,key=lambda x:x['R_phi'])[:32]
 # initial diversity via column swaps/single mutations from seeds
 attempts=0
 while len(pop)<32 and attempts<5000:
  attempts+=1; par=random.choice(pop); child=mutate(par['K'],pop,random); rec,info=evaluate(child); proposals+=1
  if rec is None: continue
  valid_evals+=1; key=tuple(sum(rec['K'],[]))
  if key in seen: continue
  seen.add(key); pop.append({'name':'initmut','K':rec['K'],'R_phi':rec['R_phi'],'R2':rec['R2'],'D':rec['D'],'parent':par.get('name','archive')}); archive.append(rec)
  if len(pop)>40: pop=sorted(pop,key=lambda x:x['R_phi'])[:32]
 archive=sorted(archive,key=lambda x:x['R_phi']); pop=sorted(pop,key=lambda x:x['R_phi'])[:32]
 print('INIT',len(pop),'valid_evals',valid_evals,'archive best',archive[0]['R_phi'],flush=True)
 max_iters=80000; lastsave=0
 for it in range(1,max_iters+1):
  par=random.choice(pop[:min(14,len(pop))]) if random.random()<0.75 else random.choice(pop)
  child=mutate(par['K'],pop,random); rec,info=evaluate(child); proposals+=1
  if rec is None: continue
  valid_evals+=1; key=tuple(sum(rec['K'],[]))
  if key in seen: continue
  seen.add(key)
  archive.append(rec); archive=sorted(archive,key=lambda x:x['R_phi'])[:120]
  # keep population: accept if better than worst or random 8% uphill / novelty
  if len(pop)<32: pop.append({'name':f'g{it}','K':rec['K'],'R_phi':rec['R_phi'],'R2':rec['R2'],'D':rec['D'],'parent':par.get('name','archive')}); pop=sorted(pop,key=lambda x:x['R_phi'])[:32]
  else:
   worst=pop[-1]
   if rec['R_phi']<worst['R_phi'] or random.random()<0.15:
    pop.pop(); pop.append({'name':f'g{it}','K':rec['K'],'R_phi':rec['R_phi'],'R2':rec['R2'],'D':rec['D'],'parent':par.get('name','archive')}); pop=sorted(pop,key=lambda x:x['R_phi'])[:32]
  if archive[0]['R_phi']<0.5692533082091198-1e-12:
   print('*** NEW RECORD ***',it,archive[0],flush=True); save_state(os.path.join(OUT,'01_anneal_state.json'),it,proposals,valid_evals,len(_cached),archive,pop,start)
  if it%2000==0:
   print('IT',it,'props',proposals,'valid',valid_evals,'uniq',len(_cached),'best',archive[0]['R_phi'],'bestD',archive[0]['D'],'sec',round(time.time()-start,2),flush=True)
   save_state(os.path.join(OUT,'01_anneal_state.json'),it,proposals,valid_evals,len(_cached),archive,pop,start)
  # periodic diversity/restart: replace bottom with mutated archive best
  if it%500==0:
   top=archive[:10]
   for _ in range(2):
    par=random.choice(top); child=mutate(par['K'],pop,random); rec,info=evaluate(child); proposals+=1
    if rec:
     valid_evals+=1; key=tuple(sum(rec['K'],[]))
     if key not in seen:
      seen.add(key); archive=sorted(archive+[rec],key=lambda x:x['R_phi'])[:120]
      pop=sorted(pop+[{'name':f'r{it}','K':rec['K'],'R_phi':rec['R_phi'],'R2':rec['R2'],'D':rec['D'],'parent':par.get('name','archive')}],key=lambda x:x['R_phi'])[:32]
 save_state(os.path.join(OUT,'01_anneal_state.json'),max_iters,proposals,valid_evals,len(_cached),archive,pop,start)
 state=json.load(open(os.path.join(OUT,'01_anneal_state.json'))); state['complete']=True; state['max_iters']=max_iters; state['trajectory_note']='checkpoint every2000 iters; best/top50 saved'; json.dump(state,open(os.path.join(OUT,'01_anneal_state.json'),'w'),indent=1)
 print('DONE',max_iters,proposals,valid_evals,archive[0]['R_phi'],archive[0]['D'],'sec',round(time.time()-start,2),flush=True)
if __name__=='__main__': main()
