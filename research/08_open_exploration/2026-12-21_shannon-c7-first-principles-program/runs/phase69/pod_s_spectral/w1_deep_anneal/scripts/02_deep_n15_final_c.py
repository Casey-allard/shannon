"""01_anneal_n15.py -- multi-restart SA/repair/random n15 hitting rank5 search from n15 baseline."""
import importlib.util,itertools,json,math,os,random,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n15_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
rref=lib.rref; hit_bad=lib.hit_bad; evaluate=lib.evaluate; cache=lib._cached
def dkey(rec): return (int(rec['D']),round(float(rec['R_phi']),10))
def add_archive(archive,rec,cap=3,maxlen=300):
 if rec is None: return archive
 kk=tuple(sum(rec['K'],[])); archive=[r for r in archive if tuple(sum(r['K'],[]))!=kk]; archive.append(rec); archive.sort(key=lambda x:x['R_phi'])
 counts={}; out=[]
 for r in archive:
  k=dkey(r); counts[k]=counts.get(k,0)+1
  if counts[k]<=cap: out.append(r)
  if len(out)>=maxlen: break
 return out
def proposal(K,pop,rng):
 R=np.array(K,dtype=np.int64)%7; typ=random.random()
 if typ<0.38:
  i=random.randrange(5); j=random.randrange(15); R[i,j]=(int(R[i,j])+random.choice([1,2,3,4,5,6]))%7
 elif typ<0.55:
  for _ in range(2):
   i=random.randrange(5); j=random.randrange(15); R[i,j]=(int(R[i,j])+random.choice([1,2,3,4,5,6]))%7
 elif typ<0.65:
  j,k=random.sample(range(15),2); R[:,[j,k]]=R[:,[k,j]]
 elif typ<0.73:
  perm=list(range(15)); random.shuffle(perm); R=R[:,perm]
 elif typ<0.92:
  P=np.array(random.choice(pop)['K'],dtype=np.int64)%7; R0=R.copy(); k=random.choice([1,2,3]); rowsP=random.sample(range(5),k); rowsR=random.sample(range(5),5-k); R=np.vstack([P[rowsP],R0[rowsR]])
 else:
  P=np.array(random.choice(pop)['K'],dtype=np.int64)%7; i=random.randrange(5); R[i]=P[random.randrange(5)]
 return R
def repair(K,rng,maxsteps=10):
 R=np.array(K,dtype=np.int64)%7
 if rref(R) is None: return None
 b=hit_bad(R)
 if b==0: return R
 for st in range(maxsteps):
  i=random.randrange(5); j=random.randrange(15); old=int(R[i,j]); new=random.randrange(7)
  if new==old: continue
  R2=R.copy(); R2[i,j]=new
  if rref(R2) is None: continue
  nb=hit_bad(R2)
  if nb<=b or random.random()<0.06: R=R2; b=nb
  if b==0: return R
 return None
def save(path,state):
 tmp=path+'.tmp'; json.dump(state,open(tmp,'w'),indent=1); os.replace(tmp,path)
def main():
 random.seed(2026127099); rng=random.Random(2026127099); np.random.seed(2026127099); start=time.time(); pop=[]; archive=[]; proposals=0; valid=0
 K12new=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int)
 K12_D141=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=int)
 K12_D141orig=np.array([[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]],dtype=int)
 K12_D153old=np.array([[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],dtype=int)
 K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int); K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int); L3=np.array([[1,2,3]],dtype=int)
 def prod(mats):
  tr=sum(M.shape[0] for M in mats); tc=sum(M.shape[1] for M in mats); K=np.zeros((tr,tc),dtype=int); r=c=0
  for M in mats: K[r:r+M.shape[0],c:c+M.shape[1]]=M; r+=M.shape[0]; c+=M.shape[1]
  return K
 def with_line(K12): return np.vstack([np.hstack([K12,np.zeros((4,3),dtype=int)]),np.hstack([np.zeros((1,12),dtype=int),L3])])
 n15record=np.array([[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]],dtype=int)
 n15finalrecord=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]],dtype=int)
 n15c=np.array([[1,0,0,0,0,2,2,0,0,4,0,0,0,3,3],[0,1,0,0,0,0,0,0,5,0,0,5,3,6,6],[0,0,1,0,0,0,0,0,0,0,4,2,0,3,5],[0,0,0,1,0,0,4,2,0,0,5,0,5,0,0],[0,0,0,0,1,0,0,0,0,0,0,0,0,5,4]],dtype=int)
 n15main=np.array([[1,0,0,0,0,2,0,5,0,0,0,4,2,0,0],[0,1,0,0,0,0,3,5,0,2,0,0,0,2,0],[0,0,1,0,0,0,0,0,2,0,0,0,0,3,0],[0,0,0,1,0,0,0,0,2,5,0,0,3,2,2],[0,0,0,0,1,0,0,5,0,0,4,0,0,0,0]],dtype=int)
 seeds={'n15baseline':with_line(K12new),'n15finalrecord':n15finalrecord,'n15newrecord':n15record,'n15c_record':n15c,'n15main_record':n15main,'old_n15_D141+L3':with_line(K12_D141),'D141orig+L3':with_line(K12_D141orig),'D153old+L3':with_line(K12_D153old),'n9best+n6min':prod([K9,K6]),'n9best+L3+L3':prod([K9,L3,L3]),'n6min+n9best':prod([K6,K9])}
 for nm,K in seeds.items():
  rec,info=evaluate(K); proposals+=1
  if rec:
   print('SEED',nm,'D',rec['D'],'Rphi',rec['R_phi'],'R2',rec['R2'],'Z',rec['Z'],flush=True); archive=add_archive(archive,rec); pop.append({'name':nm,'K':rec['K'],'R_phi':rec['R_phi'],'R2':rec['R2'],'D':rec['D']})
  else: print('SEEDFAIL',nm,info,flush=True)
 # random penalty annealing for novel hitting n15 subspaces (limited trials)
 def rand_penalty(steps=700):
  K=np.random.randint(0,7,size=(5,15),dtype=np.int64)
  while rref(K) is None: K=np.random.randint(0,7,size=(5,15),dtype=np.int64)
  b=hit_bad(K); T0=3.0
  for st in range(steps):
   i=random.randrange(5); j=random.randrange(15); old=int(K[i,j]); new=random.randrange(7)
   if new==old: continue
   K2=K.copy(); K2[i,j]=new
   if rref(K2) is None: continue
   nb=hit_bad(K2); temp=max(.03,T0*(1-st/steps))
   if nb<=b or random.random()<math.exp(-(nb-b)/temp): K=K2; b=nb
   if b==0: return K
  return None
 random_hits=0
 for trial in range(2):
  K=rand_penalty(700); proposals+=700
  if K is not None:
   random_hits+=1; rec,info=evaluate(K); valid+= rec is not None
   if rec:
    print('RANDHIT',trial,'D',rec['D'],'Rphi',rec['R_phi'],'R2',rec['R2'],flush=True); archive=add_archive(archive,rec); pop.append({'name':f'rand{trial}','K':rec['K'],'R_phi':rec['R_phi'],'R2':rec['R2'],'D':rec['D']})
 print('INIT archive',len(archive),'pop',len(pop),'random_hits',random_hits,'sec',round(time.time()-start,2),flush=True)
 pop=sorted(pop,key=lambda x:x['R_phi']); dp={}; p2=[]
 for r in pop:
  k=(r['D'],round(r['R_phi'],10)); dp[k]=dp.get(k,0)+1
  if dp[k]<=2: p2.append(r)
 pop=p2[:40]
 best=archive[0] if archive else None; baseline=best['R_phi']; nchains=20; L=420
 for ch in range(nchains):
  if ch%6==0: sk=seeds['n15finalrecord']
  elif ch%6==1: sk=seeds['n15finalrecord']
  elif ch%6==2: sk=seeds['n15newrecord']
  elif ch%6==3 and len(archive)>5: sk=random.choice(archive[5:min(20,len(archive))])['K'] if len(archive)>20 else random.choice(archive[5:])['K']
  elif ch%6==4: sk=random.choice([seeds['n15c_record'],seeds['n15main_record'],seeds['old_n15_D141+L3'],seeds['D153old+L3']])
  else: sk=random.choice(archive[:min(15,len(archive))])['K']
  cr,info=evaluate(sk); proposals+=1
  if cr is None: continue
  valid+=1; cur=np.array(cr['K'],dtype=np.int64); cval=cr['R_phi']; T0=random.choice([.004,.008,.015,.025])
  for st in range(L):
   K2=proposal(cur,pop,rng); proposals+=1
   if rref(K2) is None: continue
   if hit_bad(K2)!=0:
    K2=repair(K2,rng)
    if K2 is None: continue
   rec,info=evaluate(K2); valid+= rec is not None
   if rec is None: continue
   archive=add_archive(archive,rec)
   if rec['R_phi']<best['R_phi']-1e-9:
    best=rec; print('*** IMPROVED ***',ch,st,'Rphi',best['R_phi'],'R2',best['R2'],'D',best['D'],'sec',round(time.time()-start,1),'K',best['K'],flush=True)
   temp=T0*(1-st/L)+1e-5
   if rec['R_phi']<cval or random.random()<math.exp(-(rec['R_phi']-cval)/temp):
    cur=np.array(rec['K'],dtype=np.int64); cval=rec['R_phi']
   if proposals%1500<2:
    save(os.path.join(OUT,'03_deep_final_state_c.json'),{'proposals':proposals,'valid_evaluated':valid,'unique_valid':len(cache),'seconds':round(time.time()-start,2),'best':best,'archive_top50':archive[:50],'archive_len':len(archive),'chain':ch,'step':st,'complete':False})
  print('CHAIN',ch,'bestchain',round(cval,9),'globalbest',round(best['R_phi'],9),'D',best['D'],'archive',len(archive),'props',proposals,'valid',valid,'sec',round(time.time()-start,2),flush=True)
  if ch%2==0: save(os.path.join(OUT,'03_deep_final_state_c.json'),{'proposals':proposals,'valid_evaluated':valid,'unique_valid':len(cache),'seconds':round(time.time()-start,2),'best':best,'archive_top50':archive[:50],'archive_len':len(archive),'chain':ch,'step':L,'complete':False})
 state={'proposals':proposals,'valid_evaluated':valid,'unique_valid':len(cache),'seconds':round(time.time()-start,2),'best':best,'archive_top50':archive[:50],'archive_len':len(archive),'random_hits':random_hits,'complete':True}; save(os.path.join(OUT,'03_deep_final_state_c.json'),state); print('DONE proposals',proposals,'valid',valid,'uniq',len(cache),'best',best['R_phi'],'D',best['D'],'sec',state['seconds'],flush=True)
if __name__=='__main__': main()