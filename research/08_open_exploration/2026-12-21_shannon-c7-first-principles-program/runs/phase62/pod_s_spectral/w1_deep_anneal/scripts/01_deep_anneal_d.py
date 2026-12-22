"""02_anneal_diverse.py -- diversity-aware multi-restart simulated annealing / repair search
from D153 and seeds; checkpoints outputs/01_deep_state_d.json."""
import importlib.util,json,math,os,random,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('base',os.path.join(HERE,'base_anneal.py')); base=importlib.util.module_from_spec(spec); spec.loader.exec_module(base)
base.SEEDS['NEW_RECORD']=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
rref=base.rref; hit_bad=base.hit_bad; buildD=base.buildD; evaluate=base.evaluate; SEEDS=base.SEEDS
cache=base._cached
def dkey(rec): return (int(rec['D']), round(float(rec['R_phi']),10))
def add_archive(archive,rec,cap_per_key=3,maxlen=400):
 if rec is None: return archive
 # dedupe exact K key first
 kk=tuple(sum(rec['K'],[]))
 archive=[r for r in archive if tuple(sum(r['K'],[]))!=kk]
 archive.append(rec); archive.sort(key=lambda x:x['R_phi'])
 counts={}; out=[]
 for r in archive:
  k=dkey(r); counts[k]=counts.get(k,0)+1
  if counts[k]<=cap_per_key: out.append(r)
  if len(out)>=maxlen: break
 return out
def proposal(K,pop,rng):
 R=np.array(K,dtype=np.int64)%7; typ=random.random()
 if typ<0.38:
  for _ in range(1):
   i=random.randrange(4); j=random.randrange(12); R[i,j]=(int(R[i,j])+random.choice([1,2,3,4,5,6]))%7
 elif typ<0.55:
  for _ in range(2):
   i=random.randrange(4); j=random.randrange(12); R[i,j]=(int(R[i,j])+random.choice([1,2,3,4,5,6]))%7
 elif typ<0.65:
  j,k=random.sample(range(12),2); R[:,[j,k]]=R[:,[k,j]]
 elif typ<0.72:
  perm=list(range(12)); random.shuffle(perm); R=R[:,perm]
 elif typ<0.93:
  P=np.array(random.choice(pop)['K'],dtype=np.int64)%7; R0=R.copy(); k=random.choice([1,2]); rowsP=random.sample(range(4),k); rowsR=random.sample(range(4),4-k); R=np.vstack([P[rowsP],R0[rowsR]])
 else:
  P=np.array(random.choice(pop)['K'],dtype=np.int64)%7; i=random.randrange(4); R[i]=P[random.randrange(4)]
 return R
def repair(K,rng,maxsteps=14):
 """Random wall-climb reducing hitting bad count from arbitrary rank4 K."""
 R=np.array(K,dtype=np.int64)%7
 if rref(R) is None: return None
 b=hit_bad(R)
 if b==0: return R
 for st in range(maxsteps):
  i=random.randrange(4); j=random.randrange(12); old=int(R[i,j]); new=random.randrange(7)
  if new==old: continue
  R2=R.copy(); R2[i,j]=new
  if rref(R2) is None: continue
  nb=hit_bad(R2)
  if nb<=b or random.random()<0.08: R=R2; b=nb
  if b==0: return R
 return None
def save(path,state):
 tmp=path+'.tmp'; json.dump(state,open(tmp,'w'),indent=1); os.replace(tmp,path)
def main():
 random.seed(20261262100); rng=random.Random(20261262100); np.random.seed(20261262100); start=time.time(); pop=[]; archive=[]; proposals=0; valid=0
 # evaluate seeds
 for nm,K in SEEDS.items():
  rec,info=evaluate(K); proposals+=1
  if rec:
   print('SEED',nm,'D',rec['D'],'Rphi',rec['R_phi'],'R2',rec['R2'],flush=True); archive=add_archive(archive,rec); pop.append({'name':nm,'K':rec['K'],'R_phi':rec['R_phi'],'R2':rec['R2'],'D':rec['D']})
  else: print('SEEDFAIL',nm,info,flush=True)
 # generate some novel random hitting subspaces via penalty annealing
 def rand_penalty(steps=1200):
  K=np.random.randint(0,7,size=(4,12),dtype=np.int64)
  while rref(K) is None: K=np.random.randint(0,7,size=(4,12),dtype=np.int64)
  b=hit_bad(K); T0=2.5
  for st in range(steps):
   i=random.randrange(4); j=random.randrange(12); old=int(K[i,j]); new=random.randrange(7)
   if new==old: continue
   K2=K.copy(); K2[i,j]=new
   if rref(K2) is None: continue
   nb=hit_bad(K2); temp=max(0.03,T0*(1-st/steps))
   if nb<=b or random.random()<math.exp(-(nb-b)/temp): K=K2; b=nb
   if b==0: return K
  return None
 random_hits=0
 for trial in range(14):
  K=rand_penalty(1200); proposals+=1200
  if K is not None:
   random_hits+=1; rec,info=evaluate(K); valid+= (rec is not None)
   if rec:
    print('RANDHIT',trial,'D',rec['D'],'Rphi',rec['R_phi'],'R2',rec['R2'],flush=True); archive=add_archive(archive,rec); pop.append({'name':f'rand{trial}','K':rec['K'],'R_phi':rec['R_phi'],'R2':rec['R2'],'D':rec['D']})
 print('INIT archive',len(archive),'pop',len(pop),'random_hits',random_hits,'sec',round(time.time()-start,2),flush=True)
 # keep pop diverse: sort by Rphi but cap dkey
 pop=sorted(pop,key=lambda x:x['R_phi']); dp={}; p2=[]
 for r in pop:
  k=(r['D'],round(r['R_phi'],10)); dp[k]=dp.get(k,0)+1
  if dp[k]<=2: p2.append(r)
 pop=p2[:40]
 # multi-restart SA chains
 nchains=44; L=1400; best=archive[0] if archive else None; baseline=evaluate(base.SEEDS['NEW_RECORD'])[0]['R_phi']
 for ch in range(nchains):
  # alternate starts: D153, K6r2, Kstar2, random seeds/archive top distinct
  if ch%7==0: sk=base.SEEDS['NEW_RECORD']
  elif ch==1: sk=base.SEEDS['K6r2']
  elif ch==2: sk=base.SEEDS['Kstar2']
  elif ch%5==3: sk=random.choice(pop)['K']
  elif ch%5==4 and len(archive)>5: sk=random.choice(archive[min(30,len(archive)):])['K'] if len(archive)>30 else random.choice(archive)['K']
  else: sk=random.choice(archive[:min(40,len(archive))])['K']
  cr,info=evaluate(sk); proposals+=1
  if cr is None: continue
  valid+=1; cur=np.array(cr['K'],dtype=np.int64); cval=cr['R_phi']; T0=random.choice([0.002,0.004,0.008,0.015,0.025,0.04]); tchain=time.time()
  for st in range(L):
   K2=proposal(cur,pop,rng); proposals+=1
   if rref(K2) is None: continue
   if hit_bad(K2)!=0:
    K2=repair(K2,rng)
    if K2 is None: continue
   rec,info=evaluate(K2); valid+= (rec is not None)
   if rec is None: continue
   archive=add_archive(archive,rec)
   # if new global best by small tolerance (not just sym noise)
   if rec['R_phi']<best['R_phi']-1e-9:
    best=rec; print('*** IMPROVED ***',ch,st,'Rphi',best['R_phi'],'R2',best['R2'],'D',best['D'],'sec',round(time.time()-start,1),'K',best['K'],flush=True)
   temp=T0*(1-st/L)+1e-5
   if rec['R_phi']<cval or random.random()<math.exp(-(rec['R_phi']-cval)/temp):
    cur=np.array(rec['K'],dtype=np.int64); cval=rec['R_phi']
   if proposals%1200<2:
    save(os.path.join(OUT,'01_deep_state_d.json'),{'proposals':proposals,'valid_evaluated':valid,'unique_valid':len(cache),'seconds':round(time.time()-start,2),'best':best,'archive_top50':archive[:50],'archive_len':len(archive),'chain':ch,'step':st,'complete':False})
  print('CHAIN',ch,'bestchain',round(cval,9),'globalbest',round(best['R_phi'],9),'D',best['D'],'archive',len(archive),'props',proposals,'valid',valid,'sec',round(time.time()-start,2),flush=True)
  if ch%2==0: save(os.path.join(OUT,'01_deep_state_d.json'),{'proposals':proposals,'valid_evaluated':valid,'unique_valid':len(cache),'seconds':round(time.time()-start,2),'best':best,'archive_top50':archive[:50],'archive_len':len(archive),'chain':ch,'step':L,'complete':False})
 state={'proposals':proposals,'valid_evaluated':valid,'unique_valid':len(cache),'seconds':round(time.time()-start,2),'best':best,'archive_top50':archive[:50],'archive_len':len(archive),'random_hits':random_hits,'complete':True}; save(os.path.join(OUT,'01_deep_state_d.json'),state); print('DONE proposals',proposals,'valid',valid,'uniq',len(cache),'best',best['R_phi'],'D',best['D'],'sec',state['seconds'],flush=True)
if __name__=='__main__': main()
