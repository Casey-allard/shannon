"""01_anneal_n21.py -- n21 full-MITM SA/repair from ORDERED D7317 record .967705039632."""
import importlib.util,itertools,json,math,os,random,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n21_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
rref=lib.rref; hit_bad=lib.hit_bad; evaluate=lib.evaluate; cache=lib._cached
def dkey(rec): return (int(rec['D']),round(float(rec['R_phi']),10))
def add_archive(archive,rec,cap=3,maxlen=250):
 if rec is None: return archive
 kk=tuple(sum(rec['K'],[])); archive=[r for r in archive if tuple(sum(r['K'],[]))!=kk]; archive.append(rec); archive.sort(key=lambda x:x['R_phi'])
 counts={}; out=[]
 for r in archive:
  k=dkey(r); counts[k]=counts.get(k,0)+1
  if counts[k]<=cap: out.append(r)
  if len(out)>=maxlen: break
 return out
def proposal(K,pop):
 R=np.array(K,dtype=np.int64)%7; typ=random.random(); known=False
 if typ<.34:
  i=random.randrange(7); j=random.randrange(21); R[i,j]=(int(R[i,j])+random.choice([1,2,3,4,5,6]))%7
 elif typ<.47:
  for _ in range(2):
   i=random.randrange(7); j=random.randrange(21); R[i,j]=(int(R[i,j])+random.choice([1,2,3,4,5,6]))%7
 elif typ<.62:
  j,k=random.sample(range(21),2); R[:,[j,k]]=R[:,[k,j]]; known=True
 elif typ<.74:
  perm=list(range(21)); random.shuffle(perm); R=R[:,perm]; known=True
 elif typ<.79:
  j=random.randrange(21); R[:,j]=(R[:,j]*random.choice([2,3,4,5,6]))%7; known=True
 elif typ<.96:
  P=np.array(random.choice(pop)['K'],dtype=np.int64)%7; R0=R.copy(); k=random.choice([1,2,3]); rowsP=random.sample(range(7),k); rowsR=random.sample(range(7),7-k); R=np.vstack([P[rowsP],R0[rowsR]])
 else:
  P=np.array(random.choice(pop)['K'],dtype=np.int64)%7; i=random.randrange(7); R[i]=P[random.randrange(7)]
 return R,known
def repair_sample(K,maxsteps=12):
 R=np.array(K,dtype=np.int64)%7
 if rref(R) is None: return None
 b=hit_bad(R,False)
 if b==0: return R
 for st in range(maxsteps):
  i=random.randrange(7); j=random.randrange(21); old=int(R[i,j]); new=random.randrange(7)
  if new==old: continue
  R2=R.copy(); R2[i,j]=new
  if rref(R2) is None: continue
  nb=hit_bad(R2,False)
  if nb<=b or random.random()<0.05: R=R2; b=nb
  if b==0: return R
 return None
def save(path,state):
 tmp=path+'.tmp'; json.dump(state,open(tmp,'w'),indent=1); os.replace(tmp,path)
def main():
 random.seed(2026127899); np.random.seed(2026127899); start=time.time(); pop=[]; archive=[]; proposals=0; valid=0
 Kordered=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=int)
 K7015=np.array([[1,0,0,0,0,0,0,6,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,0,4,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,0,3,5,0,0,0,0,0,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,5,3,0,0,4,3,0,4,6,1,0,0,0],[0,0,0,0,0,0,1,0,0,2,0,0,0,2,0,4,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=int)
 KorderedD7633=np.array([[1,0,0,0,0,0,3,0,0,0,5,0,1,0,4,0,0,2,0,1,0],[0,1,0,0,0,0,2,0,0,0,0,0,6,0,0,0,0,0,3,3,0],[0,0,1,0,0,0,0,0,5,0,0,3,0,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,4,0,3,0,4,6,0,0,2,0,0,6,0,1],[0,0,0,0,1,0,0,0,0,0,3,0,0,2,0,0,0,0,2,0,0],[0,0,0,0,0,1,0,2,0,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,5,0,0,0,1,0,3,0,0]],dtype=int)
 Kprev960679=np.array([[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]],dtype=int)
 Kold9633=np.array([[1,0,0,0,0,0,0,1,0,0,0,0,0,2,1,5,0,0,0,3,4],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,0,5,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,3,2,6,3,0,0,6,0,3,0,6,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,4,2,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,0,5,0,0,0,3,0,0]],dtype=int)
 Kbase=np.array([[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]],dtype=int)
 K6207=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0,0,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0,0,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5,0,0,0],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=int)
 K15=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]],dtype=int); K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int); K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int); K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int)
 def blockdiag(mats):
  tr=sum(M.shape[0] for M in mats); tc=sum(M.shape[1] for M in mats); K=np.zeros((tr,tc),dtype=int); r=c=0
  for M in mats: K[r:r+M.shape[0],c:c+M.shape[1]]=M; r+=M.shape[0]; c+=M.shape[1]
  return K
 seeds={'n21_current_D7721':Kordered,'n21_D7015':K7015,'n21_ordered_D7633_959411':KorderedD7633,'n21_old_D7633_964476':Kold9633,'n21_base_D7317':Kbase,'n21_D6207':K6207,'n21_D6193':blockdiag([K15,K6]),'n21_D6273':blockdiag([K12,K9])}
 for nm,K in seeds.items():
  rec,info=evaluate(K); proposals+=1
  if rec:
   print('SEED',nm,'D',rec['D'],'Rphi',rec['R_phi'],'R2',rec['R2'],'Z',rec['Z'],flush=True); archive=add_archive(archive,rec); pop.append({'name':nm,'K':rec['K'],'R_phi':rec['R_phi'],'R2':rec['R2'],'D':rec['D']})
  else: sk=random.choice(archive[:min(15,len(archive))])['K'] if ch%7==6 else (random.choice(archive[5:min(20,len(archive))])['K'] if len(archive)>5 else random.choice(archive)['K'])
 print('INIT archive',len(archive),'sec',round(time.time()-start,2),flush=True)
 pop=sorted(pop,key=lambda x:x['R_phi']); best=archive[0] if archive else None; nchains=16; L=280
 for ch in range(nchains):
  if ch%7==0 or ch%7==1: sk=seeds['n21_current_D7721']
  elif ch%7==2: sk=seeds['n21_D7015']
  elif ch%7==3: sk=seeds['n21_ordered_D7633_959411']
  elif ch%7==4: sk=seeds['n21_old_D7633_964476']
  else: sk=random.choice(archive[:min(15,len(archive))])['K'] if ch%7==6 else (random.choice(archive[5:min(20,len(archive))])['K'] if len(archive)>5 else random.choice(archive)['K'])
  cr,info=evaluate(sk); proposals+=1
  if cr is None: continue
  valid+=1; cur=np.array(cr['K'],dtype=np.int64); cval=cr['R_phi']; T0=random.choice([.002,.004,.008,.015])
  for st in range(L):
   K2,known=proposal(cur,pop); proposals+=1
   if rref(K2) is None: continue
   if not known and hit_bad(K2,False)!=0:
    K2=repair_sample(K2)
    if K2 is None: continue
    known=False
   rec,info=evaluate(K2,assume_hit=known); valid+= rec is not None
   if rec is None: continue
   archive=add_archive(archive,rec)
   if rec['R_phi']<best['R_phi']-1e-9:
    best=rec; print('*** IMPROVED ***',ch,st,'Rphi',best['R_phi'],'R2',best['R2'],'D',best['D'],'sec',round(time.time()-start,1),'K',best['K'],flush=True); save(os.path.join(OUT,'01_n21_best_so_far_c.json'),{'best':best,'chain':ch,'step':st,'seconds':round(time.time()-start,2)})
   temp=T0*(1-st/L)+1e-5
   if rec['R_phi']<cval or random.random()<math.exp(-(rec['R_phi']-cval)/temp):
    cur=np.array(rec['K'],dtype=np.int64); cval=rec['R_phi']
   if proposals%1000<2:
    save(os.path.join(OUT,'01_n21_state_c.json'),{'proposals':proposals,'valid_evaluated':valid,'unique_valid':len(cache),'seconds':round(time.time()-start,2),'best':best,'archive_top50':archive[:50],'archive_len':len(archive),'chain':ch,'step':st,'complete':False})
  print('CHAIN',ch,'bestchain',round(cval,9),'globalbest',round(best['R_phi'],9),'D',best['D'],'archive',len(archive),'props',proposals,'valid',valid,'sec',round(time.time()-start,2),flush=True)
  save(os.path.join(OUT,'01_n21_state_c.json'),{'proposals':proposals,'valid_evaluated':valid,'unique_valid':len(cache),'seconds':round(time.time()-start,2),'best':best,'archive_top50':archive[:50],'archive_len':len(archive),'chain':ch,'step':L,'complete':False})
 state={'proposals':proposals,'valid_evaluated':valid,'unique_valid':len(cache),'seconds':round(time.time()-start,2),'best':best,'archive_top50':archive[:50],'archive_len':len(archive),'complete':True}; save(os.path.join(OUT,'01_n21_state_c.json'),state); print('DONE',proposals,valid,len(cache),best['R_phi'],best['D'],state['seconds'],flush=True)
if __name__=='__main__': main()