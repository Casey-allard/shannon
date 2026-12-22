"""02_gauge_sa.py -- structural/gauge SA/ILS on current n27 D84931; full-kernel MITM13+14 D rebuild; exact bitmask full hitting on candidates passing sample screen."""
import itertools,json,math,os,random,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n27_full_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
spec2=importlib.util.spec_from_file_location('hb',os.path.join(HERE,'hit_bitmask.py')); hb=importlib.util.module_from_spec(spec2); spec2.loader.exec_module(hb)
Kseed=lib.n27.K27.copy()
def rank_mod7(K):
 M=np.array(K,dtype=np.int64)%7; r=0; m,n=M.shape
 for c in range(n):
  piv=None
  for i in range(r,m):
   if M[i,c]%7: piv=i; break
  if piv is None: continue
  if piv!=r: M[[r,piv]]=M[[piv,r]]
  inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(m):
   if i!=r and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[r])%7
  r+=1
  if r==m: break
 return r,M
def random_gauge(K,rng):
 R=np.array(K,dtype=np.int64)%7
 for _ in range(15):
  i=rng.randrange(9); j=rng.randrange(9)
  if i==j: R[i]=(R[i]*rng.choice([2,3,4,5,6]))%7
  else: R[i]=(R[i]+rng.choice(range(1,7))*R[j])%7
 return R
def proposal(K,rng,archive):
 R=np.array(K,dtype=np.int64)%7; typ=rng.random()
 if typ<.32:
  i=rng.randrange(9); j=rng.randrange(27); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.46:
  for _ in range(2):
   i=rng.randrange(9); j=rng.randrange(27); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.64:
  j,k=rng.sample(range(27),2); a=rng.choice([1,2,3,4,5,6]); R[:,j]=(R[:,j]+a*R[:,k])%7
 elif typ<.78:
  j=rng.randrange(27); R[:,j]=np.array([rng.randrange(7) for _ in range(9)],dtype=np.int64)
 elif typ<.88:
  if archive and rng.random()<0.7:
   P=np.array(rng.choice(archive)['K'],dtype=np.int64)%7; i=rng.randrange(9); R[i]=P[rng.randrange(9)]
  else:
   i=rng.randrange(9); j=rng.randrange(9); R[i]=(R[i]+rng.choice([1,2,3,4,5,6])*R[j])%7
 elif typ<.95:
  # coupled row+column edit
  i=rng.randrange(9); j=rng.randrange(27); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7; k=rng.randrange(27); R[:,k]=(R[:,k]+R[:,j])%7
 else:
  # line-block twist: modify last6 columns via combination
  j=rng.randrange(27); k=rng.randrange(21,27); a=rng.choice([1,2,3,4,5,6]); R[:,j]=(R[:,j]+a*R[:,k])%7
 return R
# fixed sample screen of coefficients for quick rejection
rngS=np.random.default_rng(20261283); S=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int16); rest=rngS.integers(0,7,size=(4000,6),dtype=np.int16); SAMP=np.hstack([S[:min(len(S),4000)],rest[:min(len(S),4000)]]); SAMP=SAMP[:,:9] if SAMP.shape[1]==9 else SAMP
# simpler generate 3000 random full F7^9 rows
SAMP=rngS.integers(0,7,size=(3000,9),dtype=np.int16)
def sample_pass(K):
 Kv=(SAMP@(np.array(K,dtype=np.int16)%7))%7; return bool(np.all(np.any((Kv==3)|(Kv==4),axis=1)))
def eval_struct(K,counters):
 t=time.time(); counters['proposals']+=1; r,M=rank_mod7(K)
 if r<9: counters['rank_reject']+=1; return None,{'reason':'rank<9','rank':r}
 counters['rank9']+=1
 if not sample_pass(K): counters['screen_reject']+=1; return None,{'reason':'sample_screen_reject','sec':round(time.time()-t,2)}
 counters['screen_pass']+=1
 h=hb.hit_counts_bitmask(K,split=4); counters['full_bitmask_checks']+=1
 if h['bad_nonzero']!=0:
  counters['hit_reject']+=1; return None,{'reason':'not_hitting_full','bad_nonzero':h['bad_nonzero'],'sec':round(time.time()-t,2)}
 counters['hit_pass']+=1
 D,wt=lib.buildD(K); w=lib.n27.weights_from_wt(wt); s=lib.stats_fast_safe(D,w,27); counters['D_rebuilds']+=1; counters['stats_evals']+=1; counters['sec_eval']+=time.time()-t
 return {'K':(np.array(K,dtype=int)%7).tolist(),'D':int(len(D)),'Z':float(w.sum()),'R_phi':s['R_phi'],'R2':s['R2'],'R_J':s['R_J'],'R_full':s['R_full'],'E_a':s['E_a'],'target':s['target'],'C_full':s['C_full'],'EC':s['EC'],'rank':9,'hitting':h,'D_rebuild_method':'full-kernel MITM13+14 arbitrary K27'}, {'sec':round(time.time()-t,2),'D':int(len(D))}
def save(path,state):
 tmp=path+'.tmp'; json.dump(state,open(tmp,'w'),indent=1); os.replace(tmp,path)
def main():
 tag=os.environ.get('TAG','main'); rng=random.Random(20261283+sum(ord(c) for c in tag)); np.random.seed(20261283+sum(ord(c) for c in tag)); t0=time.time(); statefile=os.path.join(OUT,'02_state.json' if tag=='main' else f'02_state_{tag}.json')
 counters={'proposals':0,'rank_reject':0,'rank9':0,'screen_reject':0,'screen_pass':0,'full_bitmask_checks':0,'hit_reject':0,'hit_pass':0,'D_rebuilds':0,'stats_evals':0,'sec_eval':0.0}
 seed=json.load(open(os.path.join(OUT,'01_seed_validation.json'))); base={'K':seed['K27_original'],'D':seed['D'],'Z':seed['Z'],'R_phi':seed['stats_safe']['R_phi'],'R2':seed['stats_safe']['R2'],'R_J':seed['stats_safe']['R_J'],'R_full':seed['stats_safe']['R_full'],'E_a':seed['stats_safe']['E_a'],'target':seed['stats_safe']['target'],'C_full':seed['stats_safe']['C_full'],'EC':seed['stats_safe']['EC'],'rank':9,'hitting':seed['bitmask_hitting'],'D_rebuild_method':'full-kernel MITM13+14'}
 archive=[base]; best=base; history=[]; print('SEED',tag,base['R_phi'],base['D'],flush=True); save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':False})
 for ch in range(14):
  if ch%5==0: K=Kseed.copy()
  elif ch%5 in (1,2): K=random_gauge(Kseed,rng)
  elif ch%5==3 and archive: K=random_gauge(np.array(rng.choice(archive[:min(5,len(archive))])['K'],dtype=np.int64),rng)
  else: K=np.array(best['K'],dtype=np.int64)
  if ch>0:
   # evaluate chain start if structural/random gauge? row GL same D, skip full eval; begin mutations
   pass
  cur=base; curval=base['R_phi']; T0=rng.choice([.002,.005,.01,.02]); L=8
  for st in range(L):
   K2=proposal(np.array(base['K'] if ch==0 else (cur['K'] if isinstance(cur,dict) else K),dtype=np.int64),rng,archive) if False else proposal(np.array(K,dtype=np.int64),rng,archive)
   # perturb current solution rather than always chain init after accepted moves
   if st>0: K2=proposal(np.array(cur['K'],dtype=np.int64),rng,archive)
   rec,info=eval_struct(K2,counters)
   if rec is None:
    continue
   # archive top20
   cards=archive+[rec]; cards.sort(key=lambda r:r['R_phi']); au=[]; seen=set()
   for rr in cards:
    kk=tuple(sum(rr['K'],[]));
    if kk in seen: continue
    seen.add(kk); au.append(rr)
    if len(au)>=20: break
   archive=au
   if rec['R_phi']<best['R_phi']-1e-12:
    best=rec; history.append({'chain':ch,'step':st,'seconds':round(time.time()-t0,2),'K':best['K'],'D':best['D'],'R_phi':best['R_phi'],'R2':best['R2'],'R_J':best['R_J']}); print('*** IMPROVED ***',tag,ch,st,'Rphi',best['R_phi'],'R2',best['R2'],'D',best['D'],'sec',round(time.time()-t0,1),flush=True)
   temp=T0*(1-st/L)+1e-5
   if rec['R_phi']<curval or rng.random()<math.exp(-(rec['R_phi']-curval)/temp): cur=rec; curval=rec['R_phi']
   save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':st,'seconds':round(time.time()-t0,2),'complete':False})
   print('EVAL',tag,'ch',ch,'st',st,'Rphi',round(rec['R_phi'],9),'D',rec['D'],'sec',info['sec'],'best',round(best['R_phi'],9),flush=True)
  print('CHAIN',tag,ch,'bestchain',round(curval,9),'globalbest',round(best['R_phi'],9),'D',best['D'],'counts',counters,'sec',round(time.time()-t0,1),flush=True)
  save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':L,'seconds':round(time.time()-t0,2),'complete':False})
 state={'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':True}; save(statefile,state); print('DONE',tag,'best',best['R_phi'],'D',best['D'],'sec',state['seconds'],flush=True)
if __name__=='__main__': main()
