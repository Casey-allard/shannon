"""01_gauge_sa.py -- random-gauge structural SA/ILS on n24 rank8; FULL hitting5764800 + full-kernel MITM12+12 D rebuilt per rank8 candidate."""
import json,math,os,random,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n24_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=int)
K24seed=np.zeros((8,24),dtype=int); K24seed[:7,:21]=K21; K24seed[7,21:]=[1,2,3]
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
def rref_key(K):
 r,M=rank_mod7(K); return r,M.astype(np.uint8).tobytes()
def random_gauge(K,rng):
 R=np.array(K,dtype=np.int64)%7
 # random invertible row GL8: 12 elementary row operations
 for _ in range(12):
  i=rng.randrange(8); j=rng.randrange(8)
  if i==j: R[i]=(R[i]*rng.choice([2,3,4,5,6]))%7
  else: R[i]=(R[i]+rng.choice(range(1,7))*R[j])%7
 # random column permutation and sign flips
 perm=list(range(24)); rng.shuffle(perm); R=R[:,perm]
 for j in range(24):
  if rng.random()<0.5: R[:,j]=(R[:,j]*6)%7
 return R
def proposal(K,rng,archive):
 R=np.array(K,dtype=np.int64)%7; typ=rng.random()
 if typ<.22:
  i=rng.randrange(8); j=rng.randrange(24); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.34:
  for _ in range(2):
   i=rng.randrange(8); j=rng.randrange(24); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.50:
  j=rng.randrange(24); R[:,j]=np.array([rng.randrange(7) for _ in range(8)],dtype=np.int64)
 elif typ<.64:
  j,k=rng.sample(range(24),2); a=rng.choice([1,2,3,4,5,6]); R[:,j]=(R[:,j]+a*R[:,k])%7
 elif typ<.72:
  # shear/twist between last3 line coordinates and earlier block: column operation
  j,k=rng.sample(range(24),2); a=rng.choice([1,2,3,4,5,6]); R[:,k]=(R[:,k]+a*R[:,j])%7
 elif typ<.82:
  # random invertible row GL / basis gauge (rowspace unchanged; full eval still done per candidate)
  R=random_gauge(R,rng)
 elif typ<.92:
  # crossover/row replacement from archive
  if archive and rng.random()<0.7:
   P=np.array(rng.choice(archive)['K'],dtype=np.int64)%7; i=rng.randrange(8); R[i]=P[rng.randrange(8)]
  else:
   i=rng.randrange(8); j=rng.randrange(8); a=rng.choice([1,2,3,4,5,6]); R[i]=(R[i]+a*R[j])%7
 else:
  j,k=rng.sample(range(24),2); R[:,[j,k]]=R[:,[k,j]]
 return R
def eval_full(K,counters):
 t=time.time(); r,M=rank_mod7(K); counters['proposals']+=1
 if r<8: counters['rank_reject']+=1; return None,{'reason':'rank<8','rank':r,'sec':round(time.time()-t,2)}
 counters['rank8_evaluated']+=1
 h=lib.hit_bad_full_fast(K); counters['full_hitting_checks']+=1; counters['hit_tuples_checked']+=h['total_coeff_tuples']
 if h['bad_nonzero']!=0:
  counters['hit_reject']+=1; counters['sec_eval']+=time.time()-t; return None,{'reason':'not_hitting','hit_bad_nonzero':h['bad_nonzero'],'sec':round(time.time()-t,2)}
 D,wt=lib.buildD(K); w=lib.weights_from_wt(wt); s=lib.stats_fast_safe(D,w,24); counters['hit_pass']+=1; counters['D_builds']+=1; counters['stats_evals']+=1; counters['sec_eval']+=time.time()-t
 rec={'K':(np.array(K,dtype=int)%7).tolist(),'D':int(len(D)),'Z':float(w.sum()),'R_phi':s['R_phi'],'R2':s['R2'],'R_J':s['R_J'],'R_full':s['R_full'],'E_a':s['E_a'],'target':s['target'],'C_full':s['C_full'],'EC':s['EC'],'rank':8,'hitting':h,'D_rebuild_method':'full-kernel MITM12+12 all F7^8 syndromes'}; return rec,{'sec':round(time.time()-t,2),'D':int(len(D))}
def save(path,state):
 tmp=path+'.tmp'; json.dump(state,open(tmp,'w'),indent=1); os.replace(tmp,path)
def main():
 tag=os.environ.get('TAG','main'); rng=random.Random(20261282+sum(ord(c) for c in tag)); np.random.seed(20261282+sum(ord(c) for c in tag)); t0=time.time()
 statefile=os.path.join(OUT,'01_state.json' if tag=='main' else f'01_state_{tag}.json')
 counters={'proposals':0,'rank_reject':0,'rank8_evaluated':0,'hit_reject':0,'hit_pass':0,'full_hitting_checks':0,'hit_tuples_checked':0,'D_builds':0,'stats_evals':0,'sec_eval':0.0}
 # baseline full evaluation
 base,info=eval_full(K24seed,counters); print('SEED',tag,'D',base['D'],'Rphi',base['R_phi'],'R2',base['R2'],'sec',info,flush=True)
 archive=[base]; best=base; history=[]; cachekeys=set()
 def add_archive(rec):
  nonlocal archive
  cards=archive+[rec]; cards.sort(key=lambda r:r['R_phi']); archive=[]; seen=set()
  for r in cards:
   # keep top20 distinct RREF K; store K as produced (gauge may differ but same rowspace)
   k=tuple(sum(r['K'],[]));
   if k in seen: continue
   seen.add(k); archive.append(r)
   if len(archive)>=20: break
  return archive
 basekey=rref_key(K24seed);
 for ch in range(30):
  # initialize: baseline or random gauge/best/archive
  if ch%6==0: K=K24seed.copy()
  elif ch%6 in (1,2): K=random_gauge(K24seed,rng)
  elif ch%6==3: K=np.array(rng.choice(archive[:min(6,len(archive))])['K'],dtype=np.int64)
  elif ch%6==4: K=random_gauge(np.array(rng.choice(archive[:min(10,len(archive))])['K'],dtype=np.int64),rng)
  else: K=np.array(best['K'],dtype=np.int64)
  rec,info=eval_full(K,counters)
  if rec is None:
   print('INIT_FAIL',ch,info,flush=True); continue
  cur=rec; curval=cur['R_phi']; add_archive(cur); T0=rng.choice([.003,.006,.012,.02]); L=18
  for st in range(L):
   K2=proposal(np.array(cur['K'],dtype=np.int64),rng,archive); rec,info=eval_full(K2,counters)
   if rec is None: continue
   add_archive(rec)
   if rec['R_phi']<best['R_phi']-1e-12:
    best=rec; history.append({'chain':ch,'step':st,'seconds':round(time.time()-t0,2),'K':best['K'],'D':best['D'],'R_phi':best['R_phi'],'R2':best['R2'],'R_J':best['R_J']}); print('*** IMPROVED ***',tag,ch,st,'Rphi',best['R_phi'],'R2',best['R2'],'D',best['D'],'sec',round(time.time()-t0,1),flush=True)
   temp=T0*(1-st/L)+1e-5
   if rec['R_phi']<curval or rng.random()<math.exp(-(rec['R_phi']-curval)/temp): cur=rec; curval=rec['R_phi']
   state={'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':st,'seconds':round(time.time()-t0,2),'complete':False}
   save(statefile,state)
  print('CHAIN',tag,ch,'bestchain',round(curval,9),'globalbest',round(best['R_phi'],9),'D',best['D'],'props',counters['proposals'],'rank8',counters['rank8_evaluated'],'hitpass',counters['hit_pass'],'sec',round(time.time()-t0,1),flush=True)
  save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':L,'seconds':round(time.time()-t0,2),'complete':False})
 state={'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':True}; save(statefile,state); print('DONE',tag,'best',best['R_phi'],'D',best['D'],'counts',counters,'sec',state['seconds'],flush=True)
if __name__=='__main__': main()
