"""02_structural_sa.py -- structural/gauge SA/ILS around current n27=n18 D2069⊕n9 Kopt D47; full bitmask hitting + full MITM D per accepted candidate."""
import itertools,json,math,os,random,time,importlib.util,numpy as np
from seed_data import K27
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n27_full_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
spec2=importlib.util.spec_from_file_location('hb',os.path.join(HERE,'hit_bitmask.py')); hb=importlib.util.module_from_spec(spec2); spec2.loader.exec_module(hb)
Kseed=K27.copy()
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
 for j in range(27):
  if rng.random()<.3: R[:,j]=(R[:,j]*6)%7
 return R
def proposal(K,rng,archive):
 R=np.array(K,dtype=np.int64)%7; typ=rng.random()
 if typ<.22:
  i=rng.randrange(9); j=rng.randrange(27); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.36:
  for _ in range(2):
   i=rng.randrange(9); j=rng.randrange(27); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.44:
  for _ in range(3):
   i=rng.randrange(9); j=rng.randrange(27); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.56:
  j,k=rng.sample(range(27),2); R[:,j]=(R[:,j]+rng.choice([1,2,3,4,5,6])*R[:,k])%7
 elif typ<.66:
  j=rng.randrange(27); R[:,j]=np.array([rng.randrange(7) for _ in range(9)],dtype=np.int64)
 elif typ<.74:
  j,k=rng.sample(range(27),2); R[:,[j,k]]=R[:,[k,j]]
 elif typ<.82: R=random_gauge(R,rng)
 elif typ<.89:
  if archive and rng.random()<.7:
   P=np.array(rng.choice(archive)['K'],dtype=np.int64)%7; i=rng.randrange(9); R[i]=P[rng.randrange(9)]
  else:
   i=rng.randrange(9); j=rng.randrange(9); R[i]=(R[i]+rng.choice([1,2,3,4,5,6])*R[j])%7
 elif typ<.95:
  j,k=rng.sample(range(27),2)
  if archive and rng.random()<.7:
   P=np.array(rng.choice(archive)['K'],dtype=np.int64)%7; R[:,[j,k]]=P[:,[j,k]]
  else: R[:,j]=np.array([rng.randrange(7) for _ in range(9)],dtype=np.int64)
 else:
  i=rng.randrange(9); j=rng.randrange(27); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7; k=rng.randrange(27); R[:,k]=(R[:,k]+R[:,j])%7
 return R
rngS=np.random.default_rng(20261293); SAMP=rngS.integers(0,7,size=(3000,9),dtype=np.int16)
def sample_pass(K):
 Kv=(SAMP@(np.array(K,dtype=np.int16)%7))%7; return bool(np.all(np.any((Kv==3)|(Kv==4),axis=1)))
def save(path,state):
 tmp=path+'.tmp'; json.dump(state,open(tmp,'w'),indent=1); os.replace(tmp,path)
def main():
 tag=os.environ.get('TAG','main'); rng=random.Random(20261293+sum(ord(c) for c in tag)); np.random.seed(20261293+sum(ord(c) for c in tag)); t0=time.time(); statefile=os.path.join(OUT,'02_state.json' if tag=='main' else f'02_state_{tag}.json')
 seed=json.load(open(os.path.join(OUT,'01_seed_validation.json'))); base={'K':seed['K27_original'],'D':seed['D'],'Z':seed['Z'],'R_phi':seed['stats_safe']['R_phi'],'R2':seed['stats_safe']['R2'],'R_J':seed['stats_safe']['R_J'],'R_full':seed['stats_safe']['R_full'],'E_a':seed['stats_safe']['E_a'],'target':seed['stats_safe']['target'],'C_full':seed['stats_safe']['C_full'],'EC':seed['stats_safe']['EC'],'rank':9,'hitting':seed['bitmask_hitting'],'D_rebuild_method':'full-kernel MITM13+14'}
 counters={'proposals':0,'rank_reject':0,'rank9':0,'screen_reject':0,'screen_pass':0,'full_bitmask_checks':0,'hit_reject':0,'hit_pass':0,'D_rebuilds':0,'stats_evals':0}; archive=[base]; best=base; history=[]; print('SEED',tag,best['R_phi'],best['D'],flush=True); save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':False})
 for ch in range(20):
  K=Kseed.copy() if ch==0 else (random_gauge(Kseed,rng) if ch%3!=2 else np.array(rng.choice(archive[:min(5,len(archive))])['K'],dtype=np.int64))
  cur=base; curval=base['R_phi']; T0=rng.choice([.001,.003,.007,.015]); L=6
  for st in range(L):
   K2=proposal(np.array(K if st==0 else cur['K'],dtype=np.int64),rng,archive); counters['proposals']+=1; t=time.time(); r,M=rank_mod7(K2)
   if r<9: counters['rank_reject']+=1; continue
   counters['rank9']+=1
   if not sample_pass(K2): counters['screen_reject']+=1; continue
   counters['screen_pass']+=1
   h=hb.hit_counts_bitmask(K2,split=4); counters['full_bitmask_checks']+=1
   if h['bad_nonzero']!=0: counters['hit_reject']+=1; continue
   counters['hit_pass']+=1; D,wt=lib.buildD(K2); w=lib.n27.weights_from_wt(wt); s=lib.stats_fast_safe(D,w,27); counters['D_rebuilds']+=1; counters['stats_evals']+=1
   rec={'K':(np.array(K2,dtype=int)%7).tolist(),'D':int(len(D)),'Z':float(w.sum()),'R_phi':s['R_phi'],'R2':s['R2'],'R_J':s['R_J'],'R_full':s['R_full'],'E_a':s['E_a'],'target':s['target'],'C_full':s['C_full'],'EC':s['EC'],'rank':9,'hitting':h,'D_rebuild_method':'full-kernel MITM13+14'}
   print('EVAL',tag,ch,st,'Rphi',round(rec['R_phi'],9),'D',rec['D'],'sec',round(time.time()-t,2),'best',round(best['R_phi'],9),flush=True)
   if rec['R_phi']<best['R_phi']-1e-11:
    best=rec; history.append({'chain':ch,'step':st,'seconds':round(time.time()-t0,2),**{k:best[k] for k in ['K','D','R_phi','R2','R_J']}}); print('*** IMPROVED ***',tag,ch,st,best['R_phi'],best['D'],flush=True); save(os.path.join(OUT,f'best_{tag}.json'),best)
   cards=archive+[rec]; cards.sort(key=lambda r:r['R_phi']); au=[]; seen=set()
   for rr in cards:
    kk=tuple(sum(rr['K'],[]));
    if kk in seen: continue
    seen.add(kk); au.append(rr)
    if len(au)>=20: break
   archive=au; temp=T0*(1-st/L)+1e-5
   if rec['R_phi']<curval or rng.random()<math.exp(-(rec['R_phi']-curval)/temp): cur=rec; curval=rec['R_phi']
   save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':st,'seconds':round(time.time()-t0,2),'complete':False})
  print('CHAIN',tag,ch,'bestchain',round(curval,9),'globalbest',round(best['R_phi'],9),'D',best['D'],'counts',counters,'sec',round(time.time()-t0,1),flush=True); save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':L,'seconds':round(time.time()-t0,2),'complete':False})
 state={'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':True}; save(statefile,state); print('DONE',tag,best['R_phi'],best['D'],counters,state['seconds'],flush=True)
if __name__=='__main__': main()
