"""03_structural_sa.py -- random-gauge structural/order SA/ILS n15; full hitting16806 + MITM7+8 D rebuild every rank5 candidate."""
import json,math,os,random,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n15_search_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
Kseed=lib.K15seed.copy()
def random_gauge(K,rng):
 R=np.array(K,dtype=np.int64)%7
 for _ in range(8):
  i=rng.randrange(5); j=rng.randrange(5)
  if i==j: R[i]=(R[i]*rng.choice([2,3,4,5,6]))%7
  else: R[i]=(R[i]+rng.choice(range(1,7))*R[j])%7
 for j in range(15):
  if rng.random()<.35: R[:,j]=(R[:,j]*6)%7
 return R
def proposal(K,rng,archive):
 R=np.array(K,dtype=np.int64)%7; typ=rng.random(); n=15
 if typ<.25:
  i=rng.randrange(5); j=rng.randrange(n); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.40:
  for _ in range(2):
   i=rng.randrange(5); j=rng.randrange(n); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.53:
  j,k=rng.sample(range(n),2); R[:,j]=(R[:,j]+rng.choice([1,2,3,4,5,6])*R[:,k])%7
 elif typ<.65:
  j=rng.randrange(n); R[:,j]=np.array([rng.randrange(7) for _ in range(5)],dtype=np.int64)
 elif typ<.73:
  j,k=rng.sample(range(n),2); R[:,[j,k]]=R[:,[k,j]]
 elif typ<.81:
  R=random_gauge(R,rng)
 elif typ<.89:
  if archive and rng.random()<.7:
   P=np.array(rng.choice(archive)['K'],dtype=np.int64)%7; i=rng.randrange(5); R[i]=P[rng.randrange(5)]
  else:
   i=rng.randrange(5); j=rng.randrange(5); R[i]=(R[i]+rng.choice([1,2,3,4,5,6])*R[j])%7
 elif typ<.95:
  j,k=rng.sample(range(n),2)
  if archive and rng.random()<.7:
   P=np.array(rng.choice(archive)['K'],dtype=np.int64)%7; R[:,[j,k]]=P[:,[j,k]]
  else:
   R[:,j]=np.array([rng.randrange(7) for _ in range(5)],dtype=np.int64)
 else:
  i=rng.randrange(5); j=rng.randrange(n); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7; k=rng.sample(range(n),1)[0]; R[:,k]=(R[:,k]+R[:,j])%7
 return R
def save(path,state):
 tmp=path+'.tmp'; json.dump(state,open(tmp,'w'),indent=1); os.replace(tmp,path)
def main():
 tag=os.environ.get('TAG','main'); rng=random.Random(20261285+sum(ord(c) for c in tag)); np.random.seed(20261285+sum(ord(c) for c in tag)); t0=time.time(); statefile=os.path.join(OUT,'05_state.json' if tag=='main' else f'05_state_{tag}.json')
 seed=json.load(open(os.path.join(OUT,'01_seed_validation.json'))); base={'K':seed['K'],'D':seed['D'],'Z':seed['Z'],'R_phi':seed['R_phi'],'R2':seed['R2'],'R_J':seed['R_J'],'R_full':seed['R_full'],'E_a':seed['E_a'],'target':seed['target'],'C_full':seed['C_full'],'EC':seed['EC'],'rank':5}; counters={'proposals':0,'rank_reject':0,'rank5':0,'hit_reject':0,'hit_pass':0,'D_rebuilds':0,'stats_evals':0,'sec_eval':0.0}; archive=[base]; best=base; history=[]
 print('SEED',tag,base['R_phi'],base['D'],flush=True); save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':False})
 for ch in range(40):
  Kg=random_gauge(Kseed,rng); rec0,info0=lib.eval_full(Kg); counters['proposals']+=1
  if rec0 is not None:
   counters['rank5']+=1; counters['hit_pass']+=1; counters['D_rebuilds']+=1; counters['stats_evals']+=1
   if rec0['R_phi']<best['R_phi']-1e-12:
    best=rec0; history.append({'chain':ch,'step':-1,'seconds':round(time.time()-t0,2),**{k:best[k] for k in ['K','D','R_phi','R2','R_J']}}); print('*** IMPROVED GAUGE ***',tag,ch,best['R_phi'],best['D'],flush=True)
   archive=sorted(archive+[rec0],key=lambda r:r['R_phi'])[:20]
  cur=base; curval=base['R_phi']; T0=rng.choice([.002,.005,.01,.02]); L=250
  for st in range(L):
   K2=proposal(np.array(cur['K'],dtype=np.int64),rng,archive); counters['proposals']+=1; t=time.time(); rec,info=lib.eval_full(K2); counters['sec_eval']+=time.time()-t
   if rec is None:
    if info.get('rank',0)<5: counters['rank_reject']+=1
    else: counters['hit_reject']+=1
    continue
   counters['rank5']+=1; counters['hit_pass']+=1; counters['D_rebuilds']+=1; counters['stats_evals']+=1
   cards=archive+[rec]; cards.sort(key=lambda r:r['R_phi']); au=[]; seen=set()
   for rr in cards:
    kk=tuple(sum(rr['K'],[]));
    if kk in seen: continue
    seen.add(kk); au.append(rr)
    if len(au)>=20: break
   archive=au
   if rec['R_phi']<best['R_phi']-1e-12:
    best=rec; history.append({'chain':ch,'step':st,'seconds':round(time.time()-t0,2),**{k:best[k] for k in ['K','D','R_phi','R2','R_J']}}); print('*** IMPROVED ***',tag,ch,st,'Rphi',best['R_phi'],'R2',best['R2'],'D',best['D'],'sec',round(time.time()-t0,1),flush=True)
   temp=T0*(1-st/L)+1e-5
   if rec['R_phi']<curval or rng.random()<math.exp(-(rec['R_phi']-curval)/temp): cur=rec; curval=rec['R_phi']
   if (st+1)%10==0 or rec['R_phi']<best['R_phi']-1e-12: save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':st,'seconds':round(time.time()-t0,2),'complete':False})
  print('CHAIN',tag,ch,'bestchain',round(curval,9),'globalbest',round(best['R_phi'],9),'D',best['D'],'props',counters['proposals'],'rank5',counters['rank5'],'sec',round(time.time()-t0,1),flush=True)
  save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':L,'seconds':round(time.time()-t0,2),'complete':False})
 state={'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':True}; save(statefile,state); print('DONE',tag,best['R_phi'],best['D'],counters,state['seconds'],flush=True)
if __name__=='__main__': main()
