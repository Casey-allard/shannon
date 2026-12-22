"""02_block_sa.py -- structural SA/ILS around n30=n21 D7721⊕n9 Kopt D47, block-preserving edits; full D362887 direct Cartesian rebuild from full K blocks, exact full bitmask hitting all7^10 per rank10 candidate."""
import json,math,os,random,time,importlib.util,numpy as np
from seed_data import K21,K9,K30
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n30_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib); n9=lib.n9; n21=lib.n21
spec=importlib.util.spec_from_file_location('hb',os.path.join(HERE,'hit_bitmask.py')); hb=importlib.util.module_from_spec(spec); spec.loader.exec_module(hb)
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
def gauge(K,rng,rows,cols):
 R=np.array(K,dtype=np.int64)%7
 for _ in range(8):
  i=rng.randrange(rows); j=rng.randrange(rows)
  if i==j: R[i]=(R[i]*rng.choice([2,3,4,5,6]))%7
  else: R[i]=(R[i]+rng.choice(range(1,7))*R[j])%7
 for _ in range(len(R[0])//4):
  j=rng.randrange(cols)
  if rng.random()<.25: R[:,j]=(R[:,j]*6)%7
 return R
def mutate_block(B,rng,archive,which):
 R=np.array(B,dtype=np.int64)%7; rows,cols=R.shape; typ=rng.random()
 if typ<.22:
  i=rng.randrange(rows); j=rng.randrange(cols); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.36:
  for _ in range(2):
   i=rng.randrange(rows); j=rng.randrange(cols); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.43:
  for _ in range(3):
   i=rng.randrange(rows); j=rng.randrange(cols); R[i,j]=(int(R[i,j])+rng.choice([1,2,3,4,5,6]))%7
 elif typ<.56:
  j,k=rng.sample(range(cols),2); R[:,j]=(R[:,j]+rng.choice([1,2,3,4,5,6])*R[:,k])%7
 elif typ<.66:
  j=rng.randrange(cols); R[:,j]=np.array([rng.randrange(7) for _ in range(rows)],dtype=np.int64)
 elif typ<.73:
  j,k=rng.sample(range(cols),2); R[:,[j,k]]=R[:,[k,j]]
 elif typ<.82: R=gauge(R,rng,rows,cols)
 elif typ<.90:
  P=None
  if archive:
   cands=[a for a in archive if a['which'] in (which,'both')]
   if cands: P=np.array(rng.choice(cands)[which+'_K'],dtype=np.int64)%7
  if P is not None and rng.random()<.75:
   i=rng.randrange(rows); R[i]=P[rng.randrange(rows)]
  else:
   i=rng.randrange(rows); j=rng.randrange(rows); R[i]=(R[i]+rng.choice([1,2,3,4,5,6])*R[j])%7
 else:
  j,k=rng.sample(range(cols),2); R[:,j]=(R[:,j]+rng.choice([1,2,3,4,5,6])*R[:,k])%7
 return R
def save(path,state):
 tmp=path+'.tmp'; json.dump(state,open(tmp,'w'),indent=1); os.replace(tmp,path)
def eval_candidate(K21c,K9c,archive):
 r7,M21=rank_mod7(K21c)
 if r7!=7: return None,{'reason':'rank21'}
 r3,M9=rank_mod7(K9c)
 if r3!=3: return None,{'reason':'rank9'}
 K30c=np.zeros((10,30),dtype=np.int64); K30c[:7,:21]=M21; K30c[7:,21:]=M9
 h=hb.hit_counts_bitmask(K30c,split=4)
 if h['bad_nonzero']!=0: return None,{'reason':'not_hitting','bad_nonzero':h['bad_nonzero'],'h':h}
 D21,wt21=n21.buildD(M21); D9,wt9=n9.buildD(M9); D=np.hstack([np.repeat(D21,len(D9),axis=0),np.tile(D9,(len(D21),1))]); W=np.repeat(wt21,len(D9)).astype(int)+np.tile(wt9,len(D21)).astype(int); w=lib.weights_from_wt(W); s=lib.stats_fast_safe(D,w,30)
 return {'K':K30c.tolist(),'K21_K':M21.tolist(),'K9_K':M9.tolist(),'D':int(len(D)),'Z':float(w.sum()),'R_phi':s['R_phi'],'R2':s['R2'],'R_J':s['R_J'],'R_full':s['R_full'],'E_a':s['E_a'],'target':s['target'],'C_full':s['C_full'],'EC':s['EC'],'rank':10,'hitting':h,'D_rebuild_method':'full D362887 direct Cartesian from full MITM blocks (blockdiag K30 exact)'},{'D':int(len(D))}
def main():
 tag=os.environ.get('TAG','main'); rng=random.Random(20261294+sum(ord(c) for c in tag)); np.random.seed(20261294+sum(ord(c) for c in tag)); t0=time.time(); statefile=os.path.join(OUT,'02_state.json' if tag=='main' else f'02_state_{tag}.json')
 seed=json.load(open(os.path.join(OUT,'01_seed_validate.json'))); K21b=np.array(seed['K30_original'],dtype=np.int64)[:7,:21]; K9b=np.array(seed['K30_original'],dtype=np.int64)[7:,21:]
 base={'K':seed['K30_original'],'K21_K':K21b.tolist(),'K9_K':K9b.tolist(),'which':'both','D':seed['D'],'Z':seed['Z'],'R_phi':seed['stats_safe']['R_phi'],'R2':seed['stats_safe']['R2'],'R_J':seed['stats_safe']['R_J'],'R_full':seed['stats_safe']['R_full'],'E_a':seed['stats_safe']['E_a'],'target':seed['stats_safe']['target'],'C_full':seed['stats_safe']['C_full'],'EC':seed['stats_safe']['EC'],'rank':10,'hitting':seed['bitmask_hitting'],'D_rebuild_method':'seed direct full D362887'}
 counters={'proposals':0,'rank_reject':0,'rank10':0,'full_bitmask_checks':0,'hit_reject':0,'hit_pass':0,'D_rebuilds':0,'stats_evals':0}; archive=[base]; best=base; history=[]; print('SEED',tag,base['R_phi'],base['D'],flush=True); save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':False})
 for ch in range(40):
  cur=base; curval=base['R_phi']; T0=rng.choice([.001,.003,.007,.015]); L=20
  for st in range(L):
   counter_rank_reject=False; typ=rng.random(); M21=np.array(cur['K21_K'],dtype=np.int64); M9=np.array(cur['K9_K'],dtype=np.int64)
   if typ<.38: M21=mutate_block(M21,rng,archive,'K21'); which='K21'
   elif typ<.76: M9=mutate_block(M9,rng,archive,'K9'); which='K9'
   else: M21=mutate_block(M21,rng,archive,'K21'); M9=mutate_block(M9,rng,archive,'K9'); which='both'
   counters['proposals']+=1; t=time.time(); rec,info=eval_candidate(M21,M9,archive)
   if rec is None:
    if info['reason'].startswith('rank'): counters['rank_reject']+=1
    else: counters['rank10']+=1; counters['full_bitmask_checks']+=1; counters['hit_reject']+=1
    continue
   counters['rank10']+=1; counters['full_bitmask_checks']+=1; counters['hit_pass']+=1; counters['D_rebuilds']+=1; counters['stats_evals']+=1; rec['which']=which
   if rec['R_phi']<best['R_phi']-1e-9:
    best=rec; history.append({'chain':ch,'step':st,'seconds':round(time.time()-t0,2),**{k:best[k] for k in ['K','K21_K','K9_K','D','R_phi','R2','R_J']}}); print('*** IMPROVED ***',tag,ch,st,best['R_phi'],best['D'],flush=True); save(os.path.join(OUT,f'best_{tag}.json'),best)
   cards=archive+[rec]; cards.sort(key=lambda r:r['R_phi']); au=[]; seen=set()
   for rr in cards:
    kk=tuple(sum(rr['K'],[]));
    if kk in seen: continue
    seen.add(kk); au.append(rr)
    if len(au)>=20: break
   archive=au; temp=T0*(1-st/L)+1e-5
   if rec['R_phi']<curval or rng.random()<math.exp(-(rec['R_phi']-curval)/temp): cur=rec; curval=rec['R_phi']
   save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':st,'seconds':round(time.time()-t0,2),'complete':False})
  print('CHAIN',tag,ch,'bestchain',round(curval,9),'globalbest',round(best['R_phi'],9),'D',best['D'],'props',counters['proposals'],'rank10',counters['rank10'],'hitpass',counters['hit_pass'],'sec',round(time.time()-t0,1),flush=True); save(statefile,{'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':L,'seconds':round(time.time()-t0,2),'complete':False})
 state={'tag':tag,'counters':counters,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':True}; save(statefile,state); print('DONE',tag,best['R_phi'],best['D'],counters,state['seconds'],flush=True)
if __name__=='__main__': main()
