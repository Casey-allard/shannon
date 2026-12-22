#!/usr/bin/env python3
"""Phase-62 w1: verify newest D153 record .559088280290; all66 swaps, all288
edits; long multi-start order SA (fast exact group DP); multi-start subspace
SA/evolution over general rank4 hitting RREF subspaces with exact trie_eval;
order refine top subspaces; checkpoint/archive."""
import sys,os,json,math,time,itertools,random
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from collections import Counter
from phi_collision import phi
from trie21 import trie_eval, build_D_mitm
from entropy_lib import OUT
K0=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
COEFF=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)[1:]
def rank_mod7(rows):
 M=[[int(x)%7 for x in row] for row in rows]; R=len(M); C=len(M[0]); rr=0
 for c in range(C):
  p=next((i for i in range(rr,R) if M[i][c]),None)
  if p is None: continue
  M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
  for i in range(R):
   if i!=rr and M[i][c]:
    f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(C)]
  rr+=1
  if rr==R: break
 return rr
def rref_key(K):
 M=[[int(x)%7 for x in row] for row in K]; R=len(M); C=len(M[0]); rr=0
 for c in range(C):
  p=next((i for i in range(rr,R) if M[i][c]),None)
  if p is None: continue
  M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
  for i in range(R):
   if i!=rr and M[i][c]:
    f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(C)]
  rr+=1
  if rr==R: break
 return tuple(tuple(row) for row in M) if rr==4 else None
def bad_count(K):
 V=(COEFF@np.array(K,dtype=np.int64))%7; return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
ORDER_EVALS=[0]
class FastEV:
 def __init__(self,K):
  r=trie_eval('sub',K,12,check_hit=False); Draw,Z,tD,ene=build_D_mitm(K,12); self.r=r; self.D=np.array([list(d) for d,w in Draw],dtype=np.int16); WT=np.array([w for d,w in Draw],float); self.roww=WT/WT.sum(); self.Z=float(WT.sum()); self.target=r['target']; self.Cfull=r['C_full']; self.cache={}
 def ev(self,order):
  ORDER_EVALS[0]+=1; Da=self.D[:,order]; gidx=np.zeros(len(self.roww),dtype=np.int32); mass=np.array([1.0]); EC=np.zeros(12); EL=np.zeros(12); EP=np.zeros(12); cache=self.cache; roww=self.roww; target=self.target
  for lev in range(12):
   digit=Da[:,lev]; di=np.where(digit==0,0,np.where(digit==1,1,2)).astype(np.int32); key=gidx*3+di; uk,inv=np.unique(key,return_inverse=True); mc=np.bincount(inv,weights=roww); parent=uk//3; mp=mass[parent]; ratio=mc/mp; Cp=np.bincount(parent,weights=ratio*ratio,minlength=len(mass)); C=np.clip(Cp,1/7,1.0)
   # phi cache unique C
   uc,ic=np.unique(C,return_inverse=True); pv=[]
   for c in uc:
    keyc=round(float(c),12); z=cache.get(keyc)
    if z is None: z=float(phi(float(c))); cache[keyc]=z
    pv.append(z)
   phs=np.array(pv)[ic]; EP[lev]=np.sum(mass*phs); EL[lev]=np.sum(mass*(-np.log(C))); EC[lev]=np.sum(mass*C); gidx=inv; mass=mc
  return {'order':[int(x) for x in order],'D':len(self.roww),'R2':float(EL.sum()-target),'R_phi':float(EP.sum()-target),'R_J':float(np.sum(-np.log(EC))-target),'R_full':float(-math.log(self.Cfull)-target)}
def main():
 t0=time.time(); out={'K0':K0}; rk=rank_mod7(K0); bad=bad_count(K0); base=trie_eval('base',K0,12,check_hit=True)
 print('BASE rank',rk,'bad',bad,'hit',base['hitting'],'D',base['D_size'],'R2',base['R2'],'Rphi',base['R_phi'],'RJ',base['R_J'],'Rfull',base['R_full'],'HL',base['HminusL'],flush=True)
 out['baseline']={'rank':rk,'bad':bad,'hitting':bool(base['hitting']),'D':base['D_size'],'R2':base['R2'],'R_phi':base['R_phi'],'R_J':base['R_J'],'R_full':base['R_full'],'HminusL':base['HminusL'],'Z':base['Z'],'Ea':base['Ea'],'target':base['target'],'C_full':base['C_full'],'EC':base['EC']}
 R0=base['R_phi']; R20=base['R2']; fe=FastEV(K0); chk=fe.ev(list(range(12))); print('fast order check',chk['R_phi']-R0,flush=True); out['fast_order_identity_check']=chk
 # all66 swaps
 ts=time.time(); swaps=[]; ido=list(range(12))
 for i in range(12):
  for j in range(i+1,12):
   o=ido[:]; o[i],o[j]=o[j],o[i]; rr=fe.ev(o); rr['swap']=[i,j]; swaps.append(rr)
 bR=min(swaps,key=lambda r:r['R_phi']); b2=min(swaps,key=lambda r:r['R2']); out['swaps']={'count':66,'wall':round(time.time()-ts,2),'best_Rphi':bR,'best_R2':b2,'worst_Rphi':max(r['R_phi'] for r in swaps),'below_baseline_Rphi':int(sum(r['R_phi']<R0-1e-12 for r in swaps)),'rows':swaps}
 print('SWAPS',out['swaps']['best_Rphi'],'below',out['swaps']['below_baseline_Rphi'],flush=True)
 # all288 edits
 te=time.time(); edits=[]; rankfail=0; hitfail=0; keys=Counter()
 for ri in range(4):
  for ci in range(12):
   old=K0[ri][ci]
   for new in range(7):
    if new==old: continue
    K2=[row[:] for row in K0]; K2[ri][ci]=new; rk2=rank_mod7(K2)
    if rk2!=4: rankfail+=1; continue
    bc=bad_count(K2)
    if bc!=0: hitfail+=1; continue
    rr=trie_eval('edit',K2,12,check_hit=False); key=rref_key(K2); keys[key]+=1; rec={'row':ri,'col':ci,'old':old,'new':new,'D':rr['D_size'],'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'HminusL':rr['HminusL'],'is_new_rowspace':bool(keys[key]==1)}; edits.append(rec)
 be=min(edits,key=lambda r:r['R_phi']); be2=min(edits,key=lambda r:r['R2']); out['edits']={'total':288,'rankfail':rankfail,'hittingfail':hitfail,'feasible':len(edits),'unique_rowspaces':len(keys),'wall':round(time.time()-te,2),'best_Rphi':be,'best_R2':be2,'below_baseline_Rphi':int(sum(x['R_phi']<R0-1e-12 for x in edits)),'rows':edits}
 print('EDITS feasible',len(edits),'rankfail',rankfail,'hitfail',hitfail,'below',out['edits']['below_baseline_Rphi'],'bestRphi',be['R_phi'],'bestR2',be2['R2'],flush=True)
 # order SA long multi-start
 def order_sa(start,seed,iters=2500,T0=.03,T1=2e-5):
  rng=np.random.default_rng(seed); cur=list(map(int,start)); rr=fe.ev(cur); best=dict(rr); best_order=cur[:]; hist=[]; t=T0
  for it in range(iters):
   typ=rng.random()
   if typ<.6:
    i,j=rng.choice(12,size=2,replace=False); o=cur[:]; o[i],o[j]=o[j],o[i]
   elif typ<.82:
    i,j=sorted(rng.choice(12,size=2,replace=False)); o=cur[:i]+cur[i+1:j+1]+[cur[i]]+cur[j+1:]
   else:
    i,j=sorted(rng.choice(12,size=2,replace=False)); o=cur[:]; o[i:j+1]=reversed(o[i:j+1])
   r2=fe.ev(o); t=T0*(T1/T0)**((it+1)/iters); delta=r2['R_phi']-rr['R_phi']
   if delta<0 or rng.random()<math.exp(-delta/max(t,1e-12)):
    cur=o; rr=r2
    if rr['R_phi']<best['R_phi']-1e-13: best=dict(rr); best_order=cur[:]
   if (it+1)%500==0: hist.append({'iter':it+1,'cur':rr['R_phi'],'best':best['R_phi'],'temp':t})
  return {'seed':seed,'start':list(map(int,start)),'iters':iters,'best_order':best_order,'best':best,'history':hist}
 rng=np.random.default_rng(6201); tsa=time.time(); sa=[]; nrestarts=12
 for k in range(nrestarts):
  st=list(range(12)) if k==0 else list(rng.permutation(12)); h=order_sa(st,6200+k,2500); sa.append(h); print('orderSA restart',k,'best',h['best']['R_phi'],'order',h['best_order'],flush=True)
 sa_best=min(sa,key=lambda h:h['best']['R_phi']); out['order_sa']={'restarts':nrestarts,'iters_per_restart':2500,'wall':round(time.time()-tsa,2),'best':sa_best,'restarts_rows':sa}; print('ORDER SA DONE wall',out['order_sa']['wall'],'best',sa_best['best'],flush=True)
 # checkpoint progress
 with open(OUT/'n12_deep_progress.json','w') as f: json.dump({'stage':'order_done','baseline_Rphi':R0,'swaps_below':out['swaps']['below_baseline_Rphi'],'edits':out['edits']['feasible'],'order_sa_best':sa_best['best'],'wall':round(time.time()-t0,2)},f)
 # subspace SA chains
 cache={}; sub_exact=0; sub_proposals=0; chains=[]; top=[]; rng=np.random.default_rng(7201)
 def subeval(K):
  nonlocal sub_exact
  key=rref_key(K)
  if key is None: return None
  if bad_count(key)!=0: return None
  if key in cache: return cache[key]
  rr=trie_eval('sub',[list(x) for x in key],12,check_hit=False); rec={'key':key,'K':[list(x) for x in key],'D':rr['D_size'],'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full']}; cache[key]=rec; sub_exact+=1; return rec
 basekey=rref_key(K0); cache[basekey]=out['baseline']; # avoid double counting baseline exact; set fields key/K
 basekeyrec={'key':basekey,'K':[list(x) for x in basekey],'D':base['D_size'],'R2':base['R2'],'R_phi':base['R_phi'],'R_J':base['R_J'],'R_full':base['R_full']}; cache[basekey]=basekeyrec
 # start states: baseline and random feasible single-entry edits from edits list
 feas_keys=[rref_key([row if True else row for row in K0])]
 neigh_starts=[]; 
 for rec in edits:
  if rec['is_new_rowspace']:
   K2=[row[:] for row in K0]; K2[rec['row']][rec['col']]=rec['new']; kk=rref_key(K2)
   if kk is not None: neigh_starts.append(kk)
 max_sub_exact=1400; chains_count=10; proposals_per_chain=3500
 def mutate(K,num=1):
  M=[list(r) for r in K]; typ=rng.random()
  if typ<.70:
   for _ in range(num):
    ri=int(rng.integers(4)); ci=int(rng.integers(12)); old=M[ri][ci]; nv=int(rng.integers(0,7));
    if nv==old: nv=(nv+int(rng.integers(1,7)))%7
    M[ri][ci]=nv
  elif typ<.86:
   ci=int(rng.integers(12)); col=rng.integers(0,7,size=4)
   for ri in range(4): M[ri][ci]=int(col[ri])
  elif typ<.96:
   ri=int(rng.integers(4)); M[ri]=[int(x) for x in rng.integers(0,7,size=12)]
  else:
   # crossover with baseline rows
   ri=int(rng.integers(4)); k=int(rng.integers(1,4)); M[ri]=list(basekey[rng.integers(0,4)])
  return rref_key(M)
 for ch in range(chains_count):
  if sub_exact>=max_sub_exact: break
  start=basekey if ch==0 else (neigh_starts[int(rng.integers(len(neigh_starts)))] if neigh_starts and rng.random()<.7 else basekey)
  if start not in cache:
   rec=subeval([list(x) for x in start])
   if rec is None: start=basekey
  curkey=start; cur=cache.get(start) or subeval([list(x) for x in start]);
  if cur is None: continue
  best=cur; chain={'chain':ch,'start_Rphi':cur['R_phi'],'best_Rphi':cur['R_phi'],'attempts':0,'accepted':0,'hits':0,'history':[]}; T0=.03; t=T0
  for it in range(proposals_per_chain):
   if sub_exact>=max_sub_exact: break
   p=proposals_per_chain; typ=rng.random(); num=2 if (typ<.7 and rng.random()<.25) else 1
   key=mutate([list(x) for x in curkey],num); sub_proposals+=1; chain['attempts']+=1
   if key is None: continue
   bc=bad_count(key)
   if bc!=0: continue
   chain['hits']+=1; rec=subeval([list(x) for x in key])
   if rec is None: continue
   t=T0*(.00005/T0)**((it+1)/p); delta=rec['R_phi']-cur['R_phi']
   if delta<0 or rng.random()<math.exp(-delta/max(t,1e-12)):
    curkey=key; cur=rec; chain['accepted']+=1
    if rec['R_phi']<best['R_phi']-1e-13:
     best=rec; chain['best_Rphi']=rec['R_phi']; print('SUB NEW BEST chain',ch,'it',it,'Rphi',rec['R_phi'],'R2',rec['R2'],'D',rec['D'],'exact',sub_exact,'K',rec['K'],flush=True)
   if (it+1)%500==0: chain['history'].append({'it':it+1,'cur':cur['R_phi'],'best':best['R_phi'],'exact':sub_exact})
  chains.append(chain); print('CHAIN',ch,'done attempts',chain['attempts'],'hits',chain['hits'],'accepted',chain['accepted'],'best',chain['best_Rphi'],'global exact',sub_exact,'elapsed',round(time.time()-t0,1),flush=True)
  allrecs=sorted(cache.values(),key=lambda r:r['R_phi'])[:20]
  with open(OUT/'n12_deep_search.json','w') as f: json.dump({'status':'running','chains':chains,'sub_exact':sub_exact,'sub_proposals':sub_proposals,'top20':allrecs,'baseline_Rphi':R0,'order_sa_best':sa_best['best'],'wall':round(time.time()-t0,2)},f)
 # order-refine top up to6 subspaces (including baseline) with fast ev order SA short + identity
 allrecs=sorted(cache.values(),key=lambda r:r['R_phi'])[:6]
 refined=[]; tref=time.time()
 for rec in allrecs:
  Ksub=[list(x) for x in rec['key']]; fe2=FastEV(Ksub); id=fe2.ev(list(range(12))); bestord=dict(id); bestorder=list(range(12))
  # short hillclimb from identity + 2 random SA restarts (600 iters)
  def short_sa(start,seed,iters=600):
   rng2=np.random.default_rng(seed); cur=list(map(int,start)); rr=fe2.ev(cur); best=dict(rr); bo=cur[:]; t=.02
   for it in range(iters):
    i,j=rng2.choice(12,size=2,replace=False); o=cur[:]; o[i],o[j]=o[j],o[i]; r2=fe2.ev(o); t=.02*(.0003/.02)**((it+1)/iters); delta=r2['R_phi']-rr['R_phi']
    if delta<0 or rng2.random()<math.exp(-delta/max(t,1e-12)):
     cur=o; rr=r2
     if rr['R_phi']<best['R_phi']-1e-13: best=dict(rr); bo=cur[:]
   return best,bo
  for rs in range(2):
   b,bo=short_sa(list(rng.permutation(12)),9200+rs)
   if b['R_phi']<bestord['R_phi']-1e-13: bestord=b; bestorder=bo
  # verify with trie on reordered K
  Kord=[[row[bestorder[j]] for j in range(12)] for row in Ksub]; rv=trie_eval('ref',Kord,12,check_hit=False)
  refined.append({'subspace_Rphi_identity':id['R_phi'],'D':id['D'],'K_identity':Ksub,'best_order':bestorder,'best_order_Rphi':bestord['R_phi'],'best_order_R2':bestord['R2'],'best_order_RJ':bestord['R_J'],'best_order_Rfull':bestord['R_full'],'trie_verify_Rphi':rv['R_phi'],'trie_verify_R2':rv['R2'],'trie_verify_RJ':rv['R_J'],'trie_verify_Rfull':rv['R_full'],'trie_verify_D':rv['D_size'],'K_ordered_verified':Kord})
  print('REFINE D',id['D'],'idRphi',id['R_phi'],'bestOrderRphi',bestord['R_phi'],'order',bestorder,flush=True)
 refined_sorted=sorted(refined,key=lambda x:x['trie_verify_Rphi']); bestref=refined_sorted[0]
 # overall best across order SA and subspace refined (and baseline)
 candidates=[('baseline',R0,list(range(12)),K0,base['D_size'],R20)]+[('order_sa',sa_best['best']['R_phi'],sa_best['best_order'],K0,sa_best['best']['D'],sa_best['best']['R2'])]+[('subspace_refine',r['trie_verify_Rphi'],r['best_order'],r['K_ordered_verified'],r['trie_verify_D'],r['trie_verify_R2']) for r in refined]
 bestall=min(candidates,key=lambda x:x[1])
 # verify final best with trie check_hit True if hitting (subspace changes are hitting; order invariant)
 rv=trie_eval('final_best',[list(x) for x in bestall[3]],12,check_hit=True)
 out.update({'subspace_search':{'chains_count':chains_count,'proposals_per_chain':proposals_per_chain,'sub_proposals_total':sub_proposals,'exact_unique_subspace_evals_including_baseline':sub_exact+1,'cache_size':len(cache),'chains':chains,'top20':allrecs,'wall_subspace':round(time.time()-tref,2)},'order_refine':{'subspaces_refined':len(refined),'rows':refined_sorted,'best':bestref,'wall':round(time.time()-tref,2)},'best_overall':{'kind':bestall[0],'R_phi':bestall[1],'order':bestall[2],'D':bestall[4],'R2':bestall[5],'K_ordered':bestall[3],'trie_check_hit_true':bool(rv['hitting']),'trie_verify':{k:rv[k] for k in ['D_size','R2','R_phi','R_J','R_full','HminusL','Ea','target','C_full']}},'vs_record':{'record':0.5590882802896151,'best_found':bestall[1],'improvement':0.5590882802896151-bestall[1],'below_record':bool(bestall[1]<0.5590882802896151-1e-10),'positive':bool(bestall[1]>0)},'budgets':{'order_evaluations_total':ORDER_EVALS[0],'order_sa_restarts':12,'order_sa_iters_per_restart':2500,'subspace_chains':len(chains),'subspace_proposals':sub_proposals,'subspace_exact_unique_including_baseline':sub_exact+1,'subspace_cache_size':len(cache),'wall':round(time.time()-t0,2)}})
 out['wall']=round(time.time()-t0,2)
 with open(OUT/'n12_deep_search.json','w') as f: json.dump(out,f,indent=1)
 print('DONE wall',out['wall'],'sub exact',sub_exact+1,'sub proposals',sub_proposals,'order evals',ORDER_EVALS[0],'best',out['best_overall']['R_phi'],'vs_record',out['vs_record'],flush=True)
if __name__=='__main__': main()
