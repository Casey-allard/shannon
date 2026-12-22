import json,os,random,time,importlib.util,numpy as np
from seed_data import A,B
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n9_search_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
t0=time.time(); cache={}
def ev(K,order):
 key=tuple(order)
 if key in cache: return cache[key]
 rec,info=lib.eval_full(K[:,list(order)])
 if rec: rec['order']=list(order)
 cache[key]=rec; return rec
out={}
for name,K in [('A',A),('B',B)]:
 base=ev(K,list(range(9))); sw=[]
 for a in range(9):
  for b in range(a+1,9):
   o=list(range(9)); o[a],o[b]=o[b],o[a]; r=ev(K,o)
   if r: sw.append(r)
 cur=base; hist=[]
 for it in range(1,20):
  best=(cur['R_phi'],None,None,None)
  for a in range(9):
   for b in range(a+1,9):
    o=cur['order'][:]; o[a],o[b]=o[b],o[a]; r=ev(K,o)
    if r and r['R_phi']<best[0]-1e-14: best=(r['R_phi'],a,b,r)
  if best[1] is None or best[0]>=cur['R_phi']-1e-13: break
  cur=best[3]; hist.append({'iter':it,**cur})
 rng=random.Random(20261290+(0 if name=='A' else 1)); rand=[]
 for _ in range(3000):
  o=list(range(9)); rng.shuffle(o); r=ev(K,o)
  if r: rand.append(r)
 cur2=base; bestsa=base; imp=[]; nSA=3000; T0=.0005
 for it in range(1,nSA+1):
  o=cur2['order'][:]; a,b=rng.sample(range(9),2); o[a],o[b]=o[b],o[a]; r=ev(K,o)
  if r is None: continue
  temp=T0*(1-it/nSA)+1e-6
  if r['R_phi']<cur2['R_phi'] or rng.random()<np.exp(-(r['R_phi']-cur2['R_phi'])/temp): cur2=r
  if r['R_phi']<bestsa['R_phi']-1e-13: bestsa=r; imp.append({'iter':it,**r})
 allr=[r for r in cache.values() if r is not None]
 out[name]={'base':base,'n_swaps':len(sw),'swaps_best_Rphi':min(sw,key=lambda r:r['R_phi']),'swaps_best_R2':min(sw,key=lambda r:r['R2']),'swaps_best_RJ':min(sw,key=lambda r:r['R_J']),'hillclimb_steps':len(hist),'hill_best':cur,'random_n':len(rand),'random_best_Rphi':min(rand,key=lambda r:r['R_phi']),'random_best_R2':min(rand,key=lambda r:r['R2']),'random_best_RJ':min(rand,key=lambda r:r['R_J']),'SA_iters':nSA,'SA_best':bestsa,'SA_improvements':imp}; print('ORDER',name,'swapsbest',out[name]['swaps_best_Rphi']['R_phi'],'hillsteps',len(hist),'randombest',out[name]['random_best_Rphi']['R_phi'],'saimprove',len(imp),'R2best',out[name]['random_best_R2']['R2'],'RJbest',out[name]['random_best_RJ']['R_J'],'sec',round(time.time()-t0,2),flush=True)
out['distinct_evaluated']=len(cache); out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'04_order_search.json'),'w'),indent=1); print('DONE order',out['seconds'],flush=True)
