import json,os,random,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n15_search_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
K=lib.K15seed; t0=time.time(); cache={}; recs=[]
def ev(order):
 key=tuple(order)
 if key in cache: return cache[key]
 rec,info=lib.eval_full(K[:,list(order)])
 if rec is None: cache[key]=None; return None
 rec['order']=list(order); cache[key]=rec; recs.append(rec); return rec
base=ev(list(range(15))); print('BASE',base['R_phi'],base['R2'],base['R_J'],flush=True)
# all105 swaps
sw=[]
for a in range(15):
 for b in range(a+1,15):
  o=list(range(15)); o[a],o[b]=o[b],o[a]; r=ev(o)
  if r: sw.append(r)
print('SWAPS',len(sw),'best',min(sw,key=lambda r:r['R_phi'])['R_phi'],'sec',round(time.time()-t0,1),flush=True)
swtop={'n_swaps':len(sw),'best_Rphi':min(sw,key=lambda r:r['R_phi']),'best_R2':min(sw,key=lambda r:r['R2']),'best_RJ':min(sw,key=lambda r:r['R_J']),'seconds':round(time.time()-t0,2)}; json.dump(swtop,open(os.path.join(OUT,'02_swaps.json'),'w'),indent=1)
# steepest-swap hillclimb Rphi
cur=base; hist=[]
for it in range(1,20):
 best=(cur['R_phi'],None,None,None)
 for a in range(15):
  for b in range(a+1,15):
   o=cur['order'][:]; o[a],o[b]=o[b],o[a]; r=ev(o)
   if r and r['R_phi']<best[0]-1e-14: best=(r['R_phi'],a,b,r)
 if best[1] is None or best[0]>=cur['R_phi']-1e-13: print('HILL local optimum iter',it-1,cur['R_phi'],cur['order'],flush=True); break
 cur=best[3]; hist.append({'iter':it,**cur}); print('HILL iter',it,cur['R_phi'],cur['order'],flush=True); json.dump({'steps':hist,'best':cur,'seconds':round(time.time()-t0,2)},open(os.path.join(OUT,'03_hillclimb_rphi.json'),'w'),indent=1)
json.dump({'steps':hist,'best':cur,'seconds':round(time.time()-t0,2)},open(os.path.join(OUT,'03_hillclimb_rphi.json'),'w'),indent=1)
# random permutations and permutation SA
rng=random.Random(20261285); rand=[]; t=time.time()
for _ in range(3000):
 o=list(range(15)); rng.shuffle(o); r=ev(o)
 if r: rand.append(r)
print('RANDOM',len(rand),'best',min(rand,key=lambda r:r['R_phi'])['R_phi'],'sec',round(time.time()-t,1),flush=True)
cur=base; bestsa=base; imp=[]; T0=.003; nSA=3000
for it in range(1,nSA+1):
 o=cur['order'][:]; a,b=rng.sample(range(15),2); o[a],o[b]=o[b],o[a]; r=ev(o)
 if r is None: continue
 temp=T0*(1-it/nSA)+1e-5
 if r['R_phi']<cur['R_phi'] or rng.random()<np.exp(-(r['R_phi']-cur['R_phi'])/temp): cur=r
 if r['R_phi']<bestsa['R_phi']-1e-13: bestsa=r; imp.append({'iter':it,**r}); print('SA improved',it,r['R_phi'],r['order'],flush=True)
allrec=[r for r in cache.values() if r is not None]
out={'base':base,'n_swaps':len(sw),'swaps_best_Rphi':min(sw,key=lambda r:r['R_phi']),'swaps_best_R2':min(sw,key=lambda r:r['R2']),'swaps_best_RJ':min(sw,key=lambda r:r['R_J']),'hillclimb_steps':len(hist),'hill_best':cur,'random_n':len(rand),'random_best_Rphi':min(rand,key=lambda r:r['R_phi']),'random_best_R2':min(rand,key=lambda r:r['R2']),'random_best_RJ':min(rand,key=lambda r:r['R_J']),'SA_iters':nSA,'SA_best':bestsa,'SA_improvements':imp,'best_Rphi_all':min(allrec,key=lambda r:r['R_phi']),'best_R2_all':min(allrec,key=lambda r:r['R2']),'best_RJ_all':min(allrec,key=lambda r:r['R_J']),'distinct_evaluated':len(cache),'seconds':round(time.time()-t0,2)}; json.dump(out,open(os.path.join(OUT,'04_order_all.json'),'w'),indent=1); print('DONE order best',out['best_Rphi_all']['R_phi'],'D',out['best_Rphi_all']['D'],'sec',out['seconds'],flush=True)
