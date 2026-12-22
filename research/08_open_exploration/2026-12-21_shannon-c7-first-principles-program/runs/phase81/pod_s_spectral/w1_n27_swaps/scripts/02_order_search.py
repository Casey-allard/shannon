"""02_order_search.py -- all351 single swaps + steepest hillclimb + random swap SA on full D84931 n27."""
import json,os,time,random,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n27_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
D,wt=lib.buildD27_product(); w=lib.weights_from_wt(wt); assert len(D)==84931
cache={}; t0=time.time()
def ev(order):
 key=tuple(order)
 if key in cache: return cache[key]
 s=lib.stats_fast_safe(D[:,list(order)],w,27); rec={'order':list(order),'R_phi':s['R_phi'],'R2':s['R2'],'R_J':s['R_J']}; cache[key]=rec; return rec
def bestof(recs,key): return min(recs,key=lambda r:r[key])
def save(name,obj):
 tmp=os.path.join(OUT,name+'.tmp'); json.dump(obj,open(tmp,'w'),indent=1); os.replace(tmp,os.path.join(OUT,name))
base=ev(list(range(27))); print('BASE',base['R_phi'],base['R2'],base['R_J'],flush=True)
# all 351 single swaps from identity
t=time.time(); swaps=[]
for a in range(27):
 for b in range(a+1,27):
  o=list(range(27)); o[a],o[b]=o[b],o[a]; swaps.append(ev(o))
print('SWAPS done',len(swaps),'sec',round(time.time()-t,1),'bestRphi',bestof(swaps,'R_phi')['R_phi'],'R2best',bestof(swaps,'R2')['R2'],'RJbest',bestof(swaps,'R_J')['R_J'],flush=True)
s1={'baseline':base,'n_swaps':len(swaps),'best_Rphi':bestof(swaps,'R_phi'),'best_R2':bestof(swaps,'R2'),'best_RJ':bestof(swaps,'R_J'),'top_Rphi':sorted(swaps,key=lambda r:r['R_phi'])[:30],'top_R2':sorted(swaps,key=lambda r:r['R2'])[:10],'top_RJ':sorted(swaps,key=lambda r:r['R_J'])[:10],'all_single_swaps':swaps,'seconds':round(time.time()-t0,2)}; save('02_single_swaps.json',s1)
# steepest-swap hillclimb Rphi until local optimum
hist=[]; cur=base; print('HILLCLIMB Rphi start',cur['R_phi'],flush=True)
for it in range(1,20):
 best=(cur['R_phi'],None,None,None)
 for a in range(27):
  for b in range(a+1,27):
   o=cur['order'][:]; o[a],o[b]=o[b],o[a]; r=ev(o)
   if r['R_phi']<best[0]-1e-13: best=(r['R_phi'],a,b,r)
 if best[1] is None or best[0]>=cur['R_phi']-1e-13:
  print('HILLCLIMB Rphi local optimum iter',it-1,cur['R_phi'],cur['order'],'sec',round(time.time()-t0,1),flush=True); break
 _,a,b,cur=best; hist.append({'iter':it,'swap':[a,b],**cur}); print('iter',it,'swap',a,b,'Rphi',cur['R_phi'],'R2',cur['R2'],'RJ',cur['R_J'],'order',cur['order'],flush=True); save('03_hillclimb_rphi.json',{'baseline':base,'steps':hist,'best_Rphi_order':cur,'seconds':round(time.time()-t0,2)})
s2={'baseline':base,'steps':hist,'best_Rphi_order':cur,'distinct_evaluated':len(cache),'seconds':round(time.time()-t0,2)}; save('03_hillclimb_rphi.json',s2)
# random transposition SA from baseline; save every 100 iters and best improvements
rng=random.Random(20261281); cur=base; bestsa=base; imp=[]; t=time.time(); nSA=400
for it in range(1,nSA+1):
 o=cur['order'][:]; a,b=rng.sample(range(27),2); o[a],o[b]=o[b],o[a]; r=ev(o); temp=0.004*(1-it/nSA)+1e-5
 if r['R_phi']<cur['R_phi'] or rng.random()<np.exp(-(r['R_phi']-cur['R_phi'])/temp): cur=r
 if r['R_phi']<bestsa['R_phi']-1e-13:
  bestsa=r; imp.append({'iter':it,**r}); print('SA improved',it,r['R_phi'],r['order'],flush=True)
 if it%100==0:
  save('04_sa_swap_partial.json',{'iters':it,'best_sa':bestsa,'improvements':imp,'current':cur,'distinct_evaluated':len(cache),'seconds':round(time.time()-t0,2)})
print('SA done',nSA,'sec',round(time.time()-t,1),'bestSA',bestsa['R_phi'],flush=True)
s3={'baseline':base,'SA_iters':nSA,'SA_best_Rphi':bestsa,'SA_improvements':imp,'seconds':round(time.time()-t0,2),'distinct_evaluated':len(cache)}; save('04_sa_swap.json',s3)
allrec=list(cache.values()); summary={'baseline':base,'best_Rphi_all':bestof(allrec,'R_phi'),'best_R2_all':bestof(allrec,'R2'),'best_RJ_all':bestof(allrec,'R_J'),'hillclimb_Rphi_best':cur if False else s2['best_Rphi_order'],'SA_best':bestsa,'distinct_orders_evaluated':len(cache),'raw_evaluations':1+len(swaps)+sum(len([1 for _ in []]) for _ in [])+0,'seconds':round(time.time()-t0,2)}; save('05_summary.json',summary); print('DONE bestRphi',summary['best_Rphi_all']['R_phi'],summary['best_Rphi_all']['order'],'bestR2',summary['best_R2_all']['R2'],'bestRJ',summary['best_RJ_all']['R_J'],'distinct',len(cache),'sec',summary['seconds'],flush=True)
