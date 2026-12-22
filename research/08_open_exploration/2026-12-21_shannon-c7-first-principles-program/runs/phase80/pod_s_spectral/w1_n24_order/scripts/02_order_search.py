"""02_order_search.py -- direct order search on full-kernel n24 D23163 (order-safe exact numpy stats)."""
import json,os,time,random,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n24_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=int)
K24=np.zeros((8,24),dtype=int); K24[:7,:21]=K21; K24[7,21:]=[1,2,3]
D,wt=lib.buildD(K24); w=lib.weights_from_wt(wt); assert len(D)==23163
cache={}; t0=time.time()
def ev(order):
 key=tuple(order)
 if key in cache: return cache[key]
 s=lib.stats_fast_safe(D[:,list(order)],w,24); rec={'order':list(order),'R_phi':s['R_phi'],'R2':s['R2'],'R_J':s['R_J']}; cache[key]=rec; return rec
def save(name,obj):
 tmp=os.path.join(OUT,name+'.tmp'); json.dump(obj,open(tmp,'w'),indent=1); os.replace(tmp,os.path.join(OUT,name))
def bestof(recs,key): return min(recs,key=lambda r:r[key])
base=ev(list(range(24))); print('BASE',base['R_phi'],base['R2'],base['R_J'],flush=True)
# stage1 all single swaps
sw=[]; t=time.time(); cur=list(range(24))
for a in range(24):
 for b in range(a+1,24):
  o=cur[:]; o[a],o[b]=o[b],o[a]; sw.append(ev(o))
print('SWAPS done',len(sw),'sec',round(time.time()-t,1),'bestRphi',bestof(sw,'R_phi')['R_phi'],'R2best',bestof(sw,'R2')['R2'],'RJbest',bestof(sw,'R_J')['R_J'],flush=True)
s1={'baseline':base,'n_swaps':len(sw),'best_Rphi':bestof(sw,'R_phi'),'best_R2':bestof(sw,'R2'),'best_RJ':bestof(sw,'R_J'),'top_Rphi':sorted(sw,key=lambda r:r['R_phi'])[:20],'top_R2':sorted(sw,key=lambda r:r['R2'])[:10],'top_RJ':sorted(sw,key=lambda r:r['R_J'])[:10]}; save('02_single_swaps.json',s1)
# stage2 hillclimb Rphi
hist=[]; cur=base; print('HILLCLIMB Rphi start',cur['R_phi'],flush=True)
for it in range(1,15):
 best=(cur['R_phi'],None,None,None)
 for a in range(24):
  for b in range(a+1,24):
   o=cur['order'][:]; o[a],o[b]=o[b],o[a]; r=ev(o)
   if r['R_phi']<best[0]-1e-15: best=(r['R_phi'],a,b,r)
 if best[1] is None or best[0]>=cur['R_phi']-1e-13:
  print('HILLCLIMB Rphi local optimum iter',it-1,cur['R_phi'],cur['order'],'sec',round(time.time()-t0,1),flush=True); break
 _,a,b,cur=best; hist.append({'iter':it,'swap':[a,b],**cur}); print('iter',it,'swap',a,b,'Rphi',cur['R_phi'],'R2',cur['R2'],'RJ',cur['R_J'],'order',cur['order'],flush=True); save('03_hillclimb_rphi.json',{'baseline':base,'steps':hist,'best':cur,'seconds':round(time.time()-t0,2)})
s2={'baseline':base,'steps':hist,'best_Rphi_order':cur,'seconds':round(time.time()-t0,2)}; save('03_hillclimb_rphi.json',s2)
# stage3 reversals and insertions from original baseline
rev=[]; t=time.time(); cur=list(range(24))
for a in range(24):
 for b in range(a+1,24):
  o=cur[:]; o[a:b+1]=reversed(o[a:b+1]);
  if o!=cur: rev.append(ev(o))
print('REVERSALS done',len(rev),'sec',round(time.time()-t,1),'best',bestof(rev,'R_phi')['R_phi'],flush=True)
ins=[]; t=time.time(); rng=random.Random(20261280); allins=[]
for i in range(24):
 for j in range(24):
  if i==j: continue
  o=cur[:]; x=o.pop(i); o.insert(j,x); allins.append(tuple(o))
allins=list(dict.fromkeys(allins)); rng.shuffle(allins); sample=allins[:250]
for o in sample: ins.append(ev(o))
print('INSERTIONS sample done',len(ins),'of',len(allins),'sec',round(time.time()-t,1),'best',bestof(ins,'R_phi')['R_phi'],flush=True)
s3={'best_reversal_Rphi':bestof(rev,'R_phi'),'best_reversal_R2':bestof(rev,'R2'),'best_reversal_RJ':bestof(rev,'R_J'),'best_insertion_sample_Rphi':bestof(ins,'R_phi'),'best_insertion_sample_R2':bestof(ins,'R2'),'best_insertion_sample_RJ':bestof(ins,'R_J'),'insertion_sample_size':len(ins),'seconds':round(time.time()-t0,2)}; save('04_reverse_insertion.json',s3)
# stage4 random full permutations + SA random transpositions/insertions
rng=random.Random(20261280); rand=[]; t=time.time()
for _ in range(600):
 o=list(range(24)); rng.shuffle(o); rand.append(ev(o))
print('RANDOM done',len(rand),'sec',round(time.time()-t,1),'bestRphi',bestof(rand,'R_phi')['R_phi'],'bestR2',bestof(rand,'R2')['R2'],'bestRJ',bestof(rand,'RJ')['R_J'] if False else bestof(rand,'R_J')['R_J'],flush=True)
# SA on permutation from baseline, known hitting/d invariant
cur=base; bestsa=base; hist_sa=[]; T0=0.003; t=time.time()
for it in range(1,501):
 o=cur['order'][:]
 if rng.random()<0.5:
  a,b=rng.sample(range(24),2); o[a],o[b]=o[b],o[a]
 else:
  a=rng.randrange(24); b=rng.randrange(24); x=o.pop(a); o.insert(b,x)
 r=ev(o); temp=T0*(1-it/501)+1e-5
 if r['R_phi']<cur['R_phi'] or rng.random()<np.exp(-(r['R_phi']-cur['R_phi'])/temp):
  cur=r
 if r['R_phi']<bestsa['R_phi']-1e-15: bestsa=r; hist_sa.append({'iter':it,**r}); print('SA improved',it,r['R_phi'],flush=True)
print('SA done 500 sec',round(time.time()-t,1),'best',bestsa['R_phi'],flush=True)
s4={'random_best_Rphi':bestof(rand,'R_phi'),'random_best_R2':bestof(rand,'R2'),'random_best_RJ':bestof(rand,'R_J'),'SA_best_Rphi':bestsa,'SA_improvements':hist_sa,'seconds':round(time.time()-t0,2),'distinct_orders_evaluated':len(cache)}; save('05_random_SA.json',s4)
# summarize best across all
allrec=list(cache.values()); sumout={'baseline':base,'best_Rphi_all':bestof(allrec,'R_phi'),'best_R2_all':bestof(allrec,'R2'),'best_RJ_all':bestof(allrec,'R_J'),'distinct_orders_evaluated':len(cache),'seconds':round(time.time()-t0,2)}; save('06_summary.json',sumout); print('DONE',sumout['best_Rphi_all']['R_phi'],sumout['best_Rphi_all']['order'],'R2best',sumout['best_R2_all']['R2'],'RJbest',sumout['best_RJ_all']['R_J'],'sec',sumout['seconds'],flush=True)
