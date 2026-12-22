"""Exhaustive single-column replacements and single/two-entry edits around A and B (full hit342+D/stats every rank3 candidate)."""
import itertools,json,os,time,importlib.util,numpy as np
from seed_data import A,B
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n9_search_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
t0=time.time(); stats={'proposals':0,'rank_reject':0,'rank3':0,'hit_reject':0,'hit_pass':0}; cache={}; bestphi=None; bestR2=None; bestRJ=None; top=[]
def ev(K,corner):
 global bestphi,bestR2,bestRJ
 key=tuple(np.array(K,dtype=int).ravel()%7)
 if key in cache: return
 stats['proposals']+=1; rec,info=lib.eval_full(K)
 if rec is None:
  if info.get('rank',0)<3: stats['rank_reject']+=1
  else: stats['hit_reject']+=1
  return
 stats['rank3']+=1; stats['hit_pass']+=1; rec['generator']=corner; cache[key]=rec
 if bestphi is None or rec['R_phi']<bestphi['R_phi']-1e-14: bestphi=rec; print('NEW BEST',corner,rec['R_phi'],rec['D'],rec['R2'],rec['R_J'],flush=True)
 if bestR2 is None or rec['R2']<bestR2['R2']: bestR2=rec
 if bestRJ is None or rec['R_J']<bestRJ['R_J']: bestRJ=rec
 for _ in range(0): pass
 top.append(rec); top.sort(key=lambda r:r['R_phi']); del top[30:]
for nm,base in [('A',A),('B',B)]:
 # all single column replacements by all F7^3 vectors
 for j in range(9):
  for v in itertools.product(range(7),repeat=3):
   K=base.copy(); K[:,j]=v; ev(K,f'{nm}_colreplace_{j}_{v}')
 print(nm,'single-col done',len(cache),round(time.time()-t0,1),'best',bestphi['R_phi'],flush=True)
 # all single-entry edits
 for i in range(3):
  for j in range(9):
   for val in range(7):
    if val==base[i,j]: continue
    K=base.copy(); K[i,j]=val; ev(K,f'{nm}_single_{i}_{j}_{val}')
 print(nm,'single-entry done',len(cache),round(time.time()-t0,1),'best',bestphi['R_phi'],flush=True)
 # all two-entry edits
 for (i1,j1),(i2,j2) in itertools.combinations(list(itertools.product(range(3),range(9))),2):
  for v1 in range(7):
   if v1==base[i1,j1]: continue
   for v2 in range(7):
    if v2==base[i2,j2]: continue
    K=base.copy(); K[i1,j1]=v1; K[i2,j2]=v2; ev(K,f'{nm}_two_{i1}{j1}_{v1}_{i2}{j2}_{v2}')
 print(nm,'two-entry done',len(cache),round(time.time()-t0,1),'best',bestphi['R_phi'],flush=True)
 json.dump({'stats':stats,'best_Rphi':bestphi,'best_R2':bestR2,'best_RJ':bestRJ,'top':top,'seconds':round(time.time()-t0,2)},open(os.path.join(OUT,'02_neighborhoods.json'),'w'),indent=1)
out={'stats':stats,'best_Rphi':bestphi,'best_R2':bestR2,'best_RJ':bestRJ,'top':top,'seconds':round(time.time()-t0,2)}; json.dump(out,open(os.path.join(OUT,'02_neighborhoods.json'),'w'),indent=1); print('DONE neighborhoods',stats,'best',bestphi['R_phi'],bestphi['D'],'bestR2',bestR2['R2'],bestR2['R_phi'],'bestRJ',bestRJ['R_J'],bestRJ['R_phi'],'sec',out['seconds'],flush=True)
