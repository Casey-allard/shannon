#!/usr/bin/env python3
"""Phase-60 w1: global evolutionary search rank4 hitting K<=F7^12 minimizing Rphi.
Population of RREF rowspaces, seeds incl D141/D149/D171/other known n12, moves:
coordinate swaps/permutations, single/multi-entry edits, column replacement,
row/column crossover, random fresh matrices with hitting repair. Exact trie_eval
Rphi/R2/RJ/Rfull/D for all feasible unique candidates; checkpoints archive."""
import sys,os,json,math,time,itertools,random
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from trie21 import trie_eval
from entropy_lib import OUT
P=7; N=12; DIM=4
COEFF=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)[1:]
# seeds known n12 hitting planes
K_D141=[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]]
K_D149=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]
K_D171=[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]
K12base=[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]
SEEDS=[K_D141,K_D149,K_D171,K12base]
rng=np.random.default_rng(6001)
def rref(K):
 M=[[int(x)%7 for x in row] for row in K]; R=len(M); C=len(M[0]); rr=0; piv=[]
 for c in range(C):
  p=next((i for i in range(rr,R) if M[i][c]),None)
  if p is None: continue
  M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
  for i in range(R):
   if i!=rr and M[i][c]:
    f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(C)]
  rr+=1
  if rr==R: break
 if rr<DIM: return None
 return tuple(tuple(row) for row in M)
def bad_count(K):
 V=(COEFF@np.array(K,dtype=np.int64))%7; return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
class Search:
 def __init__(self,max_exact=9000,max_gen=150,popsize=70,offspring=70):
  self.max_exact=max_exact; self.max_gen=max_gen; self.popsize=popsize; self.offspring=offspring
  self.cache={}; self.exact_evals=0; self.bad_calls=0; self.repairs=0; self.repair_success=0; self.attempts=0; self.gen=0; self.restarts=0
  self.pop=[]; self.best=None; self.top=[]; self.t0=time.time(); self.hist=[]
 def evalkey(self,key):
  if key in self.cache: return self.cache[key]
  if self.exact_evals>=self.max_exact: return None
  # key is RREF tuple; hitting assumed tested by caller; verify anyway
  r=trie_eval('cand',[list(x) for x in key],12,check_hit=False); self.exact_evals+=1
  rec={'key':key,'K':[list(x) for x in key],'D':r['D_size'],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'HminusL':r['HminusL'],'Ea':r['Ea'],'target':r['target'],'C_full':r['C_full']}
  self.cache[key]=rec
  if self.best is None or rec['R_phi']<self.best['R_phi']:
   self.best=rec; print('NEW BEST gen',self.gen,'eval',self.exact_evals,'Rphi',rec['R_phi'],'R2',rec['R2'],'D',rec['D'],'K',rec['K'],flush=True)
  return rec
 def try_add(self,key):
  if key is None: return None
  if bad_count(key)!=0: return None
  rec=self.evalkey(key)
  if rec is not None: self.pop.append(key)
  return rec
 def repair(self,K,maxsteps=120):
  # K np array rank4, attempt to reach bad0 by single-entry noisy descent
  self.repairs+=1
  M=[list(map(int,row)) for row in K]
  if rref(M) is None: return None
  b=bad_count(M); self.bad_calls+=1; cur=M
  if b==0: self.repair_success+=1; return tuple(tuple(r) for r in rref(cur))
  for step in range(maxsteps):
   M=[row[:] for row in cur]
   if rng.random()<0.80:
    ri=int(rng.integers(DIM)); ci=int(rng.integers(N)); old=M[ri][ci]; new=int(rng.integers(0,7));
    if new==old: continue
    M[ri][ci]=new
   else:
    ci=int(rng.integers(N)); col=rng.integers(0,7,size=DIM)
    for ri in range(DIM): M[ri][ci]=int(col[ri])
   rr=rref(M)
   if rr is None: continue
   b2=bad_count(rr); self.bad_calls+=1
   # accept if improves or small anneal
   T=max(0.05,2.0*(1-step/maxsteps))
   if b2<=b or rng.random()<math.exp(-(b2-b)/T):
    cur=[list(r) for r in rr]; b=b2
   if b==0:
    self.repair_success+=1; return tuple(tuple(r) for r in rr)
  return None
 def mutate_key(self,key):
  K=[list(r) for r in key]; typ=rng.random()
  if typ<0.22: # coordinate order mutation (hitting preserved)
   if rng.random()<0.7:
    i,j=rng.choice(N,size=2,replace=False); K=[[row[j] if c==i else row[i] if c==j else row[c] for c in range(N)] for row in K]
   else:
    perm=list(rng.permutation(N)); K=[[row[perm[c]] for c in range(N)] for row in K]
   return rref(K)
  elif typ<0.60: # single/multi entry mutation
   nedit=1 if rng.random()<0.75 else 2
   for _ in range(nedit):
    ri=int(rng.integers(DIM)); ci=int(rng.integers(N)); old=K[ri][ci]; new=int(rng.integers(0,7));
    if new==old: new=(new+int(rng.integers(1,7)))%7
    K[ri][ci]=new
   return rref(K)
  elif typ<0.80: # column replacement
   ci=int(rng.integers(N)); col=rng.integers(0,7,size=DIM)
   for ri in range(DIM): K[ri][ci]=int(col[ri])
   return rref(K)
  else: # row replacement / linear row mutation
   ri=int(rng.integers(DIM)); newrow=rng.integers(0,7,size=N)
   K[ri]=[int(x) for x in newrow]
   return rref(K)
 def crossover(self):
  if len(self.pop)<2: return None
  a,b=rng.choice(len(self.pop),size=2,replace=False); A=[list(r) for r in self.pop[a]]; B=[list(r) for r in self.pop[b]]
  typ=rng.random()
  if typ<0.5:
   # row crossover: take k rows from A rest from B
   k=int(rng.integers(1,DIM)); C=A[:k]+B[k:]; return rref(C)
  else:
   # column crossover: first6 cols from A, last6 from B
   C=[[A[r][c] if c<6 else B[r][c] for c in range(N)] for r in range(DIM)]; return rref(C)
 def fresh(self):
  K=rng.integers(0,7,size=(DIM,N))
  while rref(K) is None: K=rng.integers(0,7,size=(DIM,N))
  return K
 def run(self):
  outpath=OUT/'n12_evolution.json'
  # initial seeds
  for K in SEEDS: self.try_add(rref(K))
  # initial order neighbors and single-entry neighbors of seeds
  for K in SEEDS:
   base=rref(K)
   for _ in range(10):
    key=self.mutate_key(base)
    if key is not None: self.try_add(key)
  # initial repaired random restarts
  restarts=0
  while restarts<12 and len(self.pop)<self.popsize and self.exact_evals<self.max_exact:
   K=self.fresh(); key=self.repair(K,maxsteps=160); restarts+=1
   if key is not None: self.try_add(key)
  self.restarts=restarts
  # dedupe pop
  self.pop=list(dict.fromkeys(self.pop))
  while len(self.pop)<self.popsize and self.exact_evals<self.max_exact:
   # fill via mutation attempts
   if self.pop and rng.random()<0.7:
    key=self.mutate_key(self.pop[int(rng.integers(len(self.pop)))])
   else:
    key=self.repair(self.fresh(),maxsteps=160)
   if key is not None: self.try_add(key)
  self.pop=sorted(set(self.pop),key=lambda k:self.cache[k]['R_phi'])[:self.popsize]
  for gen in range(self.max_gen):
   self.gen=gen+1; offspring=[]
   for it in range(self.offspring):
    if self.exact_evals>=self.max_exact: break
    self.attempts+=1; typ=rng.random()
    if typ<0.45 and self.pop: key=self.mutate_key(self.pop[int(rng.integers(len(self.pop)))])
    elif typ<0.62 and len(self.pop)>=2: key=self.crossover()
    elif typ<0.72 and self.pop:
     # double mutated then repair attempt
     key=self.mutate_key(self.pop[int(rng.integers(len(self.pop)))]); 
     if key is not None and bad_count(key)!=0: key=self.repair(key,maxsteps=100)
    else:
     key=self.repair(self.fresh(),maxsteps=140)
    if key is None: continue
    if bad_count(key)!=0: continue
    rec=self.try_add(key)
    if rec is not None: offspring.append(key)
   # select next population from old+offspring, unique, by Rphi with small random exploration slots
   pool=list(dict.fromkeys(self.pop+offspring)); pool=[k for k in pool if k in self.cache]
   pool.sort(key=lambda k:self.cache[k]['R_phi'])
   self.pop=pool[:self.popsize]
   if gen%5==0 or gen==self.max_gen-1:
    best=self.cache[self.pop[0]] if self.pop else self.best
    rec={'generation':self.gen,'elapsed':round(time.time()-self.t0,2),'exact_evals':self.exact_evals,'cache_size':len(self.cache),'attempts':self.attempts,'repairs':self.repairs,'repair_success':self.repair_success,'bad_calls':self.bad_calls,'pop_best_Rphi':best['R_phi'] if best else None,'global_best_Rphi':self.best['R_phi'] if self.best else None,'pop_size':len(self.pop)}
    self.hist.append(rec); print('GEN',self.gen,'elapsed',rec['elapsed'],'exact',self.exact_evals,'cache',len(self.cache),'repairs',self.repairs,'repair_succ',self.repair_success,'attempts',self.attempts,'gBestRphi',rec['global_best_Rphi'],flush=True)
    # checkpoint top records
    allrecs=sorted(self.cache.values(),key=lambda r:r['R_phi'])[:15]
    chk={'status':'running','generation':self.gen,'exact_evals':self.exact_evals,'cache_size':len(self.cache),'attempts':self.attempts,'repairs':self.repairs,'repair_success':self.repair_success,'bad_calls':self.bad_calls,'best':self.best,'top15':[{k:r[k] for k in ['K','D','R2','R_phi','R_J','R_full']} for r in allrecs],'history':self.hist}
    with open(outpath,'w') as f: json.dump(chk,f)
   if self.exact_evals>=self.max_exact: break
  self.pop=sorted(set(self.pop),key=lambda k:self.cache[k]['R_phi'])[:self.popsize]
  allrecs=sorted(self.cache.values(),key=lambda r:r['R_phi'])
  # archive top candidates
  top=[{k:r[k] for k in ['K','D','R2','R_phi','R_J','R_full','HminusL','Ea','target','C_full']} for r in allrecs[:25]]
  res={'status':'complete','budget':{'max_exact':self.max_exact,'max_gen':self.max_gen,'popsize':self.popsize,'offspring_per_gen':self.offspring},'generations_run':self.gen,'exact_unique_evaluations':self.exact_evals,'cache_size':len(self.cache),'attempts':self.attempts,'repair_attempts':self.repairs,'repair_success':self.repair_success,'initial_random_restarts':self.restarts,'bad_count_calls':self.bad_calls,'population_final':[{k:self.cache[k][k2] for k2 in ['K','D','R2','R_phi','R_J','R_full']} for k in self.pop],'best':self.best,'top25':top,'history':self.hist,'wall':round(time.time()-self.t0,2),'note':'All exact candidates rank4 and hitting bad0/2400 (RREF checked before trie_eval); stochastic search no global minimality claim. Seeds D141/D149/D171/K12base.'}
  with open(outpath,'w') as f: json.dump(res,f)
  print('SEARCH COMPLETE generations',self.gen,'exact',self.exact_evals,'cache',len(self.cache),'wall',res['wall'],'best',self.best['R_phi'],'D',self.best['D'],flush=True)
  return res
if __name__=='__main__':
 max_exact=int(sys.argv[1]) if len(sys.argv)>1 else 9000; max_gen=int(sys.argv[2]) if len(sys.argv)>2 else 150
 s=Search(max_exact=max_exact,max_gen=max_gen); s.run()
