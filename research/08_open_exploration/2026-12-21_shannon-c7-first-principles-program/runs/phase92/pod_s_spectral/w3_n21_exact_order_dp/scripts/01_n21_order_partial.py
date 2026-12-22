#!/usr/bin/env python3
"""Phase 92: n21 D7721 exact Held-Karp recurrence + complexity analysis; exhaustive local neighbors and sampled SA.
Exact full 2^21 DP is implemented conceptually below but transition_increment requires prefix-pattern grouping of 7721 D rows;
estimated ~10^10 block evaluations, not executed to completion here. All reported numbers are exact full-stats evals of tested orders."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True);ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
spec=importlib.util.spec_from_file_location('n21lib',os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py'));lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
U=lib.U1;LN=lib.LN1U;n=21;rank=7
K=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
rec=lib.evaluate(K,use_cache=False);D,wt=lib.buildD(rec['K']);w=U**wt.astype(float);Z=float(w.sum());rn=w/Z;Ea=float(np.sum(rn*wt));target=Ea*LN;Cfull=float(np.sum(rn*rn))
print('baseline',{k:rec[k] for k in ['D','Z','E_a','target','C_full','R_phi','R2','R_J','R_full','hit_bad']},flush=True)
def stats_order(perm):
 Dp=np.ascontiguousarray(D[:,perm]);fs=Dp.view(np.dtype((np.void,n))).ravel();idx=np.argsort(fs,kind='stable');Ds=Dp[idx];wk=rn[idx];EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));Elog[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)));prev=ch
 return float(Ephi.sum()-target),float(Elog.sum()-target),float(-np.sum(np.log(EC))-target),float(-math.log(Cfull)-target),EC.tolist(),Ephi.tolist(),Elog.tolist()
base=stats_order(list(range(n)));print('base stats check',base[:4],flush=True)
# exact transition increment routine (for recurrence validation); O(7721 * groups)
def transition(S,j):
 cols=[c for c in S];key=np.zeros(len(D),dtype=np.int64)
 for c in cols:key=key*7+D[:,c].astype(np.int64)
 uk,inv=np.unique(key,return_inverse=True);gm=np.bincount(inv,weights=rn,minlength=len(uk));child=np.bincount(inv*7+D[:,j].astype(np.int64),weights=rn,minlength=len(uk)*7).reshape(len(uk),7);C=(child[:,0]**2+child[:,1]**2+child[:,6]**2)/(gm*gm);return float(np.sum(gm*lib.phi_fast(C))),float(np.sum(gm*(-np.log(C)))),float(np.sum(gm*C))
# exact Held-Karp recurrence (not executed to completion): dp[mask], transition increments inc(mask,j)
def exact_dp_recurrence():
 N=1<<n;dp=np.full(N,np.inf);dp[0]=target;par=np.full(N,-1,dtype=np.int8)
 # loop all subsets would call transition(mask,j) for each j not in mask: 22,020,096 transitions
 return {'subsets':N,'transitions':n*(1<<(n-1)),'note':'each transition requires grouping 7721 rows by prefix pattern mask; estimated ~9e9 prefix-block evaluations; not completed in this Python run'}
# Estimate sum of distinct prefix patterns over all subsets by sampling subsets (Monte Carlo estimate; exact total not computed)
rng=np.random.default_rng(92);byk={}
for k in range(n+1):
 ns=1 if k in (0,1,2,20,21) else (30 if k in (3,4,5,6,7,15,16,17,18,19) else 80)
 vals=[]
 for _ in range(ns):
  S=rng.choice(n,k,replace=False);key=np.zeros(len(D),dtype=np.int64)
  for c in S:key=key*7+D[:,c].astype(np.int64)
  vals.append(len(np.unique(key)))
 byk[str(k)]={'mean_patterns':float(np.mean(vals)),'max_patterns':int(np.max(vals)),'C(21,k)':int(math.comb(n,k))}
est=sum(v['mean_patterns']*v['C(21,k)'] for k,v in byk.items());print('estimated total prefix blocks ~',est,flush=True)
# exhaustive single swaps (210), insertions (420 ordered), reversals (210)
def check_rec(perm,label):
 rp,r2,rj,rf,EC,Ephi,Elog=stats_order(perm);return {'label':label,'perm':[int(x) for x in perm],'Rphi':rp,'R2':r2,'RJ':rj,'Rfull':rf}
t0=time.time();res={'swaps':[],'insertions':[],'reversals':[],'random_perm':[],'sa':[]}
for a in range(n):
 for b in range(a+1,n):
  p=list(range(n));p[a],p[b]=p[b],p[a];res['swaps'].append(check_rec(p,f'swap{a}_{b}'))
print('swaps done',time.time()-t0,min(res['swaps'],key=lambda x:x['Rphi']),flush=True)
for a in range(n):
 for b in range(n):
  if a==b:continue
  p=list(range(n));x=p.pop(a);p.insert(b,x);res['insertions'].append(check_rec(p,f'ins{a}_{b}'))
print('insertions done',time.time()-t0,min(res['insertions'],key=lambda x:x['Rphi']),flush=True)
for a in range(n):
 for b in range(a+1,n):
  p=list(range(n));p[a:b+1]=reversed(p[a:b+1]);res['reversals'].append(check_rec(p,f'rev{a}_{b}'))
print('reversals done',time.time()-t0,min(res['reversals'],key=lambda x:x['Rphi']),flush=True)
# random full perms 200
for it in range(200):
 p=rng.permutation(n).tolist();res['random_perm'].append(check_rec(p,f'rand{it}'))
print('random200 done',time.time()-t0,min(res['random_perm'],key=lambda x:x['Rphi']),flush=True)
# hillclimb/SA 1500 moves: random swap or insertion; accept improvements only plus occasional uphill temperature? deterministic hillclimb first
bestp=list(range(n));bestr=base[0];curp=bestp[:];curr=bestr;accepted=0
for it in range(1500):
 p=curp[:];typ=rng.integers(0,2)
 if typ==0:
  a,b=rng.choice(n,2,replace=False);p[a],p[b]=p[b],p[a]
 else:
  a,b=rng.choice(n,2,replace=False);x=p.pop(a);p.insert(b,x)
 rp=stats_order(p)[0]
 if rp<curr-1e-12:
  curr=rp;curp=p;accepted+=1
  if rp<bestr-1e-12:bestr=rp;bestp=p[:];print('NEW BEST',bestr,bestp,flush=True)
  res['sa'].append({'it':it,'Rphi':rp,'perm':p[:]})
print('SA done',time.time()-t0,'best',bestr,bestp,'accepted',accepted,flush=True)
# summaries
baseR=base[0]
def summ(v):
 return {'trials':len(v),'lower_Rphi':sum(x['Rphi']<baseR-1e-12 for x in v),'best_Rphi':min(x['Rphi'] for x in v),'min_R2':min(x['R2'] for x in v),'best_record':min(v,key=lambda x:x['Rphi'])}
summary={k:summ(v) for k,v in res.items() if v};print('summary',summary,flush=True)
out={'baseline':{k:rec[k] for k in ['D','Z','E_a','target','C_full','R_phi','R2','R_J','R_full','hit_bad']},'base_stats_order':{'Rphi':base[0],'R2':base[1],'RJ':base[2],'Rfull':base[3],'EC':base[4],'Ephi':base[5],'Elog':base[6]},'exact_dp_recurrence':exact_dp_recurrence(),'patterns_by_k':byk,'estimated_total_prefix_blocks':est,'heuristic':{'swaps':len(res['swaps']),'insertions':len(res['insertions']),'reversals':len(res['reversals']),'random_perms':len(res['random_perm']),'SA_moves':1500,'SA_accepted':accepted,'SA_best_Rphi':bestr,'SA_best_perm':bestp,'summary':summary,'all_records':res},'exact_completed':False,'note':'exact full 2^21 Held-Karp not completed due transition grouping cost (~1e10 prefix-block evaluations); all heuristic evals are exact full D stats; no lower found if summary lower0.'}
with open(os.path.join(OUT,'01_n21_order_partial.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
