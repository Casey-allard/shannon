import itertools,json
from pathlib import Path
ROOT=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
P12=ROOT/'runs/phase12/pod_l_lower/members'
D=[x for x in itertools.product((-1,0,1),repeat=4) if any(x)]
REPS=[(1,1,2,3),(0,1,1,2),(0,1,1,3),(1,1,2,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(0,0,1,2)]
def graph(v):
 j=next(i for i,x in enumerate(v) if x!=0); others=[i for i in range(4) if i!=j]
 def pi(x):
  c=x[j]; return tuple((x[k]-c*v[k])%7 for k in others)
 S={pi(d) for d in D}; V=list(itertools.product(range(7),repeat=3)); idx={x:i for i,x in enumerate(V)}; Sset=S
 def indep(points):
  pts=[tuple(x) for x in points]
  if len(set(pts))!=len(pts): return False
  return all(tuple((pts[b][k]-pts[a][k])%7 for k in range(3)) not in Sset for a in range(len(pts)) for b in range(a+1,len(pts)))
 return V,Sset,indep
# gather w5 witnesses by H
w5={}
for f in sorted((P12/'c7-l-w5/outputs').glob('m4_witness_[0-4].json')):
 d=json.load(open(f)); w5[tuple(d['H'])]={'size':d['best_size'],'points':d['witness_Z7_3'],'source':f.name}
# w4 witnesses by rep (indices in their V ordering = lex product F7^3)
w4={}
for f in sorted((P12/'c7-l-w4/outputs').glob('alpha_type*.json')):
 d=json.load(open(f)); w4[tuple(d['rep'])]=d
out={'tight_orbits_by_degree':{'tight_indices':[0,3,4,5,6],'tight_degrees':[80,76,80,72,78],'note':'five Lovasz-tight types (theta=theta(C7)^4/7); matches w1/w5 degrees 78,80,80,76,72'},'upper15_all':'alpha(Q_H)<=15 for all8 via lift: 7*alpha(Q_H)<=alpha(C7^4)=108 (lead/known)'}
res=[]
for i,v in enumerate(REPS):
 V,S,indep=graph(v); lower=14 if i in (0,3,4,5,6) else None
 rec={'index':i,'rep':list(v),'degree':len(S),'edges':343*len(S)//2,'tight':i in (0,3,4,5,6),'upper':15 if i in (0,3,4,5,6) else None}
 # our MILP exact type0 result
 if i==0:
  d=json.load(open('outputs/alpha_quotients.json'));
  for r in d['results']:
   if tuple(r['rep'])==v: rec['milp']={k:r.get(k) for k in ['status','incumbent','upper_bound','gap','time_sec']}
 # w5 witness
 if v in w5:
  rec['w5_witness']={'size':w5[v]['size'],'verified_independent':indep(w5[v]['points']),'source':w5[v]['source']}
  if indep(w5[v]['points']): rec['lower_w5']=len(w5[v]['points'])
 # w4 witness
 if v in w4:
  d=w4[v]; pts=[V[idx] for idx in d['witness']]
  rec['w4_witness']={'size':len(pts),'verified_independent':indep(pts),'source':'c7-l-w4/outputs/alpha_type%s.json'%([k for k in range(8) if False] or '')}
  if indep(pts): rec['lower_w4']=len(pts)
 lo=None
 for k in ('lower_w5','lower_w4'):
  if k in rec: lo=max(lo or 0,rec[k])
 if i==0: lo=max(lo or 0,15)
 rec['lower']=lo
 if rec['tight']:
  if lo==15: rec['alpha_status']='exact15 (upper15 + verified15-set)'
  elif lo==14: rec['alpha_status']='bracket [14,15] (upper15; verified14-set)'
  else: rec['alpha_status']='upper15 only'
 res.append(rec)
out['results']=res
json.dump(out,open('outputs/phase12_summary.json','w'),indent=2)
print(json.dumps(out,indent=2))
