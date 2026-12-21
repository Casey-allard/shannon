#!/usr/bin/env python3
"""Resume exhaustive Aut(Q)-orbit enumeration of size-22 row-fibre solutions m (entries0..2, sum22, maximal-clique constraints), seeded with all known orbits (phase5 w3 67 + w1 8 extras =75)."""
import itertools, json, os, re, time
from collections import Counter, deque
import numpy as np, scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); os.makedirs(OUT,exist_ok=True)
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
P5W3=os.path.join(ROOT,'runs/phase5/pod_l_lower/members/c7-l-w3/outputs')
P5W1=os.path.join(ROOT,'runs/phase5/pod_l_lower/members/c7-l-w1/outputs')
p=7;n=49;B=(1,2,3);red=lambda x:((x[1]-x[0]*B[1])%p,(x[2]-x[0]*B[2])%p)
S={red(x) for x in itertools.product((-1,0,1),repeat=3) if any(x)}
V=list(itertools.product(range(p),repeat=2));vid={v:i for i,v in enumerate(V)}
adj=[[False]*n for _ in range(n)];adjmask=[]
for i in range(n):
 m=0
 for j in range(n):
  if i!=j and ((V[j][0]-V[i][0])%p,(V[j][1]-V[i][1])%p) in S:adj[i][j]=True;m|=1<<j
 adjmask.append(m)
cl=[]
def bk(R,Pm,X):
 if Pm==0 and X==0:cl.append(R);return
 u=(Pm|X).bit_length()-1 if (Pm|X) else -1
 cand=Pm&~adjmask[u] if u>=0 else Pm
 while cand:
  vb=cand&-cand;v=vb.bit_length()-1
  bk(R|vb,Pm&adjmask[v],X&adjmask[v]);Pm&=~vb;X|=vb;cand&=~vb
bk(0,(1<<n)-1,0)
assert len(cl)==1379
Acl=np.array([[1.0 if c>>i&1 else 0.0 for i in range(n)] for c in cl])
Acl2=sp.csr_matrix(np.hstack([Acl,Acl]))
A_le=sp.hstack([sp.csr_matrix(-np.eye(n)),sp.csr_matrix(np.eye(n))])
A_ub0=sp.vstack([Acl2,A_le]); b_ub0=np.concatenate([4*np.ones(len(cl)),np.zeros(n)])
Aeq=sp.csr_matrix(np.hstack([np.ones((1,n)),np.ones((1,n))])); beq=np.array([22.0])
# Aut(Q)
mats=[]
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if (a*d-b*c)%p==0:continue
    if all(((a*x+b*y)%p,(c*x+d*y)%p) in S for x,y in S):mats.append((a,b,c,d))
assert len(mats)==6
perms=[]
for A in mats:
 for t in V:
  perms.append([vid[((A[0]*V[i][0]+A[1]*V[i][1]+t[0])%7,(A[2]*V[i][0]+A[3]*V[i][1]+t[1])%7)] for i in range(n)])
assert len(perms)==294
def orbit_members(m):
 um=[1 if x>=1 else 0 for x in m]; wm=[1 if x>=2 else 0 for x in m]
 out=set()
 for perm in perms:
  uu=[0]*n;ww=[0]*n
  for i in range(n):
   if um[i]:uu[perm[i]]=1
   if wm[i]:ww[perm[i]]=1
  out.add((tuple(uu),tuple(ww)))
 return out
def canon_key(m): return min(tuple(m[p[i]] for i in range(n)) for p in perms)
# known orbits
w3=json.load(open(os.path.join(P5W3,'m22_enumerate.json')))
w1=json.load(open(os.path.join(P5W1,'size22_orbits_m012.json')))
known=[o['m'] for o in w3['orbits']]+[list(map(int,o)) for o in w1['orbits']]
# dedupe to canonical orbit reps
rep_by_canon={}
for m in known:
 rep_by_canon[canon_key(m)]=m
reps=[rep_by_canon[k] for k in sorted(rep_by_canon)]
print('known input',len(known),'distinct orbits',len(reps),flush=True)
seen=set()
for m in reps: seen |= orbit_members(m)
# cuts for all known orbit members with u0=1
cutrows=[]; cutubs=[]
def add_cuts_for(omembers):
 added=0
 for (uu,ww) in omembers:
  if uu[0]==0: continue  # incompatible with u0=1
  ones=[i for i in range(n) if uu[i]]+[n+i for i in range(n) if ww[i]]
  zeros=[i for i in range(n) if not uu[i]]+[n+i for i in range(n) if not ww[i]]
  row=np.zeros(2*n)
  for i in ones: row[i]=1.0
  for i in zeros: row[i]=-1.0
  cutrows.append(row); cutubs.append(len(ones)-1)
  added+=1
 return added
for m in reps: add_cuts_for(orbit_members(m))
print('initial cuts',len(cutrows),flush=True)
# lift test
allow=[sum((1<<w) for w in range(n) if w!=v and not adj[v][w]) for v in range(n)]
def lift_test(m):
 rows=[]
 for x,c in enumerate(m):
  for _ in range(int(c)): rows.append(x)
 h=len(rows)
 hneigh=[[] for _ in range(h)]
 for i,j in itertools.combinations(range(h),2):
  if rows[i]==rows[j] or adj[rows[i]][rows[j]]: hneigh[i].append(j);hneigh[j].append(i)
 full=(1<<n)-1
 def propagate(dom,queue):
  q=deque(queue)
  while q:
   i,j=q.popleft();di=dom[i];dj=dom[j];ndi=di;x=di
   while x:
    b=x&-x;v=b.bit_length()-1;x-=b
    if allow[v]&dj==0:ndi^=b
   if ndi!=di:
    if ndi==0:return False
    dom[i]=ndi
    for k in hneigh[i]:
     if k!=j:q.append((k,i))
  return True
 nodes=[0];found=[None];LIMIT=200000
 def search(dom):
  nodes[0]+=1
  if nodes[0]>LIMIT:raise RuntimeError('limit')
  best=None;bc=100
  for i in range(h):
   c=dom[i].bit_count()
   if c==0:return False
   if c>1 and c<bc:bc=c;best=i
  if best is None:found[0]=dom[:];return True
  x=dom[best]
  while x:
   b=x&-x;v=b.bit_length()-1;x-=b
   nd=dom[:];nd[best]=1<<v
   if propagate(nd,[(k,best) for k in hneigh[best]]) and search(nd):return True
  return False
 dom0=[full]*h;dom0[0]=1<<0
 if not propagate(dom0,[(j,0) for j in hneigh[0]]):return {'sat':False,'nodes':nodes[0]}
 try:ok=search(dom0)
 except RuntimeError:return {'sat':None,'nodes':nodes[0],'limit':True}
 if not ok:return {'sat':False,'nodes':nodes[0]}
 return {'sat':True,'nodes':nodes[0],'mapping':[[list(V[rows[i]]),list(V[found[0][i].bit_length()-1])] for i in range(h)]}
# initial lift results for known reps
orbits=[]
t0=time.time()
for m in reps:
 res=lift_test(m)
 orbits.append({'m':m,'pattern':{'rows_with_2':m.count(2),'rows_with_1':m.count(1),'support':sum(1 for x in m if x>0)},'orbit_size':len(orbit_members(m)),'lift':res})
 if res.get('sat') is True:
  json.dump(orbits[-1],open(os.path.join(OUT,'M22_FOUND.json'),'w'),indent=2)
  print('FOUND from known',m,flush=True); raise SystemExit
print('known lifts tested all false?',all(o['lift'].get('sat') is False for o in orbits),'time',time.time()-t0,flush=True)
json.dump({'completed':False,'seeded_orbits':len(orbits),'orbits':orbits,'num_orbits':len(orbits)},open(os.path.join(OUT,'m22_resume_progress.json'),'w'),indent=2)
# MILP continue
lb=np.zeros(2*n);ub=np.ones(2*n);lb[0]=1;ub[0]=1
norb=len(orbits);last_status=None
while True:
 Aall=sp.vstack([A_ub0,sp.csr_matrix(np.array(cutrows))]); ball=np.concatenate([b_ub0,np.array(cutubs)])
 res=milp(c=np.zeros(2*n),integrality=np.ones(2*n),bounds=Bounds(lb,ub),constraints=[LinearConstraint(Aall,-np.inf,ball),LinearConstraint(Aeq,beq,beq)],options={'time_limit':120,'mip_rel_gap':0.0})
 if res.status!=0 or res.x is None:
  last_status={'status':int(res.status),'message':res.message}; print('STOP',last_status,'orbits',norb,'time',time.time()-t0,flush=True); break
 z=np.round(res.x).astype(int); m=[int(z[i]+z[n+i]) for i in range(n)]
 # safety: not already seen
 om=orbit_members(m)
 if any(k in seen for k in om):
  print('WARNING duplicate orbit returned; adding cuts'); add_cuts_for(om); continue
 seen |= om
 added=add_cuts_for(om)
 lr=lift_test(m)
 norb+=1
 orbits.append({'m':m,'pattern':{'rows_with_2':m.count(2),'rows_with_1':m.count(1),'support':sum(1 for x in m if x>0)},'orbit_size':len(om),'lift':lr})
 print('orbit',norb,'m',m,'lift',lr.get('sat'),'nodes',lr.get('nodes'),'orbit_size',len(om),'cuts_added',added,'total_cuts',len(cutrows),'time',round(time.time()-t0,1),flush=True)
 # incremental save log + progress JSON
 with open(os.path.join(OUT,'m22_resume_progress.json'),'w') as fh: json.dump({'completed':False,'num_orbits':norb,'orbits':orbits,'last_status':last_status},fh,indent=2)
 if lr.get('sat') is True:
  with open(os.path.join(OUT,'M22_FOUND.json'),'w') as fh: json.dump(orbits[-1],fh,indent=2)
  print('FOUND 22-SET'); last_status={'status':'FOUND'}; break
out={'completed':(res.status!=0 or res.x is None),'num_orbits':norb,'seeded_orbits':len(reps),'orbits':orbits,'last_status':last_status,'all_lifts_false':all(o['lift'].get('sat') is False for o in orbits),'any_limit_hit':any(o['lift'].get('nodes',0)>=200000 for o in orbits),'time_sec':time.time()-t0}
json.dump(out,open(os.path.join(OUT,'m22_resume_final.json'),'w'),indent=2)
print('DONE',out['completed'],'orbits',norb,'allfalse',out['all_lifts_false'],'limit',out['any_limit_hit'],'time',out['time_sec'],flush=True)
