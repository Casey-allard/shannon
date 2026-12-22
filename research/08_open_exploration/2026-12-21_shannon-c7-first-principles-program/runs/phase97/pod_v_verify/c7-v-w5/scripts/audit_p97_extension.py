import json,os,time,sys,math
from collections import defaultdict
D0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N=int(sys.argv[1]) if len(sys.argv)>1 else 1200
ref=json.load(open(W+'/outputs/phase96_w2_closure_reference.json')); qdat=json.load(open(D0+'/phase96/pod_e_entropy/members/c7-e-w1/outputs/02_nested_coord.json'))['q']
atoms={int(k):(float(v['R']),float(v['pmax'])) for k,v in ref['atoms'].items()}; RA0={A:float(ref['atoms'][A[1:]]['R']) for A in ['n21','n12']}; delta={A:float(ref['deltas'][A]) for A in ['n21','n12']}
q={A:([float(x) for x in qdat[A]['0']],[float(x) for x in qdat[A]['1']]) for A in ['n21','n12']}
def HA(A,p):
 q0,qt=q[A]; v=[(1-p)*q0[k]+p*qt[k] for k in range(len(q0))]; m=max(v); return (m,int(v.index(m))) if m>p else (p,-1)
def prune(cand):
 # cand list dict R,pmax,comp; group similar pmax? sort R asc keep strictly increasing pmax
 cand.sort(key=lambda s:(s['R'],-s['pmax'])); out=[]; best=-1.0
 for s in cand:
  if s['pmax']>best+1e-13: out.append(s); best=s['pmax']
 return out
t0=time.time(); dp={}; dp[0]=[{'R':0.0,'pmax':0.0,'comp':('zero',)}]
for n,(R,p) in atoms.items(): dp[n]=[{'R':R,'pmax':p,'comp':('atom',n)}]
maxfront=0; front_hist=[]
for n in range(3,N+1,3):
 cand=list(dp.get(n,[]))
 # additive splits using only proper n parts
 for a in range(3,n-2,3):
  b=n-a
  if b<3 or a not in dp or b not in dp: continue
  # use unordered split only a<=b
  if a>b: continue
  for sa in dp[a]:
   for sb in dp[b]:
    cand.append({'R':sa['R']+sb['R'],'pmax':max(sa['pmax'],sb['pmax']),'comp':('add',a,b)})
 # F2 A
 for A,nA in [('n21',21),('n12',12)]:
  m=n-nA
  if m<3 or m not in dp: continue
  for sm in dp[m]:
   pn,k=HA(A,sm['pmax']); R=sm['R']+RA0[A]-delta[A]*sm['pmax']; cand.append({'R':R,'pmax':pn,'comp':('f2',A,m,k)})
 dp[n]=prune(cand); maxfront=max(maxfront,len(dp[n]));
 if n<=300: front_hist.append((n,len(dp[n])))
print('N',N,'dp built sec',round(time.time()-t0,2),'maxfront',maxfront,flush=True)
# compare best N300 with Phase96 closure reference
refc={x['n']:x for x in json.load(open(W+'/outputs/phase96_w1_closure_reference.json'))['closure']}
md=0; bad=[]
for n in range(3,301,3):
 if n not in dp: continue
 br=min(s['R'] for s in dp[n]); rr=refc[n]['R_new']; d=abs(br-rr); md=max(md,d)
 if d>1e-10: bad.append((n,br,rr,d))
print('vs phase96 best n300 maxdiff',md,'bad',bad[:5],flush=True)
# additive-only baseline using Phase95 final eight base + base factors n27 n30 + atoms; values from phase95 w5
w5=json.load(open(D0+'/phase95/pod_e_entropy/members/c7-e-w5/submission.json')); prim={n:R for n,(R,p) in atoms.items()}; prim.update({27:float(w5['baseline_n27']['R_phi_decimal300']),30:float(w5['baseline_n30_new']['R_phi_decimal300'])});
for c in w5['single_column_candidates']: prim[c['n']]=float(c['R_phi_decimal230'])
# additive-only extension from primitives (unbounded)
Dadd=[float('inf')]*(N+1); Cadd=[None]*(N+1); Dadd[0]=0.0; Cadd[0]=()
for n in range(1,N+1):
 for k,v in prim.items():
  if k<=n and Dadd[n-k]+v<Dadd[n]-1e-15: Dadd[n]=Dadd[n-k]+v; Cadd[n]=Cadd[n-k]+(k,)
# compare recurrence best vs additive baseline; report n>300 strict lower
strict=[]; improved300plus=[]
for n in range(3,N+1,3):
 br=min(dp[n],key=lambda s:s['R'])['R']
 if Dadd[n]<float('inf'):
  d=Dadd[n]-br
  if d>1e-11:
   improved300plus.append((n,br,Dadd[n],d,Cadd[n]))
   if n>300: strict.append((n,br,Dadd[n],d,Cadd[n]))
print('recurrence lower than additive baseline count total',len(improved300plus),'n>300',len(strict),'first',strict[:12],'last',strict[-4:],flush=True)
# save best records to N (float), strict beyond300 list, frontier convergence
allbest={}
for n in range(3,N+1,3):
 if n in dp:
  s=min(dp[n],key=lambda x:x['R']); allbest[n]={'R':s['R'],'pmax':s['pmax'],'comp':s['comp'],'frontier_size':len(dp[n])}
out={'N':N,'seconds':round(time.time()-t0,2),'maxfront':maxfront,'phase96_maxdiff':md,'allbest':allbest,'strict_lower_vs_additive_baseline_count':len(improved300plus),'strict_lower_gt300':[{'n':n,'R':R,'additive_baseline':A,'gain':g,'additive_comp':c} for n,R,A,g,c in strict],'maxfront_n_gt300':max(len(dp[n]) for n in range(303,N+1,3)) if N>=303 else None}
json.dump(out,open(W+f'/outputs/independent_phase97_closure_N{N}.json','w'),indent=1,default=list)
print('saved N',N,flush=True)
