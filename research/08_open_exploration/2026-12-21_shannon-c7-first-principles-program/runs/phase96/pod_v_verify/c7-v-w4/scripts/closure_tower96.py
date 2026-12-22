#!/usr/bin/env python3
"""Independent recursive closure DP: additive products + F2 single-column mixing with best coordinate pmax for A=n21,n12."""
import os,sys,json,time
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..'))
# load helpers from our nested audit: rebuild coset arrays via saved D
import importlib.util
# use simple local extraction
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
D30=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy'); y5=D30[:,5]; X=D30[:,9:]; A21={'0':np.unique(X[y5==0],axis=0),'plus':np.unique(X[y5==1],axis=0),'minus':np.unique(X[y5==-1],axis=0)}
D33=np.load(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/candidate95_n33_Dnew.npy'); y10=D33[:,10]; X=D33[:,21:]; A12={'0':np.unique(X[y10==0],axis=0),'plus':np.unique(X[y10==1],axis=0),'minus':np.unique(X[y10==-1],axis=0)}
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: d0=json.load(f)
u=float(d0['u']); RA0={'n21':float(json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json'))['Bdec_Rphi']['n21']),'n12':float(json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json'))['Bdec_Rphi']['n12'])}
q={}
for nm,arr in [('n21',A21),('n12',A12)]:
 qq={}
 for g in ('0','plus'):
  Z=u**(arr[g]!=0).sum(1); vec=np.array([float(Z[arr[g][:,k]!=0].sum()/Z.sum()) for k in range(arr[g].shape[1])]); qq[g]=vec
 q[nm]=qq
print('q0/qt n21',q['n21']['0'][:8],q['n21']['plus'][:8],flush=True); print('q n12',q['n12']['0'],q['n12']['plus'],flush=True)
# atoms Rphi, pmax,arg
atoms={3:(0.152490662953650324,0.2547493210370669,0),6:(0.296847404341358,0.38613105376323537,1),9:(0.41896528721671098,0.38613105376323537,5),12:(0.55908828028961521,0.45388848535858334,10),15:(0.68748495605098632,0.4819118020902589,8),18:(0.82014870366002817,0.49685349459083367,16),21:(0.94689781016811921,0.49685349459083367,10)}
delta={A:RA0[A]-float([0.946302473908208 if A=='n21' else 0.5555363850365973][0]) for A in ('n21','n12')}
# Pareto states: list dict R,pmax,arg,comp
dp={}; N=300
for n,(R,p,arg) in atoms.items(): dp[n]=[{'R':R,'pmax':p,'arg':arg,'comp':('atom',n)}]
def add_state(states,st):
 # states kept pareto; simple append then prune later
 states.append(st)
def prune(states):
 # unique rounded p keep min R
 d={}
 for s in states:
  k=round(s['pmax'],13)
  if k not in d or s['R']<d[k]['R']: d[k]=s
 arr=sorted(d.values(),key=lambda s:-s['pmax']); keep=[]; best=1e9
 for s in arr:
  if s['R']<best-1e-15: keep.append(s); best=s['R']
 return keep
t0=time.time()
for n in range(3,N+1,3):
 states=list(dp.get(n,[]))
 # additive
 for a in range(3,n//2+1,3):
  b=n-a
  if b<3 or a not in dp or b not in dp: continue
  for sa in dp[a]:
   for sb in dp[b]:
    p=max(sa['pmax'],sb['pmax']); arg=sa['arg'] if sa['pmax']>=sb['pmax'] else a+sb['arg']
    states.append({'R':sa['R']+sb['R'],'pmax':p,'arg':arg,'comp':('add',a,b,round(sa['pmax'],13),round(sb['pmax'],13))})
 # F2
 for A in ('n21','n12'):
  nA=21 if A=='n21' else 12; m=n-nA
  if m<3 or m not in dp: continue
  for sm in dp[m]:
   p=sm['pmax']; v=(1-p)*q[A]['0']+p*q[A]['plus']; k=int(np.argmax(v)); mx=float(v[k]); pnew=max(p,mx); arg=sm['arg'] if p>=mx else m+k
   R=sm['R']+RA0[A]-delta[A]*p
   states.append({'R':R,'pmax':pnew,'arg':arg,'comp':('F2',A,m,round(p,13))})
 dp[n]=prune(states)
print('DP done sec',time.time()-t0,'states total',sum(len(v) for v in dp.values()),'max states',max(len(v) for v in dp.values()),'at300',len(dp[300]),flush=True)
# current records ledger from Phase95 expansion + Phase96 nested best exact
X=json.load(open(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/audit_phase95_expanded_records_clean.json')); PR=json.load(open(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/audit_phase95_expanded_propagation_clean.json'))
nested=json.load(open(MY+'/outputs/audit_phase96_nested_candidates_clean.json')); current={int(k):float(v['R_phi']) for k,v in PR['rows'].items()}
# include nested improvements best per target exact -> floats
for tn,bt in nested['summary']['best_per_target'].items(): current[int(tn)]=float(bt['Rphi_exact'])
# old current ledger for lengths not in PR rows? PR rows include all multiples3 improved91 except27,30; add n27,n30 and old factors etc from current known; use PR rows old? current dict includes all91 improved; add non-improved multiples3 27,30
current[27]=1.2391139908767391; current[30]=1.3656332195674501
# For DP float compare tolerance; note DP optimal states include current/nested etc
improved=[]
for n in range(24,N+1,3):
 best=min(s['R'] for s in dp[n]); cur=current.get(n,1e9)
 if best<cur-1e-9: improved.append((n,best,cur,cur-best))
print('improved count',len(improved),'lengths',[x[0] for x in improved],flush=True)
for n,best,cur,d in improved[:40]: print('IMP',n,'best',best,'cur',cur,'delta',d,flush=True)
# output summary; states store comp; serialization later
out={'phase':96,'method':'independent Pareto DP additive + recursive F2 single-column using best pmax coordinate; atoms n3,6,9,12,15,18,21; A=n21,n12; up to300','atoms':atoms,'delta':delta,'q':{k:{g:v.tolist()} for k,v in q.items()},'n_improved_vs_phase96_current':len(improved),'improved':[{'n':n,'Rphi_dp':best,'current':cur,'delta':d} for n,best,cur,d in improved],'dp_states_counts':{str(n):len(v) for n,v in dp.items()},'dp_best':{str(n):min(({'R':s['R'],'pmax':s['pmax'],'arg':s['arg'],'comp':str(s['comp'])} for s in dp[n]),key=lambda x:x['R']) for n in dp}}
json.dump(out,open(MY+'/outputs/audit_phase96_closure_tower_clean.json','w'),indent=2); print('DONE')
