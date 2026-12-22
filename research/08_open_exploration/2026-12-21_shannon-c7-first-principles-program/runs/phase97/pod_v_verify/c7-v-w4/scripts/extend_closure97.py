#!/usr/bin/env python3
import os,sys,json,time
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..'))
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
# load exact q from phase96 references: recompute from saved coset extraction
D30=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy'); y5=D30[:,5]; X=D30[:,9:]; A21={'0':np.unique(X[y5==0],axis=0),'plus':np.unique(X[y5==1],axis=0)}
D33=np.load(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/candidate95_n33_Dnew.npy'); y10=D33[:,10]; X=D33[:,21:]; A12={'0':np.unique(X[y10==0],axis=0),'plus':np.unique(X[y10==1],axis=0)}
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: d0=json.load(f); uF=float(d0['u'])
q={}
for nm,ar in [('n21',A21),('n12',A12)]:
 qq={}
 for g in ('0','plus'):
  w=uF**(ar[g]!=0).sum(1); Z=w.sum(); qq[g]=np.array([float(w[ar[g][:,k]!=0].sum()/Z) for k in range(ar[g].shape[1])])
 q[nm]=qq
W1=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json')); RA0={A:float(W1['Bdec_Rphi'][A]) for A in ('n21','n12')}
Rmin={'n21':0.946302473908208,'n12':0.5555363850365973}; delta={A:RA0[A]-Rmin[A] for A in RA0}
atoms={3:(0.1524906629536505,0.2547493210370669,0),6:(0.2968474043413578,0.38613105376323537,1),9:(0.418965287216711,0.38613105376323537,5),12:(0.559088280289616,0.45388848535858334,10),15:(0.6874849560509877,0.481911802090259,8),18:(0.8201487036600246,0.4968534945908336,16),21:(0.9468978101681316,0.4968534945908336,10)}
def H(A,p):
 v=(1-p)*q[A]['0']+p*q[A]['plus']; k=int(np.argmax(v)); return max(p,float(v[k])),k
# fixed point analysis: G_A(p)=max_k line; H=max(p,G). minimal fixed point where p>=G(p)
fixed={}
for A in ('n21','n12'):
 lo,hi=0.0,1.0
 # smallest p such that p >= max lines: f(p)=p-G(p)>=0? f(0)=-maxq0<0; f(1)=1-maxqt>0; root
 for _ in range(100):
  mid=(lo+hi)/2; gm=H(A,mid)[0]
  # H(mid)==mid iff max(p,g)==p => G<=p. Since H returns max; check G
  v=(1-mid)*q[A]['0']+mid*q[A]['plus']; G=float(v.max())
  if G<=mid: hi=mid
  else: lo=mid
 pstar=hi; fixed[A]={'pstar_min':pstar,'G_at_pstar':float(((1-pstar)*q[A]['0']+pstar*q[A]['plus']).max()),'q0_max':float(q[A]['0'].max()),'qt_max':float(q[A]['plus'].max()),'argmax_q0':int(q[A]['0'].argmax()),'argmax_qt':int(q[A]['plus'].argmax())}
print('FIXED',fixed,flush=True)
# DP
class S:
 __slots__=('R','pmax','arg','kind','a','b','A','left','right')
 def __init__(self,R,pmax,arg,kind,a=None,b=None,A=None,left=None,right=None): self.R=R; self.pmax=pmax; self.arg=arg; self.kind=kind; self.a=a; self.b=b; self.A=A; self.left=left; self.right=right
N=int(sys.argv[1]) if len(sys.argv)>1 else 1200
dp={n:[S(R,p,arg,'atom',a=n)] for n,(R,p,arg) in atoms.items()}
def prune(states):
 d={}
 for s in states:
  k=round(s.pmax,12)
  if k not in d or s.R<d[k].R: d[k]=s
 arr=sorted(d.values(),key=lambda s:-s.pmax); keep=[]; best=1e9
 for s in arr:
  if s.R<best-1e-13: keep.append(s); best=s.R
 return keep
t0=time.time()
for n in range(3,N+1,3):
 states=list(dp.get(n,[]))
 for a in range(3,n//2+1,3):
  b=n-a
  if b<3 or a not in dp or b not in dp: continue
  for sa in dp[a]:
   for sb in dp[b]:
    p=max(sa.pmax,sb.pmax); arg=sa.arg if sa.pmax>=sb.pmax else a+sb.arg
    states.append(S(sa.R+sb.R,p,arg,'add',left=sa,right=sb))
 for A in ('n21','n12'):
  nA=21 if A=='n21' else 12; m=n-nA
  if m<3 or m not in dp: continue
  for sm in dp[m]:
   p=sm.pmax; pn,k=H(A,p); arg=sm.arg if p>=pn-1e-15 else m+k
   states.append(S(sm.R+RA0[A]-delta[A]*p,pn,arg,'f2',A=A,left=sm))
 dp[n]=prune(states)
 if n%300==0: print('progress',n,'time',round(time.time()-t0,1),'states',len(dp[n]),flush=True)
print('DP DONE N',N,'sec',round(time.time()-t0,2),'total states',sum(len(v) for v in dp.values()),'max',max(len(v) for v in dp.values()),flush=True)
# best per n; compare Phase96 exact for <=300 if available
P96=json.load(open(CR+'/runs/phase96/pod_v_verify/c7-v-w4/outputs/audit_phase96_closure_tower_exact_clean.json')); p96map={int(r['n']):float(r['Rphi_exact_recursive']) for r in P96['improved']}
rows=[]
for n in range(24,N+1,3):
 st=min(dp[n],key=lambda s:s.R); rows.append({'n':n,'R':st.R,'pmax':st.pmax,'arg':st.arg,'R_over_n':st.R/n})
# detect new records beyond300: relative to previous best found in dp? all best are records; list those where R/n maybe decreasing segments?
# compare <=300 against Phase96 exact values: for n in p96map check diff; for others Phase96 current ledger approximate? just report p96map matches.
diffmax=0.0; bad=[]
for n,v in p96map.items():
 st=min(dp[n],key=lambda s:s.R)
 d=abs(st.R-v)
 if d>diffmax: diffmax=d
 if d>1e-9: bad.append((n,st.R,v,d))
print('Phase96 84 exact compare maxdiff',diffmax,'bad',bad[:3],flush=True)
# summarize every 100th pmax,R/n and first records beyond300, pmax min/max sequences
seq=[(r['n'],round(r['pmax'],12),round(r['R_over_n'],12)) for r in rows if r['n']%60==0]
print('seq60',seq,flush=True)
# pmax tail min/max over n>300
tail=[r for r in rows if r['n']>300]
print('tail n',len(tail),'pmax minmax',min(r['pmax'] for r in tail),max(r['pmax'] for r in tail),'R/n last',rows[-1]['R_over_n'],'R/n300',[r for r in rows if r['n']==300][0]['R_over_n'],flush=True)
out={'phase':97,'N':N,'method':'Independent extension of Phase96 recursive closure Pareto DP additive+recursive F2 single-column best pmax; atoms n3,6,9,12,15,18,21; A=n21,n12; fixed H_A and R/n diagnostics','fixed_points':fixed,'delta':delta,'RA0':RA0,'atom_Rpmax':{str(k):v for k,v in atoms.items()},'states_total':sum(len(v) for v in dp.values()),'states_max_per_n':max(len(v) for v in dp.values()),'phase96_84_exact_maxdiff':diffmax,'phase96_84_bad':bad,'rows_every60':seq,'tail_pmax_minmax':[min(r['pmax'] for r in tail),max(r['pmax'] for r in tail)],'last_R_over_n':rows[-1]['R_over_n'],'R_over_n_at_300':[r for r in rows if r['n']==300][0]['R_over_n'],'records':rows}
json.dump(out,open(MY+'/outputs/audit_phase97_closure_extend_N'+str(N)+'.json','w'),indent=2); print('DONE')
