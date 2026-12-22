#!/usr/bin/env python3
import os,sys,json,time
from decimal import Decimal,getcontext
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); getcontext().prec=90
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
W1=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json'))
K3=np.array([[1,2,3]],dtype=np.int64); K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
d91=json.load(open(CR+'/runs/phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json')); K6=np.array(d91['n6_K6min_D11']['K_rows'],dtype=np.int64); K9=np.array(d91['n9_Kopt_A']['K_rows'],dtype=np.int64); K15=np.array(d91['n15final_D563']['K_rows'],dtype=np.int64); K18=np.array(d91['n18new_D2069']['K_rows'],dtype=np.int64); K21=np.array(d91['n21_current_D7721']['K_rows'],dtype=np.int64)
Kat={3:K3,6:K6,9:K9,12:K12,15:K15,18:K18,21:K21}; Dat={n:A.build_D_mitm(K) for n,K in Kat.items()}; rank_at={n:A.rank_mod7(K) for n,K in Kat.items()}
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: d0=json.load(f); u=Decimal(d0['u'])
D30=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy'); y5=D30[:,5]; X=D30[:,9:]; A21={'0':np.unique(X[y5==0],axis=0),'plus':np.unique(X[y5==1],axis=0)}
D33=np.load(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/candidate95_n33_Dnew.npy'); y10=D33[:,10]; X=D33[:,21:]; A12={'0':np.unique(X[y10==0],axis=0),'plus':np.unique(X[y10==1],axis=0)}
def upows(w):
 arr=[Decimal(1)]*(w+1)
 for i in range(1,w+1): arr[i]=arr[i-1]*u
 return arr
q={}
for nm,ar in [('n21',A21),('n12',A12)]:
 qq={}
 for g in ('0','plus'):
  Xg=ar[g]; wt=np.sum(Xg!=0,axis=1); up=upows(int(wt.max())); Z=sum((up[int(w)] for w in wt),Decimal(0)); qq[g]=[sum((up[int(wt[i])] for i in range(len(Xg)) if Xg[i,k]!=0),Decimal(0))/Z for k in range(Xg.shape[1])]
 q[nm]=qq
RA0={'n21':W1['Bdec_Rphi']['n21'],'n12':W1['Bdec_Rphi']['n12']}
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_Ap_dec.json') as f: fp=json.load(f)
with open(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/audit_phase95_candidate_n33_exact_clean.json') as f: c12=json.load(f)['cosets']
delta={'n21':Decimal(d0['R_phi'])-Decimal(fp['R_phi']),'n12':Decimal(c12['0']['R_phi'])-Decimal(c12['-1']['R_phi'])}
Rex={3:W1['factor_tokens']['n3']['R_phi'],9:W1['factor_tokens']['n9']['R_phi'],12:W1['factor_tokens']['n12']['R_phi'],15:W1['factor_tokens']['n15']['R_phi'],18:W1['factor_tokens']['n18']['R_phi'],21:W1['factor_tokens']['n21']['R_phi'],6:d91['n6_K6min_D11']['R_phi']}
prof_atom={}; Rnum_atom={}
for n,D in Dat.items():
 wt=np.sum(D!=0,axis=1); up=upows(2*int(wt.max())); Z=sum((up[int(w)] for w in wt),Decimal(0)); prof=[]
 for k in range(D.shape[1]):
  vals=D[:,k]; num=sum((up[int(wt[i])] for i in range(len(D)) if vals[i]!=0),Decimal(0)); prof.append(num/Z)
 prof_atom[n]=prof; Rnum_atom[n]=Decimal(Rex[n])
qf={A:{g:np.array([float(x) for x in q[A][g]]) for g in ('0','plus')} for A in ('n21','n12')}; RA0f={A:float(RA0[A]) for A in RA0}; deltaf={A:float(delta[A]) for A in delta}
atoms={n:(float(Rnum_atom[n]),float(max(prof_atom[n])),int(np.argmax([float(x) for x in prof_atom[n]]))) for n in Dat}
class St:
 __slots__=('R','pmax','arg','kind','a','A','left','right')
 def __init__(self,R,pmax,arg,kind,a=None,A=None,left=None,right=None): self.R=R; self.pmax=pmax; self.arg=arg; self.kind=kind; self.a=a; self.A=A; self.left=left; self.right=right
N=int(sys.argv[1]) if len(sys.argv)>1 else 600
dp={n:[St(*atoms[n],kind='atom',a=n)] for n in Dat}
# note positional atoms tuple R,pmax,arg then kind keyword; fix constructor call
dp={n:[St(atoms[n][0],atoms[n][1],atoms[n][2],'atom',a=n)] for n in Dat}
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
    states.append(St(sa.R+sb.R,p,arg,'add',left=sa,right=sb))
 for A in ('n21','n12'):
  nA=21 if A=='n21' else 12; m=n-nA
  if m<3 or m not in dp: continue
  for sm in dp[m]:
   p=sm.pmax; v=(1-p)*qf[A]['0']+p*qf[A]['plus']; k=int(np.argmax(v)); mx=float(v[k]); pn=max(p,mx); arg=sm.arg if p>=mx else m+k
   states.append(St(sm.R+RA0f[A]-deltaf[A]*p,pn,arg,'f2',A=A,left=sm))
 dp[n]=prune(states)
 if n%300==0: print('progress',n,'time',round(time.time()-t0,2),'states',len(dp[n]),flush=True)
memo={}; rankmemo={}
def exact_state(s):
 if id(s) in memo: return memo[id(s)]
 if s.kind=='atom': prof=prof_atom[s.a]; R=Rnum_atom[s.a]; rk=rank_at[s.a]
 elif s.kind=='add':
  lp,lr,lk=exact_state(s.left); rp,rr,rk2=exact_state(s.right); prof=lp+rp; R=lr+rr; rk=lk+rk2
 else:
  pp,pr,prk=exact_state(s.left); A=s.A; p=pp[s.left.arg]; xb=[(Decimal(1)-p)*q[A]['0'][k]+p*q[A]['plus'][k] for k in range(len(q[A]['0']))]; prof=pp+xb; R=pr+Decimal(RA0[A])-delta[A]*p; rk=prk+(7 if A=='n21' else 4)
 memo[id(s)]=(prof,R,rk); return prof,R,rk
rows=[]
for n in range(24,N+1,3):
 st=min(dp[n],key=lambda s:s.R); prof,R,rk=exact_state(st); rows.append({'n':n,'Rphi_exact':str(R),'rank':rk,'pmax_float':st.pmax,'arg':st.arg})
 print('ROW',n,str(R)[:95],'rank',rk,flush=True) if n<=330 else None
print('DONE DP',N,'sec',round(time.time()-t0,2),'total states',sum(len(v) for v in dp.values()),flush=True)
# compare Phase96 exact <=300
P96=json.load(open(CR+'/runs/phase96/pod_v_verify/c7-v-w4/outputs/audit_phase96_closure_tower_exact_clean.json')); pm={int(r['n']):Decimal(r['Rphi_exact_recursive']) for r in P96['improved']}
md=Decimal(0); bad=[]
for n,v in pm.items():
 rr=next(r for r in rows if r['n']==n); d=abs(Decimal(rr['Rphi_exact'])-v); md=max(md,d)
 if d>Decimal('1e-70'): bad.append((n,str(d)))
print('phase96 compare maxdiff',md,'bad count',len(bad),flush=True)
out={'phase':97,'N':N,'method':'Independent exact recursive closure to N; same Pareto DP and exact profiles Decimal90; exact Rphi/rank for all record best multiples3 24..N','N_actual':N,'states_total':sum(len(v) for v in dp.values()),'phase96_84_maxdiff':str(md),'phase96_bad':bad,'rows':rows}
json.dump(out,open(MY+'/outputs/audit_phase97_exact_closure_N'+str(N)+'.json','w'),indent=2); print('DONE',flush=True)
