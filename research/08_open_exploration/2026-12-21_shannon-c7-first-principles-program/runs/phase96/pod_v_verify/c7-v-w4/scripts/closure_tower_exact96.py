#!/usr/bin/env python3
import os,sys,json,time
from decimal import Decimal,getcontext
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); getcontext().prec=90
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
# exact factor receipts
W1=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json'))
K3=np.array([[1,2,3]],dtype=np.int64); K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
d91=json.load(open(CR+'/runs/phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))
K6=np.array(d91['n6_K6min_D11']['K_rows'],dtype=np.int64); K9=np.array(d91['n9_Kopt_A']['K_rows'],dtype=np.int64); K15=np.array(d91['n15final_D563']['K_rows'],dtype=np.int64); K18=np.array(d91['n18new_D2069']['K_rows'],dtype=np.int64); K21=np.array(d91['n21_current_D7721']['K_rows'],dtype=np.int64)
K_atom={3:K3,6:K6,9:K9,12:K12,15:K15,18:K18,21:K21}
# Also exact K for Phase96 atoms? closure atoms only old 3..21.
D_atom={n:A.build_D_mitm(K) for n,K in K_atom.items()}
print('atom sizes',{n:len(D) for n,D in D_atom.items()},flush=True)
# exact u, ln1u; exact q vectors for A cosets using arrays extracted from D30/D33 as before
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: d0=json.load(f); u=Decimal(d0['u']); ln1u=Decimal(d0['ln1u'])
uF=float(u)
D30=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy'); y5=D30[:,5]; X=D30[:,9:]; A21={'0':np.unique(X[y5==0],axis=0),'plus':np.unique(X[y5==1],axis=0),'minus':np.unique(X[y5==-1],axis=0)}
D33=np.load(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/candidate95_n33_Dnew.npy'); y10=D33[:,10]; X=D33[:,21:]; A12={'0':np.unique(X[y10==0],axis=0),'plus':np.unique(X[y10==1],axis=0),'minus':np.unique(X[y10==-1],axis=0)}
def upows(w):
 arr=[Decimal(1)]*(w+1)
 for i in range(1,w+1): arr[i]=arr[i-1]*u
 return arr
q_exact={}
for nm,ar in [('n21',A21),('n12',A12)]:
 qq={}
 for g in ('0','plus'):
  Xg=ar[g]; wt=np.sum(Xg!=0,axis=1); up=upows(int(wt.max())); Z=sum((up[int(w)] for w in wt),Decimal(0)); qq[g]=[sum((up[int(wt[i])] for i in range(len(Xg)) if Xg[i,k]!=0),Decimal(0))/Z for k in range(Xg.shape[1])]
 q_exact[nm]=qq
# atom exact Rphi and exact pmax profile/profile values
# Load exact Rphi strings
R_exact={}
for name,n in [('n3',3),('n9',9),('n12',12),('n15',15),('n18',18),('n21',21)]: R_exact[n]=W1['factor_tokens'][name]['R_phi']
# n6 exact from phase91 record string
R_exact[6]=d91['n6_K6min_D11']['R_phi']
RA0={'n21':W1['Bdec_Rphi']['n21'],'n12':W1['Bdec_Rphi']['n12']}
# exact delta from our receipts
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_Ap_dec.json') as f: fp=json.load(f)
with open(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/audit_phase95_candidate_n33_exact_clean.json') as f: c12=json.load(f)['cosets']
delta={'n21':Decimal(d0['R_phi'])-Decimal(fp['R_phi']),'n12':Decimal(c12['0']['R_phi'])-Decimal(c12['-1']['R_phi'])}
print('delta exact', {k:str(v) for k,v in delta.items()},flush=True)
# exact atom profiles coordinate pmax vectors
prof_atom={}; Rnum_atom={}
for n,D in D_atom.items():
 wt=np.sum(D!=0,axis=1); up=upows(int(wt.max())*2); Z=sum((up[int(w)] for w in wt),Decimal(0)); prof=[]
 for k in range(D.shape[1]):
  vals=D[:,k]; num=sum((up[int(wt[i])] for i in range(len(D)) if vals[i]!=0),Decimal(0)); prof.append(num/Z)
 prof_atom[n]=prof; Rnum_atom[n]=Decimal(R_exact[n])
print('atom R exact', {n:str(Rnum_atom[n])[:45] for n in Rnum_atom},flush=True)
# float q for DP
qfloat={A:{g:np.array([float(x) for x in q_exact[A][g]]) for g in ('0','plus')} for A in ('n21','n12')}
atoms_float={n:(float(Rnum_atom[n]),float(max(prof_atom[n])),int(np.argmax([float(x) for x in prof_atom[n]]))) for n in D_atom}
RA0f={'n21':float(RA0['n21']),'n12':float(RA0['n12'])}; deltaf={A:float(delta[A]) for A in delta}
# DP with parent references
class St:
 __slots__=('n','R','pmax','arg','kind','a','b','A','left','right')
 def __init__(self,n,R,pmax,arg,kind,a=None,b=None,A=None,left=None,right=None): self.n=n; self.R=R; self.pmax=pmax; self.arg=arg; self.kind=kind; self.a=a; self.b=b; self.A=A; self.left=left; self.right=right
dp={n:[St(n,atoms_float[n][0],atoms_float[n][1],atoms_float[n][2],'atom',a=n)] for n in D_atom}
def prune(states):
 d={}
 for s in states:
  k=round(s.pmax,13)
  if k not in d or s.R<d[k].R: d[k]=s
 arr=sorted(d.values(),key=lambda s:-s.pmax); keep=[]; best=1e9
 for s in arr:
  if s.R<best-1e-15: keep.append(s); best=s.R
 return keep
N=300
for n in range(3,N+1,3):
 states=list(dp.get(n,[]))
 for a in range(3,n//2+1,3):
  b=n-a
  if b<3 or a not in dp or b not in dp: continue
  for sa in dp[a]:
   for sb in dp[b]:
    p=max(sa.pmax,sb.pmax); arg=sa.arg if sa.pmax>=sb.pmax else a+sb.arg
    states.append(St(n,sa.R+sb.R,p,arg,'add',left=sa,right=sb))
 for A in ('n21','n12'):
  nA=21 if A=='n21' else 12; m=n-nA
  if m<3 or m not in dp: continue
  for sm in dp[m]:
   p=sm.pmax; v=(1-p)*qfloat[A]['0']+p*qfloat[A]['plus']; k=int(np.argmax(v)); mx=float(v[k]); pnew=max(p,mx); arg=sm.arg if p>=mx else m+k
   R=sm.R+RA0f[A]-deltaf[A]*p; states.append(St(n,R,pnew,arg,'f2',A=A,left=sm))
 dp[n]=prune(states)
# current ledger exact from Phase95 propagation rows + nested best exact
X=json.load(open(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/audit_phase95_expanded_records_clean.json')); PR=json.load(open(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/audit_phase95_expanded_propagation_clean.json')); NW=json.load(open(MY+'/outputs/audit_phase96_nested_candidates_clean.json'))
current={int(k):Decimal(v['R_phi']) for k,v in PR['rows'].items()};
for tn,bt in NW['summary']['best_per_target'].items(): current[int(tn)]=Decimal(bt['Rphi_exact'])
current[27]=Decimal('1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621345'); current[30]=Decimal('1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644613444577737707050711')
# memoized exact profile & R for states
memo={}
def exact_state(s):
 if id(s) in memo: return memo[id(s)]
 if s.kind=='atom':
  prof=prof_atom[s.a]; R=Rnum_atom[s.a]
 elif s.kind=='add':
  lp,lr=exact_state(s.left); rp,rr=exact_state(s.right); prof=lp+rp; R=lr+rr
 else:
  pp,pr=exact_state(s.left); A=s.A; p=pp[s.left.arg]; xb=[(Decimal(1)-p)*q_exact[A]['0'][k]+p*q_exact[A]['plus'][k] for k in range(len(q_exact[A]['0']))]; prof=pp+xb; R=pr+Decimal(RA0[A])-delta[A]*p
 memo[id(s)]=(prof,R); return prof,R
# improved vs our current exact/nested ledger
improved=[]
for n in range(24,N+1,3):
 st=min(dp[n],key=lambda s:s.R); prof,R=exact_state(st)
 cur=current.get(n)
 if cur is None: continue
 if R<cur-Decimal('1e-30'): improved.append((n,st,R,cur))
print('improved count',len(improved),'lengths',[x[0] for x in improved],flush=True)
def tree_json(s,seen):
 if id(s) in seen: return {'id':seen[id(s)]}
 idx=len(seen); seen[id(s)]=idx
 if s.kind=='atom': return {'id':idx,'kind':'atom','n':s.a}
 if s.kind=='add': return {'id':idx,'kind':'add','left':tree_json(s.left,seen),'right':tree_json(s.right,seen)}
 return {'id':idx,'kind':'f2','A':s.A,'parent':tree_json(s.left,seen)}
rows=[]; seen={}
for n,st,R,cur in improved:
 rows.append({'n':n,'Rphi_exact_recursive':str(R),'current_exact':str(cur),'delta_new_minus_current':str(R-cur),'strict_lower':bool(R<cur),'applied':str(cur-R),'pmax_float':st.pmax,'argmax_coord':st.arg,'tree':tree_json(st,seen)})
 print('IMP',n,'R',str(R)[:90],'cur',str(cur)[:65],'delta',str(R-cur)[:45],flush=True)
out={'phase':96,'method':'Independent recursive closure Pareto DP (additive + F2 single-column with best-coordinate pmax) up to300; atoms n3,n6,n9,n12,n15,n18,n21; A=n21,n12; exact recursive Rphi from exact profiles; current comparisons to Phase95 expanded + Phase96 nested best exact','n_improved_vs_current_exact':len(rows),'improved_lengths':[r['n'] for r in rows],'improved':rows,'atoms_exact_Rphi':{str(n):str(Rnum_atom[n]) for n in Rnum_atom},'delta_exact':{k:str(v) for k,v in delta.items()},'n_states_total':sum(len(v) for v in dp.values()),'dp_best_values':{str(n):min(s.R for s in dp[n]) for n in dp}}
json.dump(out,open(MY+'/outputs/audit_phase96_closure_tower_exact_clean.json','w'),indent=2); print('DONE')
