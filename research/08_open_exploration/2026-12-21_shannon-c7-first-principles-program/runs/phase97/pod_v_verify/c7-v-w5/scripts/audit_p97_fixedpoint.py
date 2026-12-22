import numpy as np,itertools,json,os
from collections import defaultdict
from decimal import Decimal,getcontext
getcontext().prec=80
R='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
c=Decimal('0.900968867902419126236102319507445051165919162131857150053642755199782859224453230344')
for _ in range(18):
 f=8*c**3-4*c**2-4*c+1; fp=24*c*c-8*c-4; c=c-f/fp
u=Decimal(1)/(2*c)
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
def q_vectors(K,A):
 # enumerate ternary x length n and return q at coset 0 and +t using generic coset lists from known rows
 n=len(K[0]);
 if n==12:
  T=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); S=(T.astype(np.int64)@np.array(K,dtype=np.int64).T)%7; masks=[np.all(S==np.array([0,0,0,0]),axis=1),np.all(S==np.array([0,0,0,5]),axis=1)]; rows=[T[m] for m in masks]
 else:
  vals=(0,1,6); L=np.array(list(itertools.product(vals,repeat=10)),dtype=np.int8); Rr=np.array(list(itertools.product(vals,repeat=11)),dtype=np.int8); SL=(L.astype(np.int64)@np.array(K,dtype=np.int64)[:,:10].T)%7; SR=(Rr.astype(np.int64)@np.array(K,dtype=np.int64)[:,10:].T)%7; dL=defaultdict(list); dR=defaultdict(list)
  for i,s in enumerate(map(tuple,SL)): dL[s].append(i)
  for i,s in enumerate(map(tuple,SR)): dR[s].append(i)
  rows=[]
  for tt in [np.array([0]*7),np.array([0,0,3,0,0,6,0])]:
   rr=[]
   for s,li in dL.items():
    need=tuple(int(x) for x in ((tt-s)%7)); ri=dR.get(need)
    if ri:
     for i in li:
      for j in ri: rr.append(np.concatenate([L[i],Rr[j]]))
   rows.append(np.array(rr,dtype=np.int8))
 qs=[]
 for X in rows:
  wt=np.sum(X!=0,axis=1); uw=np.array([u**int(w) for w in wt],dtype=object); Z=sum(uw,Decimal(0)); q=[]
  for k in range(n):
   num=sum(uw[X[:,k]!=0],Decimal(0)); q.append(num/Z)
  qs.append(q)
 return qs
q21=q_vectors(K21,'n21'); q12=q_vectors(K12,'n12'); print('q n21 c0[13]',str(q21[0][13])[:80]); print('q n21 ct[13]',str(q21[1][13])[:80]); print('q n12 c0[10]',str(q12[0][10])[:80]); print('q n12 ct[10]',str(q12[1][10])[:80]);
pstars={};
for A,qs,k in [('n21',q21,13),('n12',q12,10)]:
 q0,qt=qs[0][k],qs[1][k]; ps=q0/(1-qt+q0); pstars[A]=ps; print(A,'active fixed p*',ps)
pstar=pstars['n21']; print('pstar joint diff',pstars['n21']-pstars['n12'])
# verify all lines <=pstar at pstar
for A,qs in [('n21',q21),('n12',q12)]:
 vals=[qs[0][k]+pstar*(qs[1][k]-qs[0][k]) for k in range(len(qs[0]))]; mx=max(vals); print(A,'max g_k(p*)',mx,'p*diff',mx-pstar,'active ks',[k for k,v in enumerate(vals) if v>pstar-Decimal('1e-60')],'slopes minmax',min(qs[1][k]-qs[0][k] for k in range(len(qs[0]))),max(qs[1][k]-qs[0][k] for k in range(len(qs[0]))))
fa=json.load(open(R+'/runs/phase96/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase96_factor_audit.json')); R0={A:Decimal(fa['cosets'][A]['0']['R_phi']) for A in ['n21','n12']}; Rt={A:Decimal(fa['cosets'][A][ '1']['R_phi']) for A in ['n21','n12']}; delta={A:R0[A]-Rt[A] for A in R0}; rates={}; costs={}
for A in ['n21','n12']:
 cost=R0[A]-delta[A]*pstar; rate=cost/int(A[1:]); costs[A]=cost; rates[A]=rate; print(A,'cost per F2 step',cost,'rate R/n',rate)
# atom rates
ref=json.load(open(W+'/outputs/phase96_w2_closure_reference.json')); atomrates={int(k):Decimal(ref['atoms'][k]['R'])/Decimal(int(k)) for k in ref['atoms']}; print('atom rates', {k:str(v)[:30] for k,v in atomrates.items()})
out={'u':str(u),'pstar':str(pstar),'pstar_n21':str(pstars['n21']),'pstar_n12':str(pstars['n12']),'active_n21_k':13,'active_n12_k':10,'costs':{A:str(costs[A]) for A in costs},'rates':{A:str(rates[A]) for A in rates},'atom_rates':{str(k):str(v) for k,v in atomrates.items()}}
# empirical slope from N10000 best dp values
dd=json.load(open(W+'/outputs/independent_phase97_closure_N10000.json')); allb={int(k):v for k,v in dd['allbest'].items()};
for n in [300,600,1200,3000,6000,9000,9999]:
 if n in allb: print('N10000 best',n,'R',allb[n]['R'],'R/n',allb[n]['R']/n,'pmax',allb[n]['pmax'],'pstar-pmax',float(pstar)-allb[n]['pmax'],'comp',allb[n]['comp'])
print('empirical slope last6000',(allb[9999]['R']-allb[3999]['R'])/(9999-3999) if 3999 in allb else None)
json.dump(out,open(W+'/outputs/independent_phase97_fixedpoint.json','w'),indent=1)
