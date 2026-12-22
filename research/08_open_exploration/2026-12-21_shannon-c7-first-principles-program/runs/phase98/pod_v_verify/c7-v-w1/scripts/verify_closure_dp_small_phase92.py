#!/usr/bin/env python3
"""Validate closed-set/Held-Karp compression on n6 D11 and n12 D153 against full subset DP costs; exact closure definitions."""
import sys,math,pickle,json,itertools
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_n18new_eval import phi as phi_own
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';D=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'));found=json.load(open('outputs/own_order_dp_foundations_phase92.json'))
out={}
for label,dkey,n,dpkey in [('n6','D6',6,'n6_allorders'),('n12','D12',12,'n12_dp')]:
 Ds=D[dkey];m=len(Ds);digs=[[d[j] for j in range(n)] for d,w,t in Ds];wt=np.array([t for d,w,t in Ds]);p=wt/wt.sum();FULL=(1<<n)-1
 # agreement masks per pair
 eqs=set()
 for i in range(m):
  for j in range(i+1,m):
   mask=0
   for c in range(n):
    if digs[i][c]==digs[j][c]:mask|=1<<c
   eqs.add(mask)
 # closure[S] = AND eqmasks containing S (empty -> FULL)
 Cl=[FULL]*(1<<n)
 for S in range(1<<n):
  andm=FULL;foundany=False
  for q in eqs:
   if (q&S)==S:andm&=q;foundany=True
  Cl[S]=andm if foundany else FULL
 # verify closure operator properties idempotent/extensive/monotone sample/all
 assert all((Cl[S]&S)==S for S in range(1<<n)) and all(Cl[Cl[S]]==Cl[S] for S in range(1<<n))
 closed=[S for S in range(1<<n) if Cl[S]==S];idx={S:i for i,S in enumerate(closed)}
 # exact cost for closed S,j from grouping rows by S key
 def cost(S,j):
  groups={}
  for i in range(m):
   key=tuple(digs[i][c] for c in range(n) if S>>c&1);groups.setdefault(key,[0.0,0.0,0.0]);
   v=digs[i][j]+1;groups[key][v]+=p[i]
  val=0.0
  for a in groups.values():
   M=sum(a);C=sum((x/M)**2 for x in a);C=min(1.0,max(1/3,C));val+=M*phi_own(C)
  return val
 dist={0:0.0};par={}
 for S in closed:
  if S not in dist:continue
  for j in range(n):
   if S>>j&1:continue
   T=Cl[S|(1<<j)];nd=dist[S]+cost(S,j)
   if nd<dist.get(T,1e99):dist[T]=nd;par[T]=(S,j)
 opt=dist[FULL];# reconstruct
 path=[];T=FULL
 while T:
  S,j=par[T];path.append((S,j));T=S
 path=path[::-1];order=[];S=0
 for S0,j in path:
  assert S0==S;T=Cl[S|(1<<j)];order.append(j);extra=T&~(S|(1<<j));order.extend([k for k in range(n) if extra>>k&1]);S=T
 print(label,'states total',1<<n,'closed',len(closed),'edges',sum(n-bin(S).count('1') for S in closed),'opt_cost',opt,'full_dp',found[dpkey]['phi']['opt_cost'],'diff',opt-found[dpkey]['phi']['opt_cost'],'order',order,'validperm',sorted(order)==list(range(n)),flush=True)
 out[label]={'states_total':1<<n,'closed_states':len(closed),'edges':sum(n-bin(S).count('1') for S in closed),'closure_dp_opt_cost':opt,'full_dp_opt_cost':found[dpkey]['phi']['opt_cost'],'diff':opt-found[dpkey]['phi']['opt_cost'],'order':order,'valid_permutation':sorted(order)==list(range(n))}
json.dump(out,open('outputs/own_closure_dp_validation_phase92.json','w'),indent=1);print('written')
