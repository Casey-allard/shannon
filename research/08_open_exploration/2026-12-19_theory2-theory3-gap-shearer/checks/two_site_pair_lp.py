#!/usr/bin/env python3
"""Exact 2-site pair-state LP at d=2,3.

States at a vertex: MEMBER ({x}) or a nonmember local neighborhood
T_x=S-x intersected with {-1,0,1}^d\\{0}, required pairwise independent.
Independent offsets exactly make the orthant faces disjoint, so Kraft holds
automatically.  For an adjacent pair (x,x+e1), the two local states must agree
on the shared slice (offsets v with v0 in {0,1}).  Translation invariance makes
the site marginals equal; coordinate/translation averaging makes one direction
representative.  We maximize P(x MEMBER).
"""
import itertools,json,time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
HERE=Path(__file__).resolve().parent
def build(d):
 offsall=list(itertools.product((-1,0,1),repeat=d)); zero=(0,)*d
 nz=[u for u in offsall if u!=zero]; n=len(nz); adj=[0]*n
 for i,a in enumerate(nz):
  for j,b in enumerate(nz):
   if i!=j and any((a[k]==-1 and b[k]==1) or (a[k]==1 and b[k]==-1) for k in range(d)): adj[i]|=1<<j
 masks=[]; stack=[0]
 def rec(chosen,avail):
  masks.append(chosen)
  while avail:
   bit=avail&-avail; v=bit.bit_length()-1; avail^=bit
   rec(chosen|(1<<v),avail&adj[v])
 rec(0,(1<<n)-1)
 states=[('M',frozenset([zero]))]
 for m in masks:
  states.append(('N',frozenset(nz[i] for i in range(n) if m>>i&1)))
 def compat(a,b):
  A=a[1];B=b[1]
  for v in offsall:
   if v[0] in (0,1):
    vv=tuple(v[k]-(1 if k==0 else 0) for k in range(d))
    if (v in A)!=(vv in B): return False
  return True
 pairs=[(i,j) for i,a in enumerate(states) for j,b in enumerate(states) if compat(a,b)]
 maxk=max(sum(2.0**(-sum(1 for c in x if c!=0)) for x in st[1] if x!=(0,)*d) for st in states if st[0]=='N')
 return states,pairs,maxk
def solve(d):
 states,pairs,maxk=build(d); S=len(states); P=len(pairs); t0=time.time()
 c=np.zeros(P)
 for k,(i,j) in enumerate(pairs):
  if states[i][0]=='M': c[k]=-1.0
 # equalities sum P=1 plus out_i-in_i=0 (drop one redundant marginal)
 E=1+(S-1); Aeq=lil_matrix((E,P)); beq=np.zeros(E); beq[0]=1.0
 for k,(i,j) in enumerate(pairs):
  Aeq[0,k]=1.0
  if i<S-1: Aeq[1+i,k]+=1.0
  if j<S-1: Aeq[1+j,k]-=1.0
 res=linprog(c,A_eq=Aeq.tocsr(),b_eq=beq,bounds=(0,None),method='highs')
 p=-res.fun
 print(json.dumps({'d':d,'states':S,'compatible_pairs':P,'kraft_max':maxk,'kraft_max':maxk,'status':res.status,'p_member':p,'|S|_lp_bound':p*7**d,'theta_d':(7*__import__('math').cos(__import__('math').pi/7)/(1+__import__('math').cos(__import__('math').pi/7)))**d,'elapsed':time.time()-t0}),flush=True)
 return {'d':d,'states':S,'compatible_pairs':P,'kraft_max':maxk,'kraft_max':maxk,'p_member':float(p),'bound':float(p*7**d),'theta_d':(7*__import__('math').cos(__import__('math').pi/7)/(1+__import__('math').cos(__import__('math').pi/7)))**d,'status':str(res.status)}
if __name__=='__main__':
 out=[solve(d) for d in (2,3)]
 (HERE/'two_site_pair_lp.json').write_text(json.dumps(out,indent=1)+'\n')
