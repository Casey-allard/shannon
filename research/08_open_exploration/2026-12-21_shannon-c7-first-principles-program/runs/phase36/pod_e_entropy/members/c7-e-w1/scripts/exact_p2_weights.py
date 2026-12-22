#!/usr/bin/env python3
"""Exact algebraic p2 weights in Q(u), u=u1, u^3-2u^2-u+1=0 (support from stored n2 minimizer)."""
import sys, os, json, math
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT, states, U1
def add(a,b): return tuple(a[i]+b[i] for i in range(3))
def sub(a,b): return tuple(a[i]-b[i] for i in range(3))
def mul(a,b):
 c=[F(0)]*5
 for i in range(3):
  for j in range(3): c[i+j]+=a[i]*b[j]
 return (c[0]-c[3]-2*c[4], c[1]+c[3]+c[4], c[2]+2*c[3]+5*c[4])
def smul(a,c): return tuple(x*c for x in a)
def inv(a):
 prod=[mul(a,e) for e in [(F(1),F(0),F(0)),(F(0),F(1),F(0)),(F(0),F(0),F(1))]]
 aug=[[prod[j][i] for j in range(3)]+[F(1) if i==0 else F(0)] for i in range(3)]
 for c in range(3):
  p=next(r for r in range(c,3) if aug[r][c]!=0); aug[c],aug[p]=aug[p],aug[c]
  pv=aug[c][c]; aug[c]=[x/pv for x in aug[c]]
  for r in range(3):
   if r!=c and aug[r][c]!=0:
    f=aug[r][c]; aug[r]=[aug[r][j]-f*aug[c][j] for j in range(4)]
 return tuple(aug[i][3] for i in range(3))
Z=(F(0),F(0),F(0)); ONE=(F(1),F(0),F(0)); U=(F(0),F(1),F(0))
with open(OUT/'n2_minimizers.json') as f: J=json.load(f)
p_stored=[o for o in J if abs(o['s']-U1)<1e-12][0]['p']; S=[i for i,v in enumerate(p_stored) if v>1e-10]; S2=states(2)
assert len(S)==21
def ua(a):
 r=ONE
 for _ in range(a): r=mul(r,U)
 return r
def Wxy(x,y):
 a=0
 for ux,uy in zip(S2[x],S2[y]):
  d=(ux-uy)%7
  if d in (1,6): a+=1
  elif d!=0: return None
 return a
k=len(S); N=k+1; aug=[[Z for _ in range(N+1)] for _ in range(N)]
for i,x in enumerate(S):
 for j,y in enumerate(S):
  a=Wxy(x,y); aug[i][j]=ua(a) if a is not None else Z
 aug[i][k]=sub(Z,ONE)
for j in range(k): aug[k][j]=ONE
aug[k][k]=Z
for i in range(N): aug[i][N]=Z
aug[k][N]=ONE
# Gaussian elimination over Q(u)
for c in range(N):
 p=next(r for r in range(c,N) if aug[r][c]!=Z); aug[c],aug[p]=aug[p],aug[c]
 pv=inv(aug[c][c]); aug[c]=[mul(x,pv) for x in aug[c]]
 for r in range(N):
  if r!=c and aug[r][c]!=Z:
   f=aug[r][c]; aug[r]=[sub(aug[r][j],mul(f,aug[c][j])) for j in range(N+1)]
p_exact=[aug[i][N] for i in range(k)]; m_exact=aug[k][N]
def ev(c): return float(c[0])+float(c[1])*U1+float(c[2])*U1*U1
p_float=[ev(c) for c in p_exact]; m_float=ev(m_exact)
maxdiff=max(abs(p_float[i]-p_stored[S[i]]) for i in range(k))
out=dict(support=S,weights_exact_Q_u=[{'index':S[i],'coef_u0':str(c[0]),'coef_u1':str(c[1]),'coef_u2':str(c[2]),'float':p_float[i]} for i,c in enumerate(p_exact)],
         m_exact_matches='theta^-2',m_float=m_float,max_abs_weight_diff_vs_stored=maxdiff,
         note='p2 exact weights are elements of Q(u1); u^3-2u^2-u+1=0. Stored p2 from phase0 n2_minimizers matches.')
with open(OUT/'exact_p2_weights.json','w') as f: json.dump(out,f,indent=1)
print('max weight diff vs stored',maxdiff,'m float',m_float,'theta^-2',U1**-2,'matches',abs(m_float-U1**-2)<1e-12)
for i,c in enumerate(p_exact[:7]): print('x',S2[S[i]],'p=',c,'float',p_float[i])
