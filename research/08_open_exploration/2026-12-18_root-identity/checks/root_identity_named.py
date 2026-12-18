#!/usr/bin/env python3
"""Named-point verification of the conflict-count root identity at s=3/5, n=3.

Checks S62, S65, p*, S57 and the product BLK point.  The algebraic identity is general;
this script records the numbers (root pair, angle, D_o, residual) at the named points.
"""
import json
from pathlib import Path
import numpy as np

from pool_root_separator import ROOT, build_W, point_stats

HERE = Path(__file__).resolve().parent
SPC = ROOT / 'research/08_open_exploration/2026-12-18_spc-proof-blackboard'
s = 0.6
W, A3 = build_W(s)

def get_point_from_pool(idx):
    import gzip
    D=json.load(gzip.open(ROOT/'research/08_open_exploration/2026-12-18_spc-proof-blackboard/checks/marginals/pool_s0600.json.gz','rt'))
    pt=D['points'][idx]
    st=point_stats(W,A3,pt['support'],pt['m'],pt['C1'])
    st['name']=f'pool[{idx}]'; st['C1']=pt['C1']; return st

pts={}
pts['p* S87']=get_point_from_pool(0)
pts['S62']=get_point_from_pool(752)
pts['S65']=get_point_from_pool(1106)

S57=json.loads((SPC/'checks/theory/S57_below_T_point.json').read_text())['support']
st57=point_stats(W,A3,S57); st57['C1']=0.06968078633092334; st57['name']='S57'; pts['S57']=st57

# plane L = {z = 2x+3y mod 7}, uniform on its 49-point support
L=[49*x+7*y+((2*x+3*y)%7) for x in range(7) for y in range(7)]
stL=point_stats(W,A3,L); stL['C1']=-31752.0/32041.0; stL['name']='L'; pts['L']=stL

# BLK = p1 tensor p2: solve the n=1 and n=2 supports, then embed
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=A[i,(i-1)%7]=1.0
W1=np.eye(7)+s*A; W2=np.kron(W1,W1)
def solve_support(Wn,S):
    S=np.asarray(S,dtype=int); z=np.linalg.solve(Wn[np.ix_(S,S)],np.ones(len(S)))
    full=np.zeros(Wn.shape[0]); full[S]=z/z.sum(); return full
p1=solve_support(W1,[0,2,4,5,6]); p2=solve_support(W2,[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45])
blk=[49*a+i for a in np.flatnonzero(p1>0) for i in np.flatnonzero(p2>0)]
stb=point_stats(W,A3,blk); stb['C1']=0.47144472455984604  # reported exact C1 for BLK in exact_marginals.json
pts['BLK']=stb

out={}
for name,st in pts.items():
    out[name]={k:st[k] for k in ['m','C1','q','roots','phi','rho','pair','Do','Droot','C1_ref'] if k in st}
    out[name]['R']=float(st['C1']+st['Do'])
    out[name]['identity_residual']=float(abs(st['Droot']-st['Do']))
    print(name,'m=',st['m'],'C1=',st['C1'],'Do=',st['Do'],'R=',st['C1']+st['Do'])
    print('  q=',st['q'],' roots=',st['roots'])
    print('  phi=',st['phi'],'rho=',st['rho'],'pair=',st['pair'],'res=',abs(st['Droot']-st['Do']))
(HERE/'root_identity_named.json').write_text(json.dumps(out,indent=2)+'\n')