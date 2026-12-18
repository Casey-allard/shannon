#!/usr/bin/env python3
"""Stage 1: lock the exact target m3(3/5) <= m* and the certificate acceptance criterion.

Data S87/N87 are parsed from the prior exact checker; no sympy is needed because only data are used.
"""
import ast, itertools, json
from fractions import Fraction as F
from pathlib import Path

HERE=Path(__file__).resolve().parent
PRIOR=HERE.parents[1]/'2026-12-18_m3-low-branch-search'/'checks'/'c1_exact_check.py'
tree=ast.parse(PRIOR.read_text())
S87=N87=None
for node in tree.body:
    if isinstance(node,ast.Assign) and len(node.targets)==1 and isinstance(node.targets[0],ast.Name):
        if node.targets[0].id=='S87': S87=ast.literal_eval(node.value)
        if node.targets[0].id=='N87': N87=ast.literal_eval(node.value)
assert S87 and N87 and len(S87)==len(N87)==87
D=623985576
p=[F(0)]*343
for i,n in zip(S87,N87): p[i]=F(n,D)
assert sum(p)==1 and all(p[i]>0 for i in S87) and all(p[i]==0 for i in range(343) if i not in set(S87))
STATES=list(itertools.product(range(7),repeat=3)); s=F(3,5)
NBR=[]
for x in STATES:
    row=[]
    for j,y in enumerate(STATES):
        w=F(1); a=0
        for u,v in zip(x,y):
            d=(u-v)%7
            if d in (1,6): w*=s; a+=1
            elif d: w=F(0); break
        if w: row.append((j,w,a))
    assert len(row)==27
    NBR.append(row)
Wp=[sum(p[j]*w for j,w,a in NBR[i]) for i in range(343)]
m=sum(p[i]*Wp[i] for i in range(343))
on=max(abs(Wp[i]-m) for i in S87)
off=min(Wp[i]-m for i in range(343) if i not in set(S87))
assert on==0 and off>0 and m==F(2218112,77998197)
out={'D':D,'support':len(S87),'m_num':m.numerator,'m_den':m.denominator,'m_float':float(m),
     'on_support_max_residual':str(on),'off_support_min_slack_num':off.numerator,
     'off_support_min_slack_den':off.denominator,'off_support_min_slack_float':float(off),
     'sum_p':str(sum(p)),'window':'s=3/5, n=3','squared_radius':float(s*s)}
print(json.dumps(out,indent=2))
(HERE/'lock_target.json').write_text(json.dumps(out,indent=2)+'\n')
