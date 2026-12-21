#!/usr/bin/env python3
"""Exact statistics at the saved n=3, s=3/5 minimizer candidate p* (support 87,
m*=2218112/77998197) parsed exactly from the prior exact checker
research/08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py.
Recomputes all rational identities; no floating optimizer is run.
"""
import ast, json, math, itertools
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
ROOT=HERE.parents[6]  # repo root? members/c7-e-w4/scripts -> up 6
# locate repo root robustly: walk up until PLAN.md exists
def find_root(p):
    for par in [p]+list(p.parents):
        if (par/"PLAN.md").exists() and (par/"research").exists(): return par
    raise RuntimeError("root not found")
ROOT=find_root(HERE)
PRIOR=ROOT/"research/08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"
tree=ast.parse(PRIOR.read_text())
S87=N87=None
for node in tree.body:
    if isinstance(node,ast.Assign) and len(node.targets)==1 and isinstance(node.targets[0],ast.Name):
        if node.targets[0].id=='S87': S87=ast.literal_eval(node.value)
        if node.targets[0].id=='N87': N87=ast.literal_eval(node.value)
assert S87 and N87 and len(S87)==len(N87)==87
D=623985576
p={i:F(n,D) for i,n in zip(S87,N87)}
assert sum(p.values())==1 and all(v>0 for v in p.values())
s=F(3,5); N=7
STATES=list(itertools.product(range(7),repeat=3))
def a_of(x,y):
    a=0
    for u,v in zip(x,y):
        d=(u-v)%N
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
NBR=[]
for x in STATES:
    row=[]
    for j,y in enumerate(STATES):
        a=a_of(x,y)
        if a is not None: row.append((j,a))
    assert len(row)==27
    NBR.append(row)
S=S87; pos={v:t for t,v in enumerate(S)}
# verify exact KKT
Wp={i:sum(p[j]*(s**a) for j,a in NBR[i] if j in p) for i in range(343)}
m=sum(p[i]*Wp[i] for i in S)
assert m==F(2218112,77998197)
assert all(Wp[i]==m for i in S)
off=min(Wp[i]-m for i in range(343) if i not in p)
assert off>0
# exact overlap stats
E=sum(p[x]*p[y]*(s**a)*a for x in S for y,a in NBR[x] if y in p)/m
E2=sum(p[x]*p[y]*(s**a)*a*a for x in S for y,a in NBR[x] if y in p)/m
VarA=E2-E*E
h={x: sum(p[y]*(s**a)*a for y,a in NBR[x] if y in p)/m for x in S}
Vh=sum(p[x]*(h[x]-E)**2 for x in S)
Vr=sum(p[x]*p[y]*(s**a)*(a-h[x]-h[y]+E)**2 for x in S for y,a in NBR[x] if y in p)/m
C1=2*Vh+E-Vr
Th=2*Vh-(VarA-E)
Ku={x: sum(p[y]*(s**a)*h[y] for y,a in NBR[x] if y in p)/m for x in S}
uK=sum(p[x]*(h[x]-E)*(Ku[x]-E) for x in S)
Gamma=Vh-uK
assert C1==Th+2*Gamma
# entropy
H=-sum(float(v)*math.log(float(v)) for v in p.values())
mf=float(m); lns=math.log(float(s))
Delta=(H+math.log(mf))/3
qx=sum(v*v for v in p.values())/m; eta=1-qx
Hq=2*H-float(E)*lns+math.log(mf)
I=-math.log(mf)+float(E)*lns
# distribution of a
adist={}
for x in S:
    for y,a in NBR[x]:
        if y in p:
            adist[a]=adist.get(a,F(0))+p[x]*p[y]*(s**a)/m
assert sum(adist.values())==1
Ha=-sum(float(v)*math.log(float(v)) for v in adist.values() if v>0)
# conditional entropy of a given X (exact probabilities)
HagX=0.0
for x in S:
    d={}
    for y,a in NBR[x]:
        if y in p: d[a]=d.get(a,F(0))+p[y]*(s**a)/m
    assert sum(d.values())==1
    HagX+=float(p[x])*(-sum(float(v)*math.log(float(v)) for v in d.values() if v>0))
out={"s":[3,5],"n":3,"support":S,"support_size":87,"m":str(m),"m_float":mf,
     "D":D,"N87":N87,"min_off_support_slack":str(off),"min_off_support_slack_float":float(off),
     "weights":[str(p[i]) for i in S],
     "E":str(E),"E_float":float(E),"Lambda":str(E/3),"Lambda_float":float(E/3),
     "E2":str(E2),"VarA":str(VarA),"VarA_float":float(VarA),"Vh":str(Vh),"Vh_float":float(Vh),
     "Vr":str(Vr),"Vr_float":float(Vr),"C1":str(C1),"C1_float":float(C1),"Theta":str(Th),"Theta_float":float(Th),
     "Gamma":str(Gamma),"Gamma_float":float(Gamma),
     "H":H,"H_per_n":H/3,"Delta":Delta,"qx":str(qx),"qx_float":float(qx),"eta":str(eta),"eta_float":float(eta),
     "Hq":Hq,"I":I,"H_Y_given_X":Hq-H,"H_q_a":Ha,"H_q_a_given_X":HagX,
     "a_dist":{str(k):str(v) for k,v in sorted(adist.items())},
     "a_dist_float":{str(k):float(v) for k,v in sorted(adist.items())}}
with open(OUT/"n3_pstar_exact.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
for k in ["m_float","Lambda_float","Delta","qx_float","eta_float","E_float","VarA_float","Vh_float","Vr_float","C1_float","Theta_float","Gamma_float","H","H_per_n","I","H_Y_given_X","H_q_a","H_q_a_given_X"]:
    print(k,out[k])
print("a_dist",out["a_dist_float"])
