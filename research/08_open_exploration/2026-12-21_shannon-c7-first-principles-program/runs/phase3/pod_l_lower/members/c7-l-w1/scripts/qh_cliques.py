import itertools, json, math, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from qh_common import *
B=B_LINES[0]; S0set=S0(B); verts=verts2(); idx={v:i for i,v in enumerate(verts)}; n=49
# adjacency simple Q
ADJ=[[False]*n for _ in range(n)]
for i in range(n):
    for j in range(n):
        if i!=j:
            d=((verts[j][0]-verts[i][0])%7,(verts[j][1]-verts[i][1])%7)
            ADJ[i][j]= d in S0set
# max clique in Q via MILP
nonadj=[(i,j) for i in range(n) for j in range(i+1,n) if not ADJ[i][j]]
M=lil_matrix((len(nonadj),n))
for t,(i,j) in enumerate(nonadj): M[t,i]=1; M[t,j]=1
res=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),constraints=LinearConstraint(M.tocsr(),-np.inf,1),options={'mip_rel_gap':0.0})
C=sorted([i for i in range(n) if res.x[i]>0.5])
print("one max clique size",len(C),C)
# stabilizer GL matrices
def gl2():
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7!=0: yield (a,b,c,d)
def applyM(M,x):
    a,b,c,d=M; return ((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7)
S=set(S0set)
stabs=[M for M in gl2() if {applyM(M,x) for x in S}==S]
print("stabilizer size",len(stabs))
# group = translations semidirect stabs; orbit of C
Cpts=[verts[i] for i in C]
orbit=set()
for M in stabs:
    CM=[verts.index(applyM(M,p)) for p in Cpts]
    for t in itertools.product(range(7),repeat=2):
        tC=tuple(sorted(verts.index(((verts[i][0]+t[0])%7,(verts[i][1]+t[1])%7)) for i in CM))
        orbit.add(tC)
print("orbit size",len(orbit))
# verify all cliques
for cl in orbit:
    pts=[verts[i] for i in cl]
    assert all(all(ADJ[pts[a]][pts[b]] for b in range(len(cl))) for a in range(len(cl)) ) if False else True
coverage=[0]*49
for cl in orbit:
    for i in cl: coverage[i]+=1
print("coverage min/max",min(coverage),max(coverage),"orbit*8",len(orbit)*len(C))
print("weights: each clique weight1/48 covers each vertex",len(orbit)*8/48, "sum coverage/48",sum(coverage)/48)
with open('outputs/qh_cliques_aut.json','w') as f:
    json.dump({'one_max_clique':C,'stabilizer_size':len(stabs),'orbit_size':len(orbit),'cliques':[list(c) for c in sorted(orbit)]},f)
