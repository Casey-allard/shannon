import itertools, sys
from ortools.sat.python import cp_model
n=int(sys.argv[1]); tl=float(sys.argv[2])
V=list(itertools.product(range(7),repeat=n))
adj7=lambda a,b: (a-b)%7 in (1,6)
# C7bar^{strong n}: x~y iff every coord equal or adjacent in C7bar (i.e. equal or NOT C7-adjacent)
def nonadj_in_G(x,y):  # distinct and non-adjacent in C7bar^n  <=> some coord C7-adjacent
    return x!=y and any(adj7(a,b) for a,b in zip(x,y))
m=cp_model.CpModel()
X={(v,c):m.NewBoolVar('') for v in range(len(V)) for c in range(5)}
for v in range(len(V)): m.Add(sum(X[v,c] for c in range(5))<=1)
bad=[(c,d) for c in range(5) for d in range(5) if (c-d)%5 in (0,1,4)]  # must map non-adjacent pairs to distinct non-adjacent C5 vertices
for i in range(len(V)):
    for j in range(i+1,len(V)):
        if nonadj_in_G(V[i],V[j]):
            for c,d in bad: m.AddBoolOr([X[i,c].Not(),X[j,d].Not()])
# symmetry: fix vertex 0 color 0 if selected (C5 rotation)
m.Add(X[0,1]+X[0,2]+X[0,3]+X[0,4]==0)
m.Maximize(sum(X.values()))
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=tl; s.parameters.num_workers=12
r=s.Solve(m); print("n",n,s.StatusName(r),"obj",s.ObjectiveValue(),"bound",s.BestObjectiveBound())
