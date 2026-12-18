import numpy as np, json, sys
from ortools.sat.python import cp_model
SRC="/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/"
def load(f): return np.loadtxt(SRC+f, dtype=np.int64)
def adj(P):
    d=np.abs(P[:,None,:]-P[None,:,:]); d=np.minimum(d,7-d)
    A=np.all(d<=1,axis=2); np.fill_diagonal(A,False); return A
def mis_all(A, k, forbid=()):
    # find one max independent set via CP-SAT
    n=len(A); m=cp_model.CpModel(); x=[m.NewBoolVar(f"x{i}") for i in range(n)]
    for i,j in zip(*np.nonzero(np.triu(A))): m.Add(x[i]+x[j]<=1)
    m.Maximize(sum(x)); s=cp_model.CpSolver(); s.parameters.num_workers=8; s.parameters.max_time_in_seconds=120
    r=s.Solve(m); return s.ObjectiveValue(), [i for i in range(n) if s.Value(x[i])]
P=load("g710_verts.txt"); A=adj(P); n=len(P)
deg=A.sum(1); iso=np.where(deg==0)[0]
print("n",n,"isolated",len(iso))
core=np.where(deg>0)[0]; Ac=A[np.ix_(core,core)]
# 2-colour the graph minus ports: find ports = vertices whose removal makes bipartite. Use BFS 2-coloring with conflicts
# find odd-cycle transversal greedily: vertices in many odd cycles; simpler: I and X are max indep sets of size 335 in core
val,S1=mis_all(Ac,0); print("alpha core",val)
S1=set(S1)
# second MIS disjoint-ish: maximize indep set avoiding S1
m=cp_model.CpModel(); x=[m.NewBoolVar(f"x{i}") for i in range(len(core))]
for i,j in zip(*np.nonzero(np.triu(Ac))): m.Add(x[i]+x[j]<=1)
for i in S1: m.Add(x[i]==0)
m.Maximize(sum(x)); s=cp_model.CpSolver(); s.parameters.num_workers=8; s.parameters.max_time_in_seconds=120; s.Solve(m)
S2=set(i for i in range(len(core)) if s.Value(x[i])); print("second disjoint MIS",len(S2))
ports=sorted(set(range(len(core)))-S1-S2); print("ports",len(ports))
# check bipartite between S1,S2
B=Ac[np.ix_(sorted(S1),sorted(S2))]
print("edges S1-S2",B.sum(), "within S1",Ac[np.ix_(sorted(S1),sorted(S1))].sum(), "within S2",Ac[np.ix_(sorted(S2),sorted(S2))].sum())
json.dump({"core":core.tolist(),"S1":sorted(int(i) for i in S1),"S2":sorted(int(i) for i in S2),"ports":[int(p) for p in ports]},open("h1_partition.json","w"))
for p in ports:
    nb=np.nonzero(Ac[p])[0]
    print("port",p,"deg",len(nb),"N∩S1",len([v for v in nb if v in S1]),"N∩S2",len([v for v in nb if v in S2]),"N∩ports",[q for q in nb if q in ports])
