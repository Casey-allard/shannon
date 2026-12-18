import numpy as np, json, cvxpy as cp, scipy.sparse.csgraph as csg
SRC="/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/"
P=np.loadtxt(SRC+"g710_verts.txt",dtype=np.int64)
d=np.abs(P[:,None,:]-P[None,:,:]); d=np.minimum(d,7-d); A=np.all(d<=1,axis=2); np.fill_diagonal(A,False)
part=json.load(open("h1_partition.json")); core=np.array(part["core"]); Ac=A[np.ix_(core,core)]; ports=part["ports"]
D=csg.shortest_path(Ac.astype(float),unweighted=True)
print("port pairwise distances"); print(D[np.ix_(ports,ports)].astype(int))
def theta(Adj):
    n=len(Adj); X=cp.Variable((n,n),symmetric=True)
    E=np.argwhere(np.triu(Adj))
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]
    pr=cp.Problem(cp.Maximize(cp.sum(X)),cons); pr.solve(solver=cp.CLARABEL); return pr.value
# local gadget: ball of radius r around a port; theta excess over alpha of the ball
from ortools.sat.python import cp_model
def alpha(Adj):
    m=cp_model.CpModel(); x=[m.NewBoolVar("") for _ in range(len(Adj))]
    for i,j in zip(*np.nonzero(np.triu(Adj))): m.Add(x[i]+x[j]<=1)
    m.Maximize(sum(x)); s=cp_model.CpSolver(); s.parameters.num_workers=8; s.Solve(m); return s.ObjectiveValue()
for r in (2,3):
    tot=0
    for p in ports:
        ball=np.nonzero(D[p]<=r)[0]; Ab=Ac[np.ix_(ball,ball)]
        t=theta(Ab); a=alpha(Ab); tot+=t-a
        print(f"r={r} port {p}: |ball|={len(ball)} alpha={a:.0f} theta={t:.6f} excess={t-a:.6f}")
    print(f"r={r} sum of local excesses {tot:.6f}")
