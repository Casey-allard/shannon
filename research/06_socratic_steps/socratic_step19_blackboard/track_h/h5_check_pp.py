# zero-shared-code check of the port-capacity (PP) numbers: weighted theta of Q, H6; Z_m identities
import numpy as np, cvxpy as cp, itertools
def theta_w(adj, w):
    n=len(w); X=cp.Variable((n,n),symmetric=True); s=np.sqrt(w)
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i in range(n) for j in range(i+1,n) if adj[i][j]]
    pr=cp.Problem(cp.Maximize(s@X@s),cons); pr.solve(solver=cp.CLARABEL); return pr.value
# Q: pentagon B-A-V-H-D-B
L=["B","A","V","H","D"]; wQ=np.array([37,19,8,8,26.])
adjQ=[[abs(i-j)%5 in (1,4) for j in range(5)] for i in range(5)]
tQ=theta_w(adjQ,wQ); print("theta_w(Q)=",tQ)
# H6 = Q-letters with B weight 359 + N(322) pendant on B
w6=np.array([359,19,8,8,26,322.]); adj6=[[False]*6 for _ in range(6)]
for i in range(5):
    for j in range(5): adj6[i][j]=adjQ[i][j]
adj6[0][5]=adj6[5][0]=True
t6=theta_w(adj6,w6); print("theta_w(H6)=",t6,"322+theta_w(Q)=",322+tQ)
# verify Lovasz code in Q^2 is independent (confusable iff each coord equal or adjacent)
code=[(0,0),(1,2),(2,4),(3,1),(4,3)]
conf=lambda a,b: a==b or adjQ[a][b]
ok=all(not(conf(x[0],y[0]) and conf(x[1],y[1])) for x,y in itertools.combinations(code,2))
print("Lovasz code independent:",ok,"weight",sum(wQ[a]*wQ[b] for a,b in code))
print("rates: (322+sqrt2089)^(1/5)=",(322+2089**0.5)**0.2,"  (322+theta_w(Q))^(1/5)=",(322+tQ)**0.2, " C23=3.2588407547461085")
