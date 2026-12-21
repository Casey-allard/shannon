"""Numerical check of the compression construction:
W_{v,a}=1_{v in A_a}/sqrt(w_a), Z = W X W^T for an optimal primal X of theta_w(G_A).
Verify Z is a feasible primal for theta(C7^m) with <J,Z> = weighted theta objective."""
import sys, numpy as np, json
sys.path.insert(0,'scripts')
from weighted_theta import weighted_theta_basis
theta=3.3176672073940954

def check_m1(A):
    # A: list of independent subsets of Z7
    s=len(A); w=[len(x) for x in A]
    def rel(a,b): return (a-b)%7 in (0,1,6)
    sep=[[False]*s for _ in range(s)]
    for i in range(s):
        for j in range(i+1,s):
            sep[i][j]=sep[j][i]=not any(rel(x,y) for x in A[i] for y in A[j])
    edges=[(i,j) for i in range(s) for j in range(i+1,s) if not sep[i][j]]
    r=weighted_theta_basis(s,edges,w); X=np.array(r['X'])
    W=np.zeros((7,s))
    for a,B in enumerate(A):
        for v in B: W[v,a]=1/np.sqrt(len(B))
    Z=W@X@W.T
    obj=sum(np.sqrt(w[a]*w[b])*X[a,b] for a in range(s) for b in range(s))
    # feasibility checks for C7: symmetric PSD trace1 zero on adjacent distinct pairs
    ev=np.linalg.eigvalsh((Z+Z.T)/2)
    edge_zero=max([abs(Z[i,j]) for i in range(7) for j in range(i+1,7) if rel(i,j)]+[0])
    return {"s":s,"w":w,"theta_w":r['value'],"obj_from_X":float(obj),"trace":float(np.trace(Z)),
            "min_eig_Z":float(ev.min()),"max_edge_entry_Z":float(edge_zero),"JZ":float(Z.sum()),
            "theta":theta,"JZ_minus_theta":float(Z.sum()-theta)}

examples={
 "singletons":[(i,) for i in range(7)],
 "block_024_and_singletons":[(0,2,4),(1,),(3,),(5,),(6,)],
 "block_02_and_rest":[(0,2),(1,),(3,),(4,),(5,),(6,)],
 "blocks_02_13_46_5":[(0,2),(1,3),(4,6),(5,)],
}
out={}
for name,A in examples.items():
    out[name]=check_m1(A); print(name,out[name])
with open('outputs/compression_check.json','w') as f: json.dump(out,f,indent=1)
