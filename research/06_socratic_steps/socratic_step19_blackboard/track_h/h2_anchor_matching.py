import numpy as np, json
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from ortools.sat.python import cp_model
SRC="/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/"
P=np.loadtxt(SRC+"g710_verts.txt",dtype=np.int64)
d=np.abs(P[:,None,:]-P[None,:,:]); d=np.minimum(d,7-d); A=np.all(d<=1,axis=2); np.fill_diagonal(A,False)
with open("h1_partition.json") as f: part=json.load(f)
core=np.array(part["core"]); Ac=A[np.ix_(core,core)]
S1=part["S1"]; S2=part["S2"]; ports=part["ports"]
i1={v:k for k,v in enumerate(S1)}; i2={v:k for k,v in enumerate(S2)}
B=Ac[np.ix_(S1,S2)].copy()   # rows S1, cols S2
print("B edges",B.sum(),"perfect matching size",maximum_bipartite_matching(csr_matrix(B.astype(int)),perm_type='column').__ge__(0).sum())
anchors={}
Bp=B.copy()
for p in ports:
    n1=[v for v in S1 if Ac[p,v]]; n2=[v for v in S2 if Ac[p,v]]
    if len(n1)==1:
        a=i1[n1[0]]; anchors[p]=("S1",n1[0])
        keep=np.zeros(len(S2),bool); keep[[i2[v] for v in n2]]=True
        Bp[a,~keep]=False
    elif len(n2)==1:
        b=i2[n2[0]]; anchors[p]=("S2",n2[0])
        keep=np.zeros(len(S1),bool); keep[[i1[v] for v in n1]]=True
        Bp[~keep,b]=False
    else: print("port without anchor",p)
    print("port",p,"anchor",anchors[p],"anchor deg in B",B[i1[anchors[p][1]]].sum() if anchors[p][0]=="S1" else B[:,i2[anchors[p][1]]].sum(),
          "common nbrs",(Bp[i1[anchors[p][1]]].sum() if anchors[p][0]=="S1" else Bp[:,i2[anchors[p][1]]].sum()))
# opposite-side anchors: delete (a,b)
for p,(sp,a) in anchors.items():
    for q,(sq,b) in anchors.items():
        if sp=="S1" and sq=="S2": Bp[i1[a],i2[b]]=False
print("distinct anchors",len(set(v for _,v in anchors.values())))
m=maximum_bipartite_matching(csr_matrix(Bp.astype(int)),perm_type='column')
print("B' edges",Bp.sum(),"max matching",(m>=0).sum(),"deficiency",335-(m>=0).sum())
# exact clique cover number of G_678 via CP-SAT on cliques of size<=3
n=len(core); edges=[(i,j) for i,j in zip(*np.nonzero(np.triu(Ac)))]
tris=[]
for p in ports:
    nb=np.nonzero(Ac[p])[0]
    for x in range(len(nb)):
        for y in range(x+1,len(nb)):
            if Ac[nb[x],nb[y]]: tris.append((p,nb[x],nb[y]))
print("triangles",len(tris))
mdl=cp_model.CpModel()
cl=[(v,) for v in range(n)]+edges+tris
x=[mdl.NewBoolVar(f"c{k}") for k in range(len(cl))]
cov={v:[] for v in range(n)}
for k,c in enumerate(cl):
    for v in c: cov[v].append(x[k])
for v in range(n): mdl.Add(sum(cov[v])>=1)
mdl.Minimize(sum(x)); s=cp_model.CpSolver(); s.parameters.num_workers=16; s.parameters.max_time_in_seconds=300
st=s.Solve(mdl); print("chi_bar(G_678) =",s.ObjectiveValue(),"bound",s.BestObjectiveBound())
