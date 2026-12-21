import sys, numpy as np, time
sys.path.insert(0,'scripts')
from weighted_theta import weighted_theta_basis, theta_sdp
V=[(a,b) for a in range(7) for b in range(7)]
def rel(x,y): return all((a-b)%7 in (0,1,6) for a,b in zip(x,y))
M=[[rel(V[i],V[j]) for j in range(49)] for i in range(49)]
THETA2=3.3176672073940954**2
# choose a separated pair and build merged block system
pair=(0, next(j for j in range(1,49) if not M[0][j]))
print("pair",pair,V[pair[0]],V[pair[1]],"related?",M[pair[0]][pair[1]])
i,j=pair
# blocks: version0 = [i,j], then others singletons
others=[p for p in range(49) if p not in (i,j)]
blocks=[[i,j]]+[[p] for p in others]
s=len(blocks); sep=[[False]*s for _ in range(s)]
for a in range(s):
    for b in range(a+1,s):
        sep[a][b]=not any(M[x][y] for x in blocks[a] for y in blocks[b])
edges=[(a,b) for a in range(s) for b in range(a+1,s) if not sep[a][b]]
w=[len(b) for b in blocks]
t=time.time(); r=weighted_theta_basis(s,edges,w); print("theta_w value",r['value'],"theta^2",THETA2,"diff",r['value']-THETA2,"status",r['status'],"dt",time.time()-t)
X=r['X']
# construct W (49 x s)
W=np.zeros((49,s))
for a,B in enumerate(blocks):
    for x in B: W[x,a]=1/np.sqrt(len(B))
Z=W@X@W.T
print("TrZ",np.trace(Z),"<J,Z>",Z.sum(),"theta^2",THETA2)
ev=np.linalg.eigvalsh((Z+Z.T)/2); print("Z min eig",ev.min(),"max eig",ev.max())
# edge zeros of C7^2
max_edge=0; nedge=0
for a in range(49):
    for b in range(49):
        if a!=b and M[a][b]:
            nedge+=1; max_edge=max(max_edge,abs(Z[a,b]))
print("num ambient related pairs",nedge,"max |Z_ab| on ambient edges",max_edge)
# check M_2 Z residual: build M_2 via w3 formulas
theta=3.3176672073940954; y=(7-theta)/2
M2=np.zeros((49,49))
for a in range(49):
    for b in range(49):
        d=tuple((V[a][k]-V[b][k])%7 for k in range(2))
        # convert to {-1,0,1}
        d=[t if t<=1 else (t-7 if t>=6 else 9) for t in d]
        if a==b: M2[a,b]=theta**2-1+0  # theta^n I - J + Y; diagonal theta^2 -1
        elif any(t not in (-1,0,1) for t in d): M2[a,b]=-1
        else:
            sup=sum(1 for t in d if t!=0)
            M2[a,b]=-1 + theta**(2-sup)*y**sup
print("M2 min eig",np.linalg.eigvalsh(M2).min())
res=M2@Z
print("||M2 Z||_max",np.abs(res).max(),"||Z||_max",np.abs(Z).max(),"rel",np.abs(res).max()/np.abs(Z).max())
print("X eigen",np.linalg.eigvalsh((X+X.T)/2)[:5],"...")
