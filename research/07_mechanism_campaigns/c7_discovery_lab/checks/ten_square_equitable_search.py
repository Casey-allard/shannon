import numpy as np
from ortools.sat.python import cp_model
N=7; B=10
anchors={'A':(0,0),'B':(0,2),'C':(1,4),'D':(2,6),'E':(2,1),'F':(3,3),'G':(4,5),'H':(4,0),'I':(5,2),'J':(6,4)}
labels=list(anchors)
block={}
for a,(x,y) in anchors.items():
 for dx in (0,1):
  for dy in (0,1): block[((x+dx)%N,(y+dy)%N)]=labels.index(a)
vertices=[(x,y) for x in range(N) for y in range(N)]
def adj(p,q):
 dx=abs(p[0]-q[0]); dx=min(dx,N-dx); dy=abs(p[1]-q[1]); dy=min(dy,N-dy)
 return 1 if (dx<=1 and dy<=1 and (dx or dy)) else 0
A=np.zeros((49,49),dtype=int)
for i in range(49):
 for j in range(49): A[i,j]=adj(vertices[i],vertices[j])
blockidx=np.array([block.get(v,-1) for v in vertices])
holes=[i for i in range(49) if blockidx[i]<0]
bv={i:[v for v in range(49) if blockidx[v]==i] for i in range(B)}
print('holes',[vertices[i] for i in holes])
m=cp_model.CpModel()
hb=[[m.NewBoolVar(f'h{h}_{j}') for j in range(B)] for h in range(len(holes))]
[m.AddExactlyOne(row) for row in hb]
rep=[[m.NewIntVar(0,8,f'r{i}_{j}') for j in range(B)] for i in range(B)]
for i in range(B):
 for j in range(B):
  for v in bv[i]:
   m.Add(rep[i][j] == int(A[v,np.array(bv[j])].sum()) + sum(hb[h][j]*int(A[v,holes[h]]) for h in range(len(holes))))
for h0,hv in enumerate(holes):
 for i in range(B):
  for j in range(B):
   m.Add(int(A[hv,np.array(bv[j])].sum()) + sum(hb[h][j]*int(A[hv,holes[h]]) for h in range(len(holes))) == rep[i][j]).OnlyEnforceIf(hb[h0][i])
print('constraints',len(m.Proto().constraints))
solver=cp_model.CpSolver(); solver.parameters.max_time_in_seconds=120; solver.parameters.num_search_workers=8
status=solver.Solve(m); print('status',solver.StatusName(status))
if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
 asg=[next(j for j in range(B) if solver.Value(hb[h][j])) for h in range(len(holes))]
 print('assignment',[(vertices[holes[h]],labels[asg[h]]) for h in range(len(holes))])
 R=np.array([[solver.Value(rep[i][j]) for j in range(B)] for i in range(B)])
 np.set_printoptions(linewidth=200); print(R); print('eig',np.round(np.linalg.eigvalsh(R),6).tolist())
