import numpy as np
from ortools.sat.python import cp_model
N=7; B=10
REPS={
 'orbit0': [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)],
 'orbit1': [(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,2),(4,6),(5,4),(6,6)],
 'orbit2': [(0,1),(0,3),(1,6),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4),(6,6)],
}
vertices=[(x,y) for x in range(N) for y in range(N)]
def adj(p,q):
 dx=min(abs(p[0]-q[0]),N-abs(p[0]-q[0])); dy=min(abs(p[1]-q[1]),N-abs(p[1]-q[1]))
 return 1 if (dx<=1 and dy<=1 and (dx or dy)) else 0
A=np.zeros((49,49),dtype=int)
for i in range(49):
 for j in range(49): A[i,j]=adj(vertices[i],vertices[j])
for name,anchors in REPS.items():
 block={}
 for ai,(x,y) in enumerate(anchors):
  for dx in (0,1):
   for dy in (0,1): block[((x+dx)%N,(y+dy)%N)]=ai
 holes=[i for i,v in enumerate(vertices) if v not in block]
 bv={i:[vertices.index(v) for v in block if block[v]==i] for i in range(B)}
 m=cp_model.CpModel()
 hb=[[m.NewBoolVar(f'h{h}_{j}') for j in range(B)] for h in range(len(holes))]
 [m.AddExactlyOne(row) for row in hb]
 hi=[[m.NewIntVar(0,8,f'hi{i}_{j}') for j in range(B)] for i in range(B)]
 lo=[[m.NewIntVar(0,8,f'lo{i}_{j}') for j in range(B)] for i in range(B)]
 for i in range(B):
  for j in range(B):
   for v in bv[i]:
    ex=int(A[v,np.array(bv[j])].sum()) + sum(hb[h][j]*int(A[v,holes[h]]) for h in range(len(holes)))
    m.Add(hi[i][j]>=ex); m.Add(lo[i][j]<=ex)
 for h0,hv in enumerate(holes):
  for i in range(B):
   for j in range(B):
    ex=int(A[hv,np.array(bv[j])].sum()) + sum(hb[h][j]*int(A[hv,holes[h]]) for h in range(len(holes)))
    m.Add(hi[i][j]>=ex).OnlyEnforceIf(hb[h0][i]); m.Add(lo[i][j]<=ex).OnlyEnforceIf(hb[h0][i])
 m.Minimize(sum(hi[i][j]-lo[i][j] for i in range(B) for j in range(B)))
 s=cp_model.CpSolver(); s.parameters.num_search_workers=8; s.parameters.max_time_in_seconds=300
 st=s.Solve(m); print(name,'status',s.StatusName(st),'obj',s.ObjectiveValue() if st in (cp_model.OPTIMAL,cp_model.FEASIBLE) else None,'wall',round(s.WallTime(),2))
 if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
  print(name,'defect matrix ranges:'); print(np.array([[s.Value(hi[i][j])-s.Value(lo[i][j]) for j in range(B)] for i in range(B)]))
  asg=[next(j for j in range(B) if s.Value(hb[h][j])) for h in range(len(holes))]
  print(name,'assignment',[(vertices[holes[h]],asg[h]) for h in range(len(holes))])
