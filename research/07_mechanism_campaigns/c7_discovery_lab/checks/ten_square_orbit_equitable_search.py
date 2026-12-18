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
def test(Cname, anchors):
 block={}
 for ai,(x,y) in enumerate(anchors):
  for dx in (0,1):
   for dy in (0,1):
    key=((x+dx)%N,(y+dy)%N)
    assert key not in block, ('overlap',Cname,key)
    block[key]=ai
 assert len(block)==40, (Cname,len(block))
 holes=[i for i,v in enumerate(vertices) if v not in block]
 assert len(holes)==9
 bv={i:[vertices.index(v) for v in block if block[v]==i] for i in range(B)}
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
 s=cp_model.CpSolver(); s.parameters.num_search_workers=8
 st=s.Solve(m); print(Cname,'status',s.StatusName(st),'wall',round(s.WallTime(),2))
 if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
  asg=[next(j for j in range(B) if s.Value(hb[h][j])) for h in range(len(holes))]
  print(Cname,'assignment',[(vertices[holes[h]],asg[h]) for h in range(len(holes))])
  print('repmatrix',np.array([[s.Value(rep[i][j]) for j in range(B)] for i in range(B)]))
 return s.StatusName(st)
for name,C in REPS.items(): test(name,C)
