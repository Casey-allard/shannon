import itertools
from ortools.sat.python import cp_model
N=7; NCH=6
chords=list(itertools.combinations(range(NCH),2)); H=15
hshare=[[False]*H for _ in range(H)]
for i,c in enumerate(chords):
 for j,d in enumerate(chords): hshare[i][j]=bool(set(c)&set(d)) and i!=j
# closed H neighbourhood and closed Hbar neighbourhood
hclosed=[[i==j or hshare[i][j] for j in range(H)] for i in range(H)]
hbarclosed=[[i==j or (i!=j and not hshare[i][j]) for j in range(H)] for i in range(H)]
def cadj(a,b):
 diff=(a-b)%N; return diff in (0,1,N-1)
V=[(u,a,v) for u in range(H) for a in range(N) for v in range(H)]; n=len(V)
print('candidate vertices',n)
model=cp_model.CpModel(); x=[model.NewBoolVar(f'x{i}') for i in range(n)]
# only iterate i<j and add pair conflict
cnt=0
for i in range(n):
 u,a,v=V[i]
 for j in range(i+1,n):
  u2,a2,v2=V[j]
  if hbarclosed[u][u2] and cadj(a,a2) and hclosed[v][v2]:
   model.Add(x[i]+x[j]<=1); cnt+=1
print('conflicts',cnt)
model.Maximize(sum(x))
s=cp_model.CpSolver(); s.parameters.num_search_workers=8; s.parameters.max_time_in_seconds=300; s.parameters.log_search_progress=False
st=s.Solve(model); print('status',s.StatusName(st),'obj',s.ObjectiveValue(),'bound',s.BestObjectiveBound())
if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
 E=[V[i] for i in range(n) if s.Value(x[i])]
 print('example size',len(E)); print(E[:100])
