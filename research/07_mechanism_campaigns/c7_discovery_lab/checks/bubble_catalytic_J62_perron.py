import ast,itertools,json,numpy as np
from ortools.sat.python import cp_model
N=7; chords=list(itertools.combinations(range(6),2)); H=15
share=[[bool(set(chords[i])&set(chords[j])) and i!=j for j in range(H)] for i in range(H)]
hc=[[i==j or share[i][j] for j in range(H)] for i in range(H)]
hbc=[[i==j or not share[i][j] for j in range(H)] for i in range(H)]
def ca(a,b): return (a-b)%7 in (0,1,6)
V=[(u,a,v) for u in range(H) for a in range(7) for v in range(H)]; n=len(V)
idx={t:i for i,t in enumerate(V)}
conf=[0]*n
for i,(u,a,v) in enumerate(V):
 b=0
 for u2 in range(H):
  if hbc[u][u2]:
   for a2 in range(7):
    if ca(a,a2):
     for v2 in range(H):
      if hc[v][v2]: b|=1<<idx[(u2,a2,v2)]
 conf[i]=b
E=[tuple(x) for x in ast.literal_eval(open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/bubble_catalytic_J62.log').read().strip().splitlines()[-1])]
def matrix(E):
 M=np.zeros((H,H),int)
 for u,a,v in E: M[u,v]+=1
 return M
def perron(E):
 M=matrix(E); w, vr=np.linalg.eig(M); j=int(np.argmax(np.abs(w))); lam=w[j].real; r=np.real(vr[:,j]); l=np.real(np.linalg.eig(M.T)[1][:,np.argmax(np.abs(np.linalg.eig(M.T)[0]))]);
 if r.sum()<0: r=-r
 if l.sum()<0: l=-l
 r=np.maximum(r,0); l=np.maximum(l,0); return lam,r,l
lam,r,l=perron(E); print('base lam',lam,'r',np.round(r,4),'l',np.round(l,4))
weights=[]
for (u,a,v) in V:
 w=max(0,l[u]*r[v]); weights.append(w)
print('nonzero weights',sum(1 for w in weights if w>1e-12))
mx=max(weights) or 1.0
wint=[max(1,int(round(5000*w/mx))+1) for w in weights]
model=cp_model.CpModel(); x=[model.NewBoolVar(f'x{i}') for i in range(n)]
cnt=0
for i in range(n):
 b=conf[i]>>i
 for j in range(i+1,n):
  if (conf[i]>>j)&1: model.Add(x[i]+x[j]<=1); cnt+=1
print('constraints',cnt)
model.Maximize(sum(wint[i]*x[i] for i in range(n)))
for i in range(n): model.AddHint(x[i],1 if V[i] in set(E) else 0)
s=cp_model.CpSolver(); s.parameters.num_search_workers=8; s.parameters.max_time_in_seconds=300
st=s.Solve(model); print('STATUS',s.StatusName(st),'OBJ',s.ObjectiveValue(),'BOUND',s.BestObjectiveBound(),'WALL',s.WallTime())
if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
 F=[V[i] for i in range(n) if s.Value(x[i])]
 M=matrix(F); lam2=max(abs(np.linalg.eigvals(M))); print('SIZE',len(F),'RHO',lam2); print('rows',M.sum(1).tolist()); print('E',F)
 json.dump({'weights_from':E,'E':F,'rho':lam2,'objective':s.ObjectiveValue()},open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/bubble_catalytic_J62_perron_result.json','w'))
