import ast,itertools,numpy as np
from collections import defaultdict
N=7;ch=list(itertools.combinations(range(6),2)); H=15
share=[[bool(set(ch[i])&set(ch[j])) and i!=j for j in range(H)] for i in range(H)]
hc=[[i==j or share[i][j] for j in range(H)] for i in range(H)]
hbc=[[i==j or not share[i][j] for j in range(H)] for i in range(H)]
def ca(a,b): return (a-b)%7 in (0,1,6)
V=[(u,a,v) for u in range(H) for a in range(7) for v in range(H)]
idx={t:i for i,t in enumerate(V)}; n=len(V)
conf=[0]*n; blocks={}
for i,(u,a,v) in enumerate(V):
 b=0
 for u2 in range(H):
  if hbc[u][u2]:
   for a2 in range(7):
    if ca(a,a2):
     for v2 in range(H):
      if hc[v][v2]: b |= 1<<idx[(u2,a2,v2)]
 conf[i]=b
E=[tuple(x) for x in ast.literal_eval(open("/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/bubble_catalytic_J62.log").read().strip().splitlines()[-1])]
Eset=set(E); Eb=sum(1<<idx[t] for t in E)
def mat(E):
 M=np.zeros((15,15),int)
 for u,a,v in E: M[u,v]+=1
 return M
def rho(E): return float(max(abs(np.linalg.eigvals(mat(E)))))
print('start',len(E),rho(E))
# all candidates allowed after removing e: conflict bitset with E minus e
for it in range(20):
 best=None
 for e in list(E):
  Eb2=Eb^(1<<idx[e])
  for i in range(n):
   if i in Eset: continue
   if conf[i]&Eb2==0:
    EE=E.copy(); EE.remove(e); EE.append(V[i])
    rr=rho(EE)
    if best is None or rr>best[0]: best=(rr,e,i)
 print('iter',it,'best 1swap',best[0] if best else None)
 if not best or best[0]<=rho(E)+1e-12: break
 rr,e,i=best; E.remove(e); E.append(V[i]); Eset.remove(e); Eset.add(V[i]); Eb=(Eb^(1<<idx[e]))|(1<<idx[i]); print('accept',rr); print('E',E)
print('final',len(E),rho(E))
