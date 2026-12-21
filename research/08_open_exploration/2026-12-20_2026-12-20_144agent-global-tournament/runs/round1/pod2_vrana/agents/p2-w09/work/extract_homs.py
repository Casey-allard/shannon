import numpy as np, json, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool), B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M
def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A
def hom_map(S,T,time_limit=120):
    ns,nt=S.shape[0],T.shape[0]
    nvar=ns*nt
    rows=[]; cols=[]; vals=[]; lb=[]; ub=[]; r=0
    for v in range(ns):
        for c in range(nt): rows.append(r); cols.append(v*nt+c); vals.append(1.0)
        lb.append(1.0); ub.append(1.0); r+=1
    neigh=[[d for d in range(nt) if T[c,d]] for c in range(nt)]
    for u in range(ns):
        for v in range(ns):
            if S[u,v]:
                for c in range(nt):
                    rows.append(r); cols.append(v*nt+c); vals.append(1.0)
                    for d in neigh[c]: rows.append(r); cols.append(u*nt+d); vals.append(-1.0)
                    lb.append(-np.inf); ub.append(0.0); r+=1
    A=lil_matrix((r,nvar))
    for a,b,c in zip(rows,cols,vals): A[a,b]=c
    res=milp(c=np.zeros(nvar), integrality=np.ones(nvar), bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
             constraints=LinearConstraint(A.tocsr(), np.array(lb), np.array(ub)),
             options={'time_limit':time_limit,'presolve':True})
    if res.status!=0 or res.x is None: return None
    x=res.x.reshape(ns,nt)
    mp=[int(np.argmax(x[v])) for v in range(ns)]
    # verify
    for u in range(ns):
        for v in range(ns):
            if S[u,v] and not T[mp[u],mp[v]]: return None
    return mp

C5=cycle(5); C7=cycle(7); Cb7=complement(C7); C5sq=strong(C5,C5); Pet=petersen()
G={'C5':C5,'C7':C7,'Cb7':Cb7,'P6':np.zeros((6,6),dtype=bool)}
for i in range(5): G['P6'][i,i+1]=G['P6'][i+1,i]=True
G['C5sq']=C5sq; G['Pet']=Pet
pairs=[('C5','P6'),('Cb7','P6'),('C7','C5sq'),('Pet','C5sq'),('C5','C7'),('C7','C9'),('C9','C5sq')]
C9=cycle(9); G['C9']=C9
out={}
for H,Gn in pairs:
    t0=time.time()
    mp=hom_map(complement(G[H]), complement(G[Gn]), time_limit=120)
    out[f"{H}<={Gn}"]=mp
    print(f"{H}<={Gn}: {mp} ({time.time()-t0:.2f}s)", flush=True)
json.dump(out,open('work/hom_maps.json','w'),indent=1)
