import numpy as np, sys, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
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

def has_hom_milp(S,T,time_limit=30):
    ns,nt=S.shape[0],T.shape[0]
    nvar=ns*nt
    rows=[]; cols=[]; vals=[]; ub=[]; lb=[]
    r=0
    # assignment
    for v in range(ns):
        for c in range(nt):
            rows.append(r); cols.append(v*nt+c); vals.append(1.0)
        lb.append(1.0); ub.append(1.0); r+=1
    Tmask_neigh=[[d for d in range(nt) if T[c,d]] for c in range(nt)]
    for u in range(ns):
        for v in range(ns):
            if S[u,v]:
                for c in range(nt):
                    # x[v,c] - sum_{d in N(c)} x[u,d] <= 0
                    rows.append(r); cols.append(v*nt+c); vals.append(1.0)
                    for d in Tmask_neigh[c]:
                        rows.append(r); cols.append(u*nt+d); vals.append(-1.0)
                    lb.append(-np.inf); ub.append(0.0); r+=1
    A=lil_matrix((r,nvar))
    for a,b,c in zip(rows,cols,vals): A[a,b]=c
    cons=LinearConstraint(A.tocsr(), np.array(lb), np.array(ub))
    res=milp(c=np.zeros(nvar), integrality=np.ones(nvar), bounds=Bounds(np.zeros(nvar), np.ones(nvar)), constraints=cons, options={'time_limit':time_limit,'presolve':True})
    if res.status==0 and res.x is not None: return True,res.status
    return False,res.status

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); Cb7=complement(C7); C9=cycle(9); Pet=petersen()
    graphs={'C5':C5,'C7':C7,'Cb7':Cb7,'C9':C9,'Pet':Pet,'P6':path(6)}
    graphs['C5sq']=strong(C5,C5)
    graphs['C7sq']=strong(C7,C7)
    graphs['C7xCb7']=strong(C7,Cb7)
    names=list(graphs)
    for H in names:
        for G in names:
            if H==G: continue
            t0=time.time()
            res,status=has_hom_milp(complement(graphs[H]), complement(graphs[G]), time_limit=15)
            dt=time.time()-t0
            if res: print(f"{H:8s} <= {G:8s} : YES ({dt:.2f}s)", flush=True)
            elif status!=0: print(f"{H:8s} <= {G:8s} : status={status} ({dt:.2f}s)", flush=True)
