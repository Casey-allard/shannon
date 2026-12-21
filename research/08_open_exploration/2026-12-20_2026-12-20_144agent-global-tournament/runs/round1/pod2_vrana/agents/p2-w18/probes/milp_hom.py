import numpy as np, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
from probe_hom import cycle, comp, petersen
from probe_prod import strong

def milp_hom(A,B,tlim=60):
    n,m=A.shape[0],B.shape[0]
    N=n*m
    rows=[]; cols=[]; data=[]; lb=[]; ub=[]; r=0
    def add(entries,lo,hi):
        nonlocal r
        for c,v in entries:
            rows.append(r); cols.append(c); data.append(v)
        lb.append(lo); ub.append(hi); r+=1
    for v in range(n):
        add([(v*m+c,1.0) for c in range(m)],1.0,1.0)
    edges=[(u,v) for u in range(n) for v in range(u+1,n) if A[u,v]]
    forb=[[d for d in range(m) if not B[c,d]] for c in range(m)]
    for (u,v) in edges:
        for c in range(m):
            for d in forb[c]:
                add([(u*m+c,1.0),(v*m+d,1.0)],-np.inf,1.0)
    A_mat=csr_matrix((data,(rows,cols)),shape=(r,N))
    res=milp(c=np.zeros(N),integrality=np.ones(N),bounds=Bounds(0,1),
             constraints=LinearConstraint(A_mat,np.array(lb),np.array(ub)),
             options={'time_limit':tlim,'disp':False})
    return res.status,res.message

if __name__=='__main__':
    C5=cycle(5);C7=cycle(7);C9=cycle(9);Pet=petersen()
    G={'K2':np.array([[False,True],[True,False]]),'P6':None,'C9':C9,'Pet':Pet,'C5':C5}
    T={'C9bar':comp(C9)}
    for a,b,tn in [('C9','Pet','C9bar'),('C9','C9','C9bar')]:
        S=strong(G[a],G[b])
        t=time.time(); st,msg=milp_hom(S,T[tn],tlim=45)
        print(a,b,'->',tn,'status',st,msg,'time',round(time.time()-t,2),flush=True)
