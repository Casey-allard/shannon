import numpy as np, cvxpy as cp, time
import gadget_tools as GT
def theta(A):
    nn=A.shape[0]; X=cp.Variable((nn,nn), symmetric=True); ed=GT.edges(A)
    cons=[X>>0, cp.trace(X)==1]
    if ed:
        r=np.array([i for i,_ in ed]); c=np.array([j for _,j in ed]); cons.append(X[r,c]==0)
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons); p.solve(solver=cp.CLARABEL, verbose=False); return float(p.value)
C4=GT.cycle(4); P4=GT.path(4); C5=GT.cycle(5); Kb2=GT.empty(2); K2=GT.clique(2)
tests={'C4':C4,'C4 cone':GT.cone(C4),'P4':P4,'P4 cone':GT.cone(P4),
 'Kb2 join C5':GT.join(Kb2,C5),'Kb2 join K2':GT.join(Kb2,K2),
 'C4 join Kbar_2':GT.join(C4,Kb2),'Kbar2 join Kbar2 join Kbar2':GT.join(GT.join(Kb2,Kb2),Kb2),
 'K2 join Kbar_2':GT.join(K2,Kb2),'K2 join Kbar_3':GT.join(K2,GT.empty(3)),
 'C4 join K2':GT.join(C4,K2),'C4 join C4':GT.join(C4,C4)}
for name,A in tests.items():
    print(name,'n',A.shape[0],'theta',theta(A))
