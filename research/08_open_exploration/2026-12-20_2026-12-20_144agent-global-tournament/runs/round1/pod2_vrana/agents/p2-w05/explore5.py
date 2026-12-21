import time, math, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
import cvxpy as cp
import gadget_tools as GT

def theta(A):
    nn=A.shape[0]
    X=cp.Variable((nn,nn), symmetric=True)
    ed=GT.edges(A)
    cons=[X>>0, cp.trace(X)==1]
    if ed:
        r=np.array([i for i,_ in ed]); c=np.array([j for _,j in ed])
        cons.append(X[r,c]==0)
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    p.solve(solver=cp.CLARABEL, verbose=False)
    return float(p.value)

def alpha(A):
    nn=A.shape[0]; rows=[]
    for i,j in GT.edges(A):
        r=np.zeros(nn); r[i]=1; r[j]=1; rows.append(r)
    if rows:
        cons=LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows)))
        res=milp(-np.ones(nn), integrality=np.ones(nn), bounds=Bounds(0,1), constraints=cons, options={'presolve':True})
    else: res=milp(-np.ones(nn), integrality=np.ones(nn), bounds=Bounds(0,1))
    return int(round(-res.fun))

C5=GT.cycle(5); C7=GT.cycle(7); Cb7=GT.complement(C7); P3=GT.path(3); P4=GT.path(4); K2=GT.clique(2); K3=GT.clique(3)
tests={
 'C5 join C5':GT.join(C5,C5),
 'Cb7 join Cb7':GT.join(Cb7,Cb7),
 'C5 join C7':GT.join(C5,C7),
 'C5 join Cb7':GT.join(C5,Cb7),
 'C7 join C7':GT.join(C7,C7),
 'C5 lex P3':GT.lex(C5,P3),
 'C5 lex P4':GT.lex(C5,P4),
 'C5 lex C5':GT.lex(C5,C5),
 'C7 lex Cb7':GT.lex(C7,Cb7),
 'Cb7 lex C7':GT.lex(Cb7,C7),
 'C5 join K3':GT.join(C5,K3),
 'P3 join P3':GT.join(P3,P3),
 'P4 join P3':GT.join(P4,P3),
}
for name,A in tests.items():
    t=time.time(); th=theta(A); dt=time.time()-t
    print(f"{name:16s} n={A.shape[0]:2d} alpha={alpha(A)} theta={th:.9f} ({dt:.1f}s)")
print('theta C5',theta(C5),'theta C7',theta(C7),'theta Cb7',theta(Cb7))
print('theta P3',theta(P3),'theta P4',theta(P4))
