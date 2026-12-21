import numpy as np, cvxpy as cp, math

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

def F_theta(A,P):
    n=A.shape[0]
    P=np.asarray(P,float); P=P/P.sum()
    X=cp.Variable((n+1,n+1),symmetric=True)
    a=cp.Variable(n)
    cons=[X>>0, X[0,0]==1, X[0,1:]==a, cp.diag(X)[1:]==a]
    for i in range(n):
        for j in range(i+1,n):
            if not A[i,j]: cons.append(X[i+1,j+1]==0)
    # minimize -sum P log a  subject a in body
    prob=cp.Problem(cp.Minimize(-cp.sum(cp.multiply(P,cp.log(a)))), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ('optimal','optimal_inaccurate'):
        prob.solve(solver=cp.SCS, verbose=False, eps=1e-9, max_iters=200000)
    return float(prob.value), prob.status

C5=cycle(5); C7=cycle(7); Cb7=complement(C7); P6=path(6); Pb6=complement(P6)
for name,A in [('C5',C5),('C7',C7),('Cbar7',Cb7),('P6',P6),('Pbar6',Pb6)]:
    n=A.shape[0]
    v,st=F_theta(A,np.ones(n)/n)
    print(name,'F(u)=',v,'2^=',2**v,'status',st)

# P6 border uniform on 6-subset of C7:
P=np.array([1/7.]*6+[0.])
# support localization: F(C7,P)=F(P6,u6)
v,st=F_theta(C7,P); print('C7 P6-border F=',v,2**v,st)
v,st=F_theta(Cb7,P); print('Cbar7 P6-border F=',v,2**v,st)
# P3 check on Kbar2:
K2=np.array([[False,True],[True,False]])
u2=np.array([.5,.5])
v,st=F_theta(np.zeros((2,2),dtype=bool),u2); print('F(Kbar2,u2)=',v,'status',st)
# P4 check: co-order Cbar7 <= C5 <= C7 values
print('theta values in bits:', math.log2(math.sqrt(5)), math.log2(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))))
