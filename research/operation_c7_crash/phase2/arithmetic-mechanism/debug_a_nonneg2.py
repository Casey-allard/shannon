import numpy as np, math
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from arith_common import *
from q_lp_general import rhs_for
import a_nonneg_lp as al

def sig2(a,b,c): return (a-c,-c,b-c)
def sig4(a,b,c): return (a-b,c-b,-b)

n=1; M=3
reps,Ds,rows,rhs=build_system(n)
NR=len(reps); NV=9*NR
beq=rhs_for(n,len(Ds),M)
Aeq=np.vstack([np.array(rows[:3*len(Ds)],dtype=float)])
Asum=np.zeros((3,NV))
for i in range(NR):
    for r in range(3):
        for c in range(3): Asum[c,9*i+3*r+c]=1.0
Aeq=np.vstack([Aeq,Asum])
sym=[]
for i in range(NR):
    base=9*i; a,b,c=base,base+1,base+2
    for tgt,fun in (([base+3,base+4,base+5],sig2),([base+6,base+7,base+8],sig4)):
        for outk in range(3):
            row=np.zeros(NV); row[tgt[outk]]=1.0
            row[a]-=fun(1,0,0)[outk]; row[b]-=fun(0,1,0)[outk]; row[c]-=fun(0,0,1)[outk]
            sym.append(row)
Aeq=np.vstack([Aeq,np.array(sym)])
beq=np.concatenate([beq,np.zeros(len(sym))])
CV=al.cos_coeff_all(n,reps)
C=[0,2,4]
def cnt(xi):
    cc=[0]*7
    for x in C: cc[(xi*x)%7]+=1
    return cc
def eb(c):
    w0=sum(c[a]*c[a] for a in range(7)); w1=sum(c[a]*c[(a+1)%7] for a in range(7)); w2=sum(c[a]*c[(a+2)%7] for a in range(7)); w3=sum(c[a]*c[(a+3)%7] for a in range(7))
    return (2*(w0-w3),2*(w1-w3),2*(w2-w3))
X=np.zeros(9); b1=eb(cnt(1)); X[0:3]=b1; X[3:6]=sig2(*b1); X[6:9]=sig4(*b1)
print("Aeq shape",Aeq.shape,"beq",beq.shape)
print("Aeq@X - beq", np.round(Aeq@X-beq,6))
print("min CV@X+M^2", (CV@X+M*M).min())
print("max abs X", np.abs(X).max(), "bound", 2*M*M)
res=linprog(np.zeros(NV), A_ub=csr_matrix(CV), b_ub=np.full(len(CV),-M*M), A_eq=csr_matrix(Aeq), b_eq=beq, bounds=list(zip(np.full(NV,-2.0*M*M), np.full(NV,2.0*M*M))), method="highs")
print("with a:",res.status,res.message)
res2=linprog(np.zeros(NV), A_eq=csr_matrix(Aeq), b_eq=beq, bounds=list(zip(np.full(NV,-2.0*M*M), np.full(NV,2.0*M*M))), method="highs")
print("no a:",res2.status,res2.message)