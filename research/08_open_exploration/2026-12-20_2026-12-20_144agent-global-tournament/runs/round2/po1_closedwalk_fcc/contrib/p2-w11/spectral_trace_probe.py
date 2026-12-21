#!/usr/bin/env python3
import json, math
from fractions import Fraction
import numpy as np

def cycle_adj(n):
    A=np.zeros((n,n),dtype=np.int64)
    for i in range(n):
        A[i,(i+1)%n]=1; A[i,(i-1)%n]=1
    return A
def complement(A):
    n=A.shape[0]; C=(1-A).astype(np.int64); np.fill_diagonal(C,0); return C
def path_adj(n):
    A=np.zeros((n,n),dtype=np.int64)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=1
    return A
def petersen():
    A=np.zeros((10,10),dtype=np.int64)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=1
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=1
        A[i,5+i]=A[5+i,i]=1
    return A
def trace_data(A):
    n=A.shape[0]; N=A+np.eye(n,dtype=np.int64)
    N2=N@N; N4=N2@N2; N5=N4@N
    diag4=np.diag(N4); diag5=np.diag(N5)
    tr4=int(np.trace(N4)); tr5=int(np.trace(N5))
    return n, [int(x) for x in diag4],[int(x) for x in diag5],tr4,tr5, np.linalg.eigvalsh(N.astype(float))

graphs={}
for n in range(3,11): graphs[f'C{n}']=cycle_adj(n)
graphs['Cbar7']=complement(cycle_adj(7))
graphs['Cbar5']=complement(cycle_adj(5))
graphs['P3']=path_adj(3); graphs['P6']=path_adj(6); graphs['Pet']=petersen()
graphs['K3']=np.ones((3,3),dtype=np.int64)-np.eye(3,dtype=np.int64)
graphs['K4']=np.ones((4,4),dtype=np.int64)-np.eye(4,dtype=np.int64)
out={}
for name,A in graphs.items():
    n,d4,d5,tr4,tr5,eigs=trace_data(A)
    reg = bool(np.all(A.sum(axis=1)==A.sum(axis=1)[0]))
    rec={'n':n,'regular':reg,'diag_N4':d4,'diag_N5':d5,'trace_N4':tr4,'trace_N5':tr5,
         'N_eigenvalues':[float(x) for x in eigs]}
    if reg and len(set(d4))==1:
        c4=Fraction(tr4,n); c5=Fraction(tr5,n)
        # w = c4^3 * c5^{-223/100}; compare w>1 via c4^3 > c5^{223/100} i.e. c4^300 > c5^223
        lhs=c4.numerator**3 * c5.denominator**3
        # c4^3 vs c5^{223/100}: compare (c4^3)^100 vs c5^223
        c4cubed=c4**3
        cmpv=(c4cubed.numerator**100)*(c5.denominator**223) - (c5.numerator**223)*(c4cubed.denominator**100)
        rec['c4_fraction']=str(c4); rec['c5_fraction']=str(c5)
        rec['w_gt_1_exact']=bool(cmpv>0)
        rec['w_float']=float(c4)**3 / float(c5)**2.23
        if c5>0:
            rec['w_exact_expression']=f'({c4})^3 * ({c5})^(-223/100)'
    out[name]=rec
# closure scan summary from previous run
closure_scan={
 'C5_x_C5':0.959955778692,
 'C5_x_C7':0.979773330262,
 'C5_x_Cbar7':0.950081301661,
 'C7_x_C7':1.018240169987,
 'C7_x_Cbar7':0.969695002218,
}
output={'trace_data':out,'pair_weighted_independence_scan':closure_scan}
print(json.dumps(output,indent=2,sort_keys=True))
