import numpy as np, math
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from arith_common import *
from q_lp_general import rhs_for
import a_nonneg_lp as al
exec(open("debug_a_nonneg2.py").read().split("res=linprog")[0])
for meth in ("highs-ds","highs-ipm","highs"):
    try:
        r=linprog(np.zeros(NV), A_ub=csr_matrix(CV), b_ub=np.full(len(CV),-M*M), A_eq=csr_matrix(Aeq), b_eq=beq, bounds=list(zip(np.full(NV,-2.0*M*M), np.full(NV,2.0*M*M))), method=meth)
        print(meth,r.status,r.message[:80])
    except Exception as e: print(meth,"err",e)
# try without bounds
r=linprog(np.zeros(NV), A_ub=csr_matrix(CV), b_ub=np.full(len(CV),-M*M), A_eq=csr_matrix(Aeq), b_eq=beq, method="highs")
print("nobounds",r.status,r.message[:80])
# maybe sparse conversion issue? dense
r=linprog(np.zeros(NV), A_ub=CV, b_ub=np.full(len(CV),-M*M), A_eq=Aeq, b_eq=beq, bounds=list(zip(np.full(NV,-2.0*M*M), np.full(NV,2.0*M*M))), method="highs")
print("dense",r.status,r.message[:80])