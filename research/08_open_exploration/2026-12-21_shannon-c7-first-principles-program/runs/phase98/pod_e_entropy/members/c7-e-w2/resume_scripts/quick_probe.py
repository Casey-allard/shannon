import sys,time
import numpy as np
HERE=__import__('pathlib').Path(__file__).resolve().parent
P97=HERE.parents[4]/"phase97"/"pod_e_entropy"/"members"/"c7-e-w1"/"scripts"
sys.path.insert(0,str(P97))
import lib96 as L
M=L.M; L94=L.L
U=L.U
t0=time.time()
for n in (3,6,9,12,15,18,21):
    K=L.M.FACTOR_KERNELS[n]
    f=M.build_factor_D("n%d"%n)
    D=f['D']; wt=f['wt']
    Btab=L.build_B("n%d"%n)
    print(n,"D",D.shape,"rank_rows",Btab['d_eff'],"piv",Btab['piv'][:5],"... len",len(Btab['piv']),flush=True)
print("done dims",time.time()-t0)
# q21 for coset 0 and t*
E=L94.N21CosetEngine()
t=L.TSTAR['n21']; code=int(L94.encode_mod7(t[None,:])[0])
for nm in (0,code):
    rows,wts=E.coset(nm)
    w=U**wts.astype(np.float64); Z=w.sum()
    q=np.array([w[rows[:,k]!=0].sum()/Z for k in range(21)])
    print("n21 coset",nm,"size",len(rows),"q10",q[10],"q13",q[13],"maxq",q.max(),"argmax",q.argmax(),flush=True)
