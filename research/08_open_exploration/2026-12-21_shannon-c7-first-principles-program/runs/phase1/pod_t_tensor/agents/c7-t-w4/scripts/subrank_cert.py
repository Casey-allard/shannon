"""Exact plain-subrank and asymptotic-subrank certificates for the sparse
P3 escape tensor T_Q4 (and its embeddings in the three 77-support families)."""
import sys; sys.dont_write_bytecode=True
import os,json
from fractions import Fraction as F
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from lib77 import P, FAMILIES, support, ranks3
OUT=os.path.join(HERE,'..','outputs')
PHASE0_Q4=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','phase0','pod_t_tensor','agents','c7-t-w4','outputs','tensor_p3_rank4_Q4.json'))
with open(PHASE0_Q4) as fh: D=json.load(fh)
T={tuple(t):F(v) for t,v in D['nonzero_entries']}
def apply_maps(T,A,B,C,k=4):
    R=[[[F(0)]*k for _ in range(k)] for _ in range(k)]
    for (a,b,c),v in T.items():
        if not v: continue
        for i in range(k):
            ai=F(A[i][a]);
            if not ai: continue
            for j in range(k):
                bj=F(B[j][b]);
                if not bj: continue
                for l in range(k):
                    cl=F(C[l][c]);
                    if cl: R[i][j][l]+=ai*bj*cl*v
    return R
A=np.zeros((4,7));B=np.zeros((4,7));C=np.zeros((4,7))
for i,v in enumerate([0,2,4,6]):
    A[i,v]=1;B[i,v]=1;C[i,v]=1
R=apply_maps(T,A,B,C)
diag=[str(R[i][i][i]) for i in range(4)]
off=[(i,j,k,str(R[i][j][k])) for i in range(4) for j in range(4) for k in range(4) if not(i==j==k) and R[i][j][k]!=0]
ok=all(R[i][i][i]!=0 for i in range(4)) and not off
ranks=ranks3(T)
out={"tensor":"T_Q4 = sum_a e_a(x)e_a(x)f_a from rank-4 cyclic-tridiagonal F",
     "nonzero_entries":len(T),"offdiag_entries":sum(1 for t in T if not(t[0]==t[1]==t[2])),
     "A":A.astype(int).tolist(),"B":B.astype(int).tolist(),"C":C.astype(int).tolist(),
     "restriction_diag":[str(x) for x in diag],"restriction_offdiag_nonzero":off,
     "plain_subrank_ge_4":bool(ok),
     "exact_flattening_ranks":{"(0,)":ranks[(0,)]['Q'],"(1,)":ranks[(1,)]['Q'],"(2,)":ranks[(2,)]['Q']},
     "asymptotic_subrank_eq_4":bool(ok and ranks[(2,)]['Q']==4),
     "reason":"cut (modes12)|3 flattening rank is 4, and restriction <4> <= T gives Q>=4; Q<=Q~<=cut rank=4.",
     "note":"Q and Q~ are invariant under mode permutations, so the same value holds for the embeddings in F357,F367,F567."}
with open(os.path.join(OUT,'subrank_certificate_Q4.json'),'w') as fh: json.dump(out,fh,indent=1)
print(json.dumps(out,indent=1)[:1800])
