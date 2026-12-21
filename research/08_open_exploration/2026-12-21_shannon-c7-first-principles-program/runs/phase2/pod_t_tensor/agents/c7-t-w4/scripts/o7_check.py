"""Check lead Phase-2 coordinate-blocking O7 escape candidate (P3, 77 F357):
ranks, P3/77 fitting and monomial-escape flags, verify lead exact block certificate."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools
from fractions import Fraction as F
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from lib_p2 import *
OUT=os.path.join(HERE,'..','outputs')
O7=[(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)]
T=build_tensor({t:1 for t in O7})
# fitting for P3 center0 and all 77 families
def fits_family(T,fam):
    supp=set(support77(fam)); bad=[t for t,v in T.items() if v!=0 and t not in supp]
    return not bad and all(T[(v,v,v)]!=0 for v in range(P))
p3sup=set(p3_support())
fits_p3=all(T[(v,v,v)]!=0 for v in range(P)) and not [t for t,v in T.items() if v!=0 and t not in p3sup]
r=ranks3_exact(T)
coord=coordinate_cert(T)
O=[t for t,v in T.items() if v!=0 and not(t[0]==t[1]==t[2])]
_p3off,_p3he,_=load_hyperedges('p3'); _77off,_77he,_=load_hyperedges('77')
Os=set(O)
esc_p3=not any(set(e)<=Os for e in _p3he); esc_77=not any(set(e)<=Os for e in _77he)
# verify lead certificate maps
cert=json.load(open(os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-pod-t','outputs','block_ansatz_O7_cert.json')))
A=cert['A']; B=cert['B']; C=[[F(x) for x in row] for row in cert['C']]
R=[[[F(0)]*4 for _ in range(4)] for _ in range(4)]
for (a,b,c),v in T.items():
    for i in range(4):
        if A[i][a]==0: continue
        for j in range(4):
            if B[j][b]==0: continue
            for k in range(4):
                if C[k][c]==0: continue
                R[i][j][k]+=A[i][a]*B[j][b]*C[k][c]*v
diag=[R[i][i][i] for i in range(4)]
off=[R[i][j][k] for i in range(4) for j in range(4) for k in range(4) if not(i==j==k) and R[i][j][k]!=0]
out={"O7":[list(t) for t in O7],"nnz":sum(1 for v in T.values() if v!=0),"ranks_Q":r,
     "fits_P3":bool(fits_p3),"fits_F357":fits_family(T,'F357'),"fits_F367":fits_family(T,'F367'),"fits_F567":fits_family(T,'F567'),
     "coordinate_cert_Ws":coord,"num_coordinate_cert_Ws":len(coord),
     "escapes_P3_monomial":bool(esc_p3),"escapes_77_monomial":bool(esc_77),
     "lead_block_cert_verified":all(x!=0 for x in diag) and not off,
     "lead_cert_diag":[str(x) for x in diag],"lead_cert_offdiag_nonzero":len(off)}
with open(os.path.join(OUT,'o7_check.json'),'w') as fh: json.dump(out,fh,indent=1)
print('O7 ranks',r,'coord',coord,'fits',fits_p3,out['fits_F357'],out['fits_F367'],out['fits_F567'],'leadcert',out['lead_block_cert_verified'],flush=True)
