#!/usr/bin/env python3
"""Phase 40 (c7-e-w3): systematic G=[I7|C14] theory; bad-vector universe size/coverage; R2 structural explanation."""
import itertools,json,math
from pathlib import Path
from collections import Counter
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; CAMPAIGN=HERE.parents[5]
path=CAMPAIGN/"runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json"
with open(path) as f: data=json.load(f)
G=np.array(data["G"],dtype=np.int64)
print("G shape",G.shape,"keys",list(data.keys()))
C=G[:,7:]; print("C shape",C.shape,"nonzero C",int(np.count_nonzero(C)),"/98")
# bad systematic vectors: entries in D={0,1,2,5,6} (0,+-1,+-2), nonzero
vals=[0,1,2,5,6]; B=np.array(list(itertools.product(vals,repeat=7)),dtype=np.int64); B=B[np.any(B!=0,axis=1)]
print("bad universe",len(B),"5^7-1",5**7-1,"total",7**7-1,"systematic auto-covered",7**7-1-len(B))
# coverage of bad vectors by 14 columns of C
cov=np.zeros(len(B),dtype=np.int16)
for j in range(14):
    col=C[:,j]; out=(B@col)%7; hit=(out==3)|(out==4); cov+=hit.astype(np.int16)
print("uncovered bad",int(np.sum(cov==0)),"min/max cover count",int(cov.min()),int(cov.max()),"mean",float(cov.mean()),"hist",dict(sorted(Counter(cov.tolist()).items())))
# per-column coverage counts
colcov=[]
for j in range(14):
    out=(B@C[:,j])%7; colcov.append(int(np.sum((out==3)|(out==4))))
print("per-column bad coverage",colcov)
# rank
def rank7(A):
    A=[list(map(int,row)) for row in A]; rows,cols=len(A),len(A[0]); r=0
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if A[i][c]%7:p=i;break
        if p is None:continue
        A[r],A[p]=A[p],A[r]; inv=pow(A[r][c]%7,-1,7); A[r]=[(x*inv)%7 for x in A[r]]
        for i in range(rows):
            if i!=r and A[i][c]%7:
                fac=A[i][c]%7; A[i]=[(A[i][j]-fac*A[r][j])%7 for j in range(cols)]
        r+=1
    return r
r=rank7(G); print("rank",r)
# row/col sparsity
print("row nonzero counts",[int(np.count_nonzero(row)) for row in G])
print("col nonzero counts C",[int(np.count_nonzero(C[:,j])) for j in range(14)])
out=dict(G=G.tolist(),G_shape=list(G.shape),rank=r,systematic=bool(np.array_equal(G[:,:7],np.eye(7,dtype=int))),C_nonzero=int(np.count_nonzero(C)),C_free_entries=98,
         bad_universe_size=len(B),bad_formula=5**7-1,systematic_auto_covered=7**7-1-len(B),total_vectors=7**7-1,
         uncovered_bad=int(np.sum(cov==0)),coverage_count_min=int(cov.min()),coverage_count_max=int(cov.max()),coverage_count_mean=float(cov.mean()),coverage_count_hist=dict(sorted(Counter(cov.tolist()).items())),
         per_column_bad_coverage=colcov,row_nonzero=[int(np.count_nonzero(row)) for row in G],col_nonzero_C=[int(np.count_nonzero(C[:,j])) for j in range(14)],
         reported=dict(D=9533,Ea=8.334282936,Cfull=.018688330383,target=4.907747567,R2=1.082317860029,Rphi=1.594580738673,RJ=.786685063193,Rfull=-.927891573025,HminusL=2.058242447593),
         theory=dict(systematic="Any 7D K with first7 coordinate columns invertible can be put in unique systematic form G=[I7|C14] by GL(7,7) row operations (no K change). For v=(x) in F7^7, codeword vG=(v, vC); v itself hits{3,4} unless all7 coords lie in D={0,+-1,+-2} (5^7-1=78124 bad vectors). Thus hitting is exactly: all78124 bad v are covered by at least one of14 C-columns l_j(v)=v·col_j(C) in{3,4}. This is the reduced bad-vector universe. Hitting after edits only needs test these78124 vectors; after arbitrary column permutations choose any7 pivot columns forming I7 and update bad universe.",
                     coverage="Each C column is a linear functional with uniform value on random v; over bad universe average coverage2/7 of78124≈22320. 14 columns average hit multiplicity4.0; observed distribution here: see hist; min coverage count1 means some bad vectors are covered by only one column—edits to that column/C entries can break hitting; zero uncovered verifies G hits.",
                     general_high="PodV G is RREF pivot0..6 with dense-ish C (nonzero count/98), no shared line row/block factorization; common intersections with other crystals generic rank7; coset quotient trivial; D=9533 near random expectation3^21/7^7≈12700 (slightly lower), vs39 n9best / direct small products ~3993-4561. Large D means less concentrated offset weights; E[a]=8.334,target=4.908 while R_J=.7867 positive (no negative-Jensen cancellation), R2=1.0823,Rphi1.5946. Direct/shear low-R2 crystals have block/line rows producing deterministic late conditionals/deterministic tails and small D; shears altered D/tails to near-cancel target. Generic dense systematic C has high conditional entropy/collisions, so R2/Rphi high; merely local C14 edits may not create block/shear structure. Lowering mechanism: restore algebraic coupling/line blocks or find C with D small/tails; no obstruction proof; local search w1/w2/w4.",
                     MITM="n21 Kper dim14; D=Kper cap{0,+-1}^21; MITM split10+11 (59049+177147 offsets), syndromes Kd in F7^7 sum0; D9533. Exact evaluator phase36/39 trie21.py. No new evaluation in this theory member."))
with open(OUT/"01_systematic_theory.json","w") as f:json.dump(out,f,indent=1)
