import gzip, pickle, sys
from fractions import Fraction as F
BASE='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/'
b=pickle.load(gzip.open(BASE+'W2-CH02_exact_certificate.pkl.gz','rb'))
mults=b['block_sizes']; x=b['x_blocks']; sl=b['slacks']; num=b['a_num']; den=b['a_den']
R=b['map_rows'].astype(int); C=b['map_cols'].astype(int); K=b['map_K'].astype(int)
sqrows=[int(t) for t in b['sqrows']]; sqset=set(sqrows)
flat=[]
for bl in x: flat+=bl
rowsum=[F(0)]*len(num)
for r,c,k in zip(R,C,K): rowsum[int(r)]+=int(k)*flat[int(c)]
bad=0
for r in range(len(num)):
    if int(r) not in sqset and rowsum[r]!=F(8,49)*F(int(num[r]),int(den[r])): bad+=1
print('nonsq exact failures',bad)
bad=0
for j,r in enumerate(sqrows):
    if rowsum[r]+F(8,49)*sl[j]!=F(8,49)*F(int(num[r]),int(den[r])): bad+=1
    if sl[j]<=0: bad+=1
print('sq exact failures / nonpositive',bad,'min slack float',float(min(sl)))
if len(sys.argv)>1 and sys.argv[1]=='psd':
    from math import lcm
    for bi,m in enumerate(mults):
        vals=x[bi]; den2=1
        for v in vals: den2=lcm(den2,v.denominator)
        A=[[0]*m for _ in range(m)]; idx=0
        for i in range(m):
            for j in range(i,m):
                v=int(vals[idx]*den2); idx+=1; A[i][j]=v; A[j][i]=v
        prev=1; ok=True
        for k in range(m):
            piv=A[k][k]
            if piv<=0: ok=False; break
            if k==m-1: break
            Ak=A[k]
            for i in range(k+1,m):
                Ai=A[i]; aik=Ai[k]
                for j in range(i,m):
                    v=(piv*Ai[j]-aik*Ak[j])//prev; Ai[j]=v; A[j][i]=v
            prev=piv
        print('block',bi,'m',m,'Bareiss PD',ok,flush=True)
