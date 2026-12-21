import numpy as np, math, json
from fractions import Fraction
from explore_vertices import cycle, complement, closed_walk_weight
from test_pair_closure import strong_product, mwis_weight

C7=cycle(7); P=strong_product(C7,C7)
w,c4,c5=closed_walk_weight(C7)
print('c4,c5 exact ints',c4,c5)
w0=float(w[0])
L=2*(w0-1); H=1-2*L
print('w',w0,'L',L,'H',H,'H+2L',H+2*L,'sum vs w',H+2.5*L)
b=np.array([H,L,L,L,L,L,H])
val,x=mwis_weight(P,np.kron(b,b))
print('val',val)
J=[int(round(i)) for i in range(len(x)) if x[i]>0.5]
print('J indices',J,'size',J.__len__())
# decode
pairs=[(idx//7, idx%7) for idx in J]
print('pairs (i,j)',pairs)
# check independence
for a in range(len(J)):
    for b_ in range(a+1,len(J)):
        u,v=pairs[a]; u2,v2=pairs[b_]
        adj = ((C7[u,u2] or u==u2) and (C7[v,v2] or v==v2))
        assert not adj, (pairs[a],pairs[b_])
print('independent: yes')
high={0,6}
cnt={'HH':0,'HL':0,'LH':0,'LL':0}
for i,j in pairs:
    a='H' if i in high else 'L'; bb='H' if j in high else 'L'
    cnt[a+bb]+=1
print('counts',cnt)
# weight exact expression in w
# H=5-4w, L=2w-2
# polynomial coefficients for H^2,HL,L^2
from fractions import Fraction
def poly_mul(p,q):
    out=[Fraction(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            out[i+j]+=a*b
    return out
def add(p,q):
    n=max(len(p),len(q)); out=[Fraction(0)]*n
    for i,a in enumerate(p): out[i]+=a
    for i,b in enumerate(q): out[i]+=b
    return out
def scale(p,c): return [c*x for x in p]
Hp=[Fraction(5),Fraction(-4)]  # 5-4w
Lp=[Fraction(-2),Fraction(2)]  # 2w-2
HH=poly_mul(Hp,Hp); HL=poly_mul(Hp,Lp); LL=poly_mul(Lp,Lp)
P=add(add(scale(HH,cnt['HH']),scale(HL,cnt['HL']+cnt['LH'])),scale(LL,cnt['LL']))
print('P(w) coeffs low->high',P)
print('P(w) numeric',sum(float(c)*w0**i for i,c in enumerate(P)))
# difference from 1
Q=list(P); Q[0]=Q[0]-1
print('Q(w)=P(w)-1 coeffs',Q,'numeric',sum(float(c)*w0**i for i,c in enumerate(Q)))
