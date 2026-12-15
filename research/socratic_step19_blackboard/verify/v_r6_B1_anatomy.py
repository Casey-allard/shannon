import itertools, numpy as np
from fractions import Fraction
# G27 = complement of Schlafli: build Schlafli as 27 lines on cubic surface via combinatorics:
# lines: a_i, b_j (i,j in 0..5), c_ij (i<j). Two lines MEET (intersect) per standard rules; G27 = srg(27,10,1,5) = intersection graph.
L=[('a',i) for i in range(6)]+[('b',i) for i in range(6)]+[('c',p) for p in itertools.combinations(range(6),2)]
def meet(x,y):
    (t1,u),(t2,v)=x,y
    if x==y: return False
    if t1==t2=='a' or t1==t2=='b': return False
    if {t1,t2}=={'a','b'}: return u!=v
    if t1=='c' and t2=='c': return len(set(u)&set(v))==0
    c,o = (u,y) if t1=='c' else (v,x)
    return o[1] in c
n=27; A=np.array([[1 if meet(L[i],L[j]) else 0 for j in range(n)] for i in range(n)])
deg=A.sum(1); print("degrees",set(deg))
lam=[ (A[i]&A[j]).sum() for i in range(n) for j in range(n) if i<j and A[i,j]]; mu=[(A[i]&A[j]).sum() for i in range(n) for j in range(n) if i<j and not A[i,j]]
print("srg lambda,mu", set(lam), set(mu))
ev=np.linalg.eigvalsh(A); print("eigs", np.round(sorted(set(np.round(ev,6))),6))
M=A-np.eye(n); w=np.linalg.eigvalsh(M); print("rank(A-I)",np.sum(abs(w)>1e-9)," inertia +",np.sum(w>1e-9)," -",np.sum(w<-1e-9))
# fitting for G: zero on non-edges of G, nonzero diag -> alpha(G)<=7
# E_s projector (s=-5)
vals,vecs=np.linalg.eigh(A); V=vecs[:,np.isclose(vals,-5)]; Es=V@V.T
print("E_s diag/edge/nonedge", round(Es[0,0],6), {round(Es[i,j],6) for i in range(n) for j in range(n) if A[i,j]}, {round(Es[i,j],6) for i in range(n) for j in range(n) if i!=j and not A[i,j]})
Mm=Es-np.ones((n,n))/18; print("E_s - J/18 == -(A-I)/6 :", np.allclose(Mm,-(A-np.eye(n))/6))
# criterion table: 1+g vs theta = v(-s)/(k-s)
def srg(v,k,l,m):
    D=(l-m)**2+4*(k-m); r=((l-m)+D**0.5)/2; s=((l-m)-D**0.5)/2
    g=round(((v-1)-(2*k+(v-1)*(l-m))/(r-s))/2) # mult of s
    f=v-1-g
    return 1+g, v*(-s)/(k-s), 1+f
for name,p in [("G27",(27,10,1,5)),("HigmanSims",(100,22,0,6)),("McLaughlin",(275,112,30,56)),("Petersen",(10,3,0,1)),("Clebsch",(16,5,0,2)),("HoffSing",(50,7,0,1))]:
    print(name, "1+g=%d theta=%.4f 1+f=%d"%srg(*p))
# C7 circulant fitting rank >= 5
th=[2*np.cos(2*np.pi*j/7) for j in range(7)]
best=min(np.sum(np.abs(np.array([1+b*t for t in th]))>1e-9) for b in [-1/t for t in th if abs(t)>1e-9])
print("min rank circulant fitting C7 (aI+bA):",best)
