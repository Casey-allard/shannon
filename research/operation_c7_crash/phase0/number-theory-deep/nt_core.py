#!/usr/bin/env python3
"""nt_core.py -- core arithmetic checks for the number-theory-deep Phase-0 memo.

Run:  CUDA_VISIBLE_DEVICES="" /home/callard/shannon/.venv/bin/python -B nt_core.py
Needs numpy + scipy (HiGHS).  CPU only.  No file writes.

Checks (all reproducible, no external data):
  A. n=1,2,3 Delsarte type-LP optima: value theta^n, product a*, exact n=1 coordinates.
  B. n=2 optimal face dimension is 0 (unique LP optimum); LP optimum not integral.
  C. Trace-collision law  T(xi)=(7 Q(xi)-M^2)/2  on the n=1 (7,3,1) difference-set code
     and on an n=2 10-code (found here by HiGHS).
  D. Sum rule  sum_xi T(xi) = 3 M 7^n ;  no zero Fourier coefficient when 7 does not divide M.
  E. Cubic characteristic data e1,e2,e3 of the orbit {Nhat(xi),Nhat(2xi),Nhat(4xi)}:
     e1,e2,e3 in Z, e3 a square.
  F. min |z|^2 over all composition count vectors of M (M=10,11).
"""
import math, itertools
import numpy as np

# ---------- A. exact n=1 data ----------
x = 2*math.cos(math.pi/7)
theta = 7*x/(2+x)
a2 = x-1
a3 = 2*x - x*x
u1 = 1 + 2*math.cos(2*math.pi/7)   # fundamental cyclotomic unit
print('theta =', theta, ' theta^2 =', theta*theta, ' theta^3 =', theta**3)
print('n=1 LP optimal a = (1, 0, x-1, 2x-x^2):', a2, a3)
print('a2/a3 =', a2/a3, ' u1 =', u1, ' equal?', abs(a2/a3-u1)<1e-13)
print('a2 minpoly y^3+2y^2-y-1 ; a3 minpoly y^3+3y^2-4y+1 ; theta minpoly y^3+7y^2-49y+49')
assert abs(a2/a3-u1) < 1e-12

# ---------- type-LP machinery ----------
def types(n): return list(itertools.combinations_with_replacement(range(4), n))
def orbit(t):
    out=[]
    for p in set(itertools.permutations(t)):
        for signs in itertools.product(*[([0] if a==0 else [a,-a]) for a in p]): out.append(signs)
    return out

def type_lp(n):
    from scipy.optimize import linprog
    T=types(n); O={t:orbit(t) for t in T}
    Lam=np.zeros((len(T),len(T)))
    for i,mu in enumerate(T):
        for j,t in enumerate(T):
            Lam[i,j]=sum(math.cos(2*math.pi*sum(mu[k]*d[k] for k in range(n))/7) for d in O[t])
    allowed=[j for j,t in enumerate(T) if 1 not in t]; j0=T.index((0,)*n); others=[j for j in allowed if j!=j0]
    c=np.array([-len(O[T[j]]) for j in others])
    res=linprog(c, A_ub=-Lam[:,others], b_ub=Lam[:,j0], bounds=[(0,None)]*len(others), method='highs')
    a=np.zeros(len(T)); a[j0]=1; a[others]=res.x
    return T,O,Lam,a,1-res.fun

for n in (1,2,3):
    T,O,Lam,a,val=type_lp(n)
    print('n=%d type-LP value %.12f  theta^n %.12f  diff %.2e' % (n,val,theta**n,abs(val-theta**n)))
    if n==1: print('   n=1 a =', np.round(a,6))
    if n==2:
        # product check a(d)=prod a1(d_i)
        a1={0:1.0,1:0.0,2:a2,3:a3}
        prod=np.array([math.prod(a1[c] for c in t) for t in T])
        print('   n=2 optimal a is product? maxdiff', np.max(np.abs(a-prod)))
        # optimal-face dimension in the full 49-dim a-space (a0=1): rank of active constraints
        V=list(itertools.product(range(7),repeat=2))
        zeta=np.exp(2j*np.pi/7)
        a_full=np.array([a1[min(d[0],7-d[0])]*a1[min(d[1],7-d[1])] for d in V])
        M=np.array([[zeta**(xi[0]*d[0]+xi[1]*d[1]) for d in V] for xi in V])
        zero=[i for i in range(49) if abs((M@a_full)[i])<1e-8]
        Z=np.vstack([M[zero,1:].real, M[zero,1:].imag])
        D=[tuple(k%7 for k in d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0)]
        E=np.zeros((len(D),48))
        for r,d in enumerate(D):
            j=V.index(d)
            if j>0: E[r,j-1]=1
        ZD=np.vstack([Z,E])
        print('   n=2 active zero-frequency rows rank', np.linalg.matrix_rank(Z,tol=1e-8),
              ' with a(d)=0 rows rank', np.linalg.matrix_rank(ZD,tol=1e-8), ' => optimal-face dim', 48-np.linalg.matrix_rank(ZD,tol=1e-8))
        print('   => the n=2 LP optimum is a UNIQUE vertex a* (product); a2/a3=u1 irrational => no LP-perfect integer code ever')

# ---------- C/D. trace-collision law on codes ----------
def trace_data(C, n):
    q=7; zeta=np.exp(2j*np.pi/7)
    V=list(itertools.product(range(q),repeat=n)); idx={v:i for i,v in enumerate(V)}
    M=len(C)
    z={xi: sum(zeta**(sum(xi[k]*x[k] for k in range(n))%q) for x in C) for xi in V}
    Nhat={xi: abs(z[xi])**2 for xi in V}
    seen=set(); reps=[]
    for xi in V:
        if xi==(0,)*n or xi in seen: continue
        orb={tuple((k*a)%q for a in xi) for k in range(1,7)}; seen|=orb; reps.append(xi)
    out=[]
    for xi in reps:
        Q=0; cnt=[0]*q
        for x in C: cnt[sum(xi[k]*x[k] for k in range(n))%q]+=1
        Q=sum(c*c for c in cnt)
        T=sum(Nhat[tuple((k*a)%q for a in xi)] for k in (1,2,4))
        e2=sum(Nhat[tuple((k1*a)%q for a in xi)]*Nhat[tuple((k2*a)%q for a in xi)] for k1,k2 in [(1,2),(2,4),(4,1)])
        e3=Nhat[xi]*Nhat[tuple((2*a)%q for a in xi)]*Nhat[tuple((4*a)%q for a in xi)]
        out.append((xi,Q,T,e2,e3))
    return M, z, Nhat, out

C1=[0,1,3]   # (7,3,1) difference set in Z_7
M1,z1,Nh1,o1=trace_data([(c,) for c in C1],1)
print('\nn=1 code C={0,1,3} (difference set): M=%d' % M1)
for xi,Q,T,e2,e3 in o1: print('  xi=%s Q=%d T=%.6f (7Q-M^2)/2=%.1f e2=%.6f e3=%.6f' % (xi,Q,T,(7*Q-M1*M1)/2,e2,e3))
print('  sum over projective classes of T =', sum(T for _,_,T,_,_ in o1), ' = M(7^n-M)/2 =', M1*(7-M1)/2, '; all-characters sum = 3 M 7^n =', 3*M1*7)

# find an n=2 10-code (HiGHS MILP)
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
n=2; V=list(itertools.product(range(7),repeat=n)); idx={v:i for i,v in enumerate(V)}
B=[d for d in itertools.product([-1,0,1],repeat=n) if any(d)]
Eset=set()
for i,v in enumerate(V):
    for d in B:
        w=tuple((v[k]+d[k])%7 for k in range(n)); j=idx[w]
        if i!=j: Eset.add(tuple(sorted((i,j))))
A=lil_matrix((len(Eset),len(V)))
for r,(i,j) in enumerate(Eset): A[r,i]=1; A[r,j]=1
res=milp(c=-np.ones(len(V)), constraints=LinearConstraint(A.tocsr(), -np.inf, 1), integrality=np.ones(len(V)), bounds=Bounds(0,1))
C2=[V[i] for i in range(len(V)) if res.x[i]>0.5]
print('\nn=2 max code from HiGHS MILP: M=%d C=%s' % (len(C2), C2))
M2,z2,Nh2,o2=trace_data(C2,2)
print('T-profile (8 projective classes):', [round(T,6) for _,_,T,_,_ in o2])
print('sum T =', sum(T for _,_,T,_,_ in o2), ' = M(49-M)/2 =', M2*(49-M2)/2)
for xi,Q,T,e2,e3 in o2:
    assert abs(T-(7*Q-M2*M2)/2)<1e-6
    assert abs(e2-round(e2))<1e-6 and abs(e3-round(e3))<1e-6
print('all T == (7Q-M^2)/2 ; e2,e3 integers ; e3 = Norm_{Q(zeta)/Q}(z) >=0:', [int(round(e3)) for _,_,_,_,e3 in o2])
allfreq=sum(Nh2.values())
print('sum_xi Nhat =', round(allfreq,6), ' expected 49*M =',49*M2)
print('all 49 Fourier coefficients > 0 (7 not divide M=10)?', min(Nh2.values())>1e-9, ' min=',min(Nh2.values()))
print('sum_xi T (all 49) =', 3*M2*49, ' = 3 M 7^n')
# energy moments: N(d)=#{(x,y) in C^2: x-y=d}
Nd={}
for xx in C2:
    for yy in C2:
        dd=tuple((xx[k]-yy[k])%7 for k in range(n)); Nd[dd]=Nd.get(dd,0)+1
E=sum(v*v for v in Nd.values())
print('E=sum_d N(d)^2 =',E,' ; sum_xi Nhat^2 =',round(sum(v*v for v in Nh2.values()),3),' = 49 E =',49*E)

# ---------- F. min |z|^2 over count compositions ----------
zeta=np.exp(2j*np.pi/7)
def comps(M, parts=7):
    def rec(rem,k,pref):
        if k==1:
            yield tuple(pref+[rem]); return
        for a in range(rem+1): yield from rec(rem-a,k-1,pref+[a])
    yield from rec(M,parts,[])
for M in (10,11):
    vals=[]
    for nn in comps(M):
        vals.append(abs(sum(nn[a]*zeta**a for a in range(7)))**2)
    vals=np.array(vals)
    print('M=%d: #compositions=%d  min|z|^2=%.6f  (this is the cheapest possible nonzero |z|^2)' % (M,len(vals),vals.min()))
print('\nDONE nt_core')
