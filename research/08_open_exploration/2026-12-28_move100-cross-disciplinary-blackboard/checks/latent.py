"""Latent pair balance for the two nontrivial output fibers."""
from itertools import combinations_with_replacement, product
from math import prod
from root_law import C, F, T, interval, u, b, d

letters = (-1,0,1)
types = list(combinations_with_replacement(letters,3))
pairs = list(combinations_with_replacement(letters,2))
words = list(product(letters,repeat=3))
p = lambda i: (u if i else interval(1))*T/7
mass = lambda v: prod(p(i) for i in v)
kind = lambda v: types.index(tuple(sorted(v)))
def rounded(x):
    n = 10**32
    return type(u)(F(x.lo*n//1,n),F(-((-x.hi*n)//1),n))

def solve(rows):
    for i in range(10):
        k = next(k for k in range(i,10) if rows[k][i].lo*rows[k][i].hi>0)
        rows[i],rows[k] = rows[k],rows[i]
        if rows[i][i].hi<0:
            rows[i] = [-x for x in rows[i]]
        rows[i] = [rounded(x/rows[i][i]) for x in rows[i]]
        for k in range(10):
            if k!=i:
                rows[k] = [rounded(x-rows[k][i]*y) for x,y in zip(rows[k],rows[i])]
    return [r[-1] for r in rows]

def fiber(j):
    return [sum(mass(v) for v in words if (2*sum(h)+4*sum(v))%7==j) for h in types]

J = [fiber(j) for j in range(7)]
M = [[sum((p(i) for i in letters if kind(pair+(i,))==k),interval(0))
      for k in range(10)] for pair in pairs]
R = [list(a) for a in J]
for j,fixed,level in ((2,(0,1,4,8),F("1.811")), (3,(0,2,7,8),F(".814"))):
    # The final constraint fixes the common conditional correction.
    target = (b[j]-d[j])/T
    rows = [r+[target] for r in M]
    for k in fixed:
        rows.append([interval(int(k==l)) for l in range(10)]+[(F(".001") if j==3 and k==2 else level)*J[j][k]])
    y=solve(rows)
    ratio=[v/x for v,x in zip(y,J[j])]
    print(j,min(float(t.lo) for t in ratio),max(float(t.hi) for t in ratio))
    assert all(0<t.lo<=t.hi<2 for t in ratio)
    R[j] = [x-t for x,t in zip(J[j],y)]
    R[-j]=[R[j][kind([-i for i in h])] for h in types]

for x in range(4):
    energy=sum(mass(h)*sum(R[j][kind(h)]*R[k][kind(h)]*C[x*(j-k)%7]
                            for j,k in product(range(7),repeat=2)) for h in words)*T*T
    print("energy",x,float(energy.lo),float(energy.hi))
    mean = interval(1) if x<3 else 1-7*(1-b[0])/2
    assert energy.hi-(mean*mean).lo<F(".88")**2

# B153. Exact integer enclosures for three-by-nine local matrices.
from math import isqrt
N = 10**20
def fx(a):
    n = int(a.lo*N//1)
    assert a.hi*N<n+2
    return n
co = [fx(z) for z in C]
si = [0]+[isqrt(N*N-co[i]**2)*(1 if i<4 else -1) for i in range(1,7)]
lookup = {}
for z in words:
    i = kind(z)
    for v in words:
        j = (2*sum(z)+4*sum(v))%7
        lookup[z,v] = fx(T*mass(v)*R[j][i]/J[j][i])
roots = [isqrt(fx(mass(z))*N) for z in words]
peak = total = 0
for x in product(range(7),repeat=3):
    if x[0]==x[1]==x[2] and x[0] in (0,1,2,5,6):
        continue
    k = [sum(i*j for i,j in zip(x,z)) for z in words]
    real,imag = [],[]
    for h,z in enumerate(words):
        subs = [(2*k[h]+4*l)%7 for l in k]
        for dest,table in ((real,co),(imag,si)):
            dest.append(roots[h]*sum(lookup[z,v]*table[j] for j,v in zip(subs,words))//(N*N))
    total = max(total,sum(a*a+b*b for a,b in zip(real,imag)))
    val = 0
    for i,j in product(range(3),repeat=2):
        for mode in (0,1):
            result = 0
            for t in range(9):
                a,b = 9*i+t,9*j+t
                result += (real[a]*real[b]+imag[a]*imag[b] if not mode
                           else real[a]*imag[b]-imag[a]*real[b])
            val += result**2
    peak = max(peak,val)
print("338 remaining shifts, squared Frobenius and fourth moment maxima",
      total/N**2,peak/N**4)
assert total*10<15*N**2 and peak*100<90*N**4
