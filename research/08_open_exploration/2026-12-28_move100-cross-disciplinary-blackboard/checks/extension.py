"""Integer replay for the conditional two-port correction and pinned cubic norms."""
from itertools import product
from math import isqrt
import numpy as np
from root_law import F, T, C, Q, w, law, b, d, V

if not __debug__:
    raise RuntimeError("Assertions required")

N = 10**22
def fix(t):
    a = int(t.lo*N//1)
    assert t.hi*N < a+2
    return a

co = np.array([fix(z) for z in C],dtype=object)
si = np.array([0]+[isqrt(N*N-int(co[i])**2)*(1 if i<4 else -1)
                    for i in range(1,7)],dtype=object)
# For i>0 the exact |sin| exceeds .4, so error < 12/N.
K = np.zeros((7,7),dtype=object)
for (x,y),mass in law.items():
    K[2*(x+y)%7,2*(x-y)%7] = fix(mass)
G = (fix(T)*K[:,:,None,None,None,None]*K[None,None,:,:,None,None]
     *K[None,None,None,None,:,:])//N**3
v = np.array(list(product(Q,repeat=3)))
S = np.indices(G.shape)[::2].sum(axis=0)%7
D = G.copy()
modes = np.array([k for k in product(range(-2,3),repeat=3)
                  if sum(t!=0 for t in k)<3])
assert len(modes)==61 and not modes[30].any()
J = modes@v.T%7
R,I = co[J],si[J]
for j in (2,3):
    p = (G*(S==j)).sum(axis=(0,2,4)).reshape(-1)
    # Hermitian normal equations. Only the proposal uses floating point.
    A = ((R*p)@R.T+(I*p)@I.T)//(N*N)
    B = ((I*p)@R.T-(R*p)@I.T)//(N*N)
    rhs = np.zeros(61,dtype=object)
    rhs[30] = fix(b[j]-d[j])
    M = np.array(A,dtype=float)/float(N)+1j*np.array(B,dtype=float)/float(N)
    inverse = np.linalg.inv(M)
    z = inverse[:,30]*(rhs[30]/N)
    def proposal(x):
        return np.vectorize(lambda t:int(round(t*N)),otypes=[object])(x)
    E,H,X,Y = map(proposal,(inverse.real,inverse.imag,z.real,z.imag))
    eye = np.eye(61,dtype=int).astype(object)
    assert max((abs(E)+abs(H)).sum(axis=1))<40*N
    assert max(abs(X)+abs(Y))<4*N
    err = abs(E@A-H@B-eye*N*N)+abs(E@B+H@A)
    assert max(err.sum(axis=1))*100 < N*N
    res = abs(A@X-B@Y-rhs*N)+abs(A@Y+B@X)
    assert max(res)*10**12 < N*N
    y = (X@R+Y@I)//N
    assert min(y)>N*11//100 and max(y)<189*N//100
    print("fiber",j,"ratio range",min(y)/N,max(y)/N)
    neg = ((-v)%7)@np.array([49,7,1])
    for h,t in ((j,y),(7-j,y[neg])):
        D -= (G*(S==h)*t.reshape(1,7,1,7,1,7))//N

# Integer DFT via one axis at a time. Each floor loses < 1/N per component.
idx = np.outer(np.arange(7),np.arange(7))%7
re,im = D,np.zeros_like(D)
for axis in range(6):
    x,z = np.moveaxis(re,axis,-1),np.moveaxis(im,axis,-1)
    r = (x@co[idx]-z@si[idx])//N
    t = (x@si[idx]+z@co[idx])//N
    re,im = np.moveaxis(r,-1,axis),np.moveaxis(t,-1,axis)
assert max(abs(im).flat)*10**6<N
scale = 10000
upper = np.array(((abs(re)+N//10**6)*scale)//N+1,dtype=np.int64)
upper = upper.transpose(0,2,4,1,3,5).reshape(343,7,7,7)
assert upper.max()<=10002
# Each step costs < 7*10001*10^14+10000 < 2^63.
weights = np.array([int(w(i).hi*scale)+1 if w(i).hi else 0 for i in Q],dtype=np.int64)
def step(t,axis,bit):
    assert 0<=t.min() and t.max()<10**14
    a = sum(int(weights[j])*np.roll(t,-j,axis=axis) for j in Q if bool(j)==bit)
    return (a+scale-1)//scale

pinned = [upper**3]
for axis in (1,2,3):
    pinned = [step(t,axis,q) for t in pinned for q in (False,True)]
cost = np.stack([x.reshape(343,343) for x in pinned],axis=0)
good = [57*j for j in (0,1,2,5,6)]
assert max(cost[7,good,0])<2700**3
print("good active cubic sum",max(cost[7,good,0])/scale**3)
possible = np.zeros((343,343),dtype=bool)
for pref in range(8):
    valid = np.ones_like(possible)
    for mask in range(8):
        peak = sum(cost[i] for i in range(8) if (i^pref)&mask==mask)
        bound = F(95,100)**3*F(72,100)**(3*mask.bit_count())*scale**3
        valid &= peak < int(bound)
    possible |= valid
assert not any(possible[good,0])
possible[good,0] = True
assert possible.all()
print("All 117644 defective shifts have a common preferred mask per shift")

for h in (1,3):
    total = 0
    for x,y,z in product((0,2,-2),repeat=3):
        val = sum(w(j-h)*V(j,x)*V(j,y)*V(j,z) for j in Q)
        total += w(x).hi*w(y).hi*w(z).hi*val.hi**3
    assert total<F(".82")**3
print("Final shifts one and three contract below .82")

# B152. Join two corrected triples along the distinguished board.
# Marginal masses divided by kappa give conditional signed messages.
marg = D.sum(axis=(2,3,4,5))
joined = F(0)
for i,j in product(Q,repeat=2):
    if K[i,j]:
        assert K[i,j]*100>N
        joined += F(marg[i,j]*marg[j,i],K[i,j]*N)
assert F("1.00094")<joined<F("1.00095")
print("Zero-label joined star",float(joined))
