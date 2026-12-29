"""B147. Check equality phases and evaluate the physical two-pool star."""
from itertools import product
from anneal import board_law, interval, F

if not __debug__:
    raise RuntimeError("Assertions required")

_,p,B = board_law()
for i in range(5):
    assert any(all(B[z[:i]+(j,)+z[i:]].lo>0 for j in range(3))
               for z in product(range(3),repeat=4))
T = 1/p[0]
u = (7*p[0]-1)/2
L = [interval(1),u,interval(0),interval(0),interval(0),interval(0),u]
Q = range(7)
law = {}
for i,j,k in product((-1,0,1),repeat=3):
    z = ((j+k)%7,(i+j-k)%7)
    law[z] = law.get(z,interval(0))+L[i]*L[j]*L[k]*(T/7)*(T/7)*(T/7)

def h(z,sign):
    return 2*(z[0]+sign*z[1])%7

port = [sum(w for z,w in law.items() if h(z,1)==b) for b in Q]
def close(a,b):
    gap = a-b
    assert -F("1e-38")<gap.lo<=0<=gap.hi<F("1e-38")

# Conditional on the center. The signs can be removed by symmetry here.
def stats(b):
    total = active = cancel = interval(0)
    for x,y in product(Q,repeat=2):
        r = (b+x+y)%7
        w = T*port[x]*port[y]*L[r]
        total += w
        if r:
            active += w
        elif b or x or y:
            cancel += w
    close(total,1)
    return active,cancel

s = list(map(stats,Q))
beta = sum(port[b]*s[b][0] for b in Q)
gamma = sum(port[b]*s[b][1] for b in Q)
joint = sum(w*s[h(z,1)][1]*s[h(z,-1)][0] for z,w in law.items())
a = p[1]*p[2]*T*T/4
close(beta,1-T/7*(1+2*a*a*a))
close(gamma,1-beta-T*port[0]*port[0]*port[0])
assert F(".5038241")<beta.lo<beta.hi<F(".5038242")
assert F(2,7)<beta.lo<beta.hi<1-T.hi/7
for name,v in [("active",beta),("cancelling",gamma),("joint",joint),
               ("active given cancellation",joint/gamma),
               ("covariance",joint-beta*gamma)]:
    print(name,float(v.lo),float(v.hi))

assert F(".4585712")<gamma.lo<gamma.hi<F(".4585713")
assert F(".5042150")<(joint/gamma).lo<(joint/gamma).hi<F(".5042151")
assert (joint-beta*gamma).lo>F(".0001792")

# B148. Physical triple factors: Fourier expansion off the pool span.
from itertools import combinations_with_replacement
W = [interval(1),p[1]*T/2,p[2]*T/2,interval(0)]
def w(i):
    return W[min(i%7,-i%7)]
C = [(7*w(i)/T-1)/(2*u) for i in Q]
b = [T/7*(1+2*a*a*a*C[3*j%7]) for j in Q]
d = [b[0]]+[(b[0]-1)*C[3*j%7] for j in range(1,7)]
close(d[1],b[1])
assert all(0<t.lo<t.hi<F(".497") for t in b)
for j in (2,3,4,5):
    assert max(d[j].hi,-d[j].lo)<b[j].lo
assert -1 < (1-7*beta/2).lo < (1-7*beta/2).hi < 0
q = [sum(C[i*j%7]*(d[j]/b[j]) for j in Q)/7 for i in Q]

def U(x,y):
    return w(y)*w(x+y)*w(x-y)
lines = [[U(x+2*i,y+2*i) for i in Q] for x,y in product(Q,repeat=2)]
scale = 10**9
def ceilabs(x):
    return 1+int(scale*max(x.hi,-x.lo))
upper = [[ceilabs(x) for x in line] for line in lines]
coef = [ceilabs(T*x) for x in q]
peak = max(sum(x*y*z*c for x,y,z,c in zip(upper[i],upper[j],upper[k],coef))
           for i,j,k in combinations_with_replacement(range(49),3)
           if i!=j or j!=k or i%8)
print("Off-span absolute bound",peak/scale**4)
assert peak*10 < 8*scale**4
assert 7*F(".497")**2/T.lo < F(".53")
assert T.hi*(T.hi/7)**9 < F(".01")

# B149. Restore pool two. U(j h1 + k h2) on its active alphabet.
def V(j,k):
    return U(2*j+2*k,2*j-2*k)
for j in Q:
    assert all(V(j,k).hi==0 for k in (1,-1))
    assert (q[(j+2)%7]+q[(j-2)%7]).lo/2 > F(".02")
assert all(V(1,k).hi==0 for k in (0,2,-2))
assert all(V(2,k).hi==0 for k in (0,1,-1))
assert V(3,2).lo>F(".10") and V(3,0).lo>F(".28")
assert w(2).lo>F(".35") and w(2).hi<F(".36")
for ks in product((0,2,-2),repeat=3):
    def term(j):
        x,y,z = ks
        return V(j,x)*V(j,y)*V(j,z)
    assert (T/7*sum(term(j) for j in Q)).hi < F(".50")
    assert (T*term(2)).hi < F(".90")
    assert (T*term(-2)).hi < F(".90")
assert T.lo*F(".02")*F(".10")*F(".28")**2 > F(".0005")
assert F(".86")**100*600*3 < 1
print("Two-pool singleton gain and projection cost certified")

# B156. Strict slack in the ternary fiber count at rank .732 r.
assert u.hi < F(".555")
assert 3**2680 * 555**5038 < 1000**5038
