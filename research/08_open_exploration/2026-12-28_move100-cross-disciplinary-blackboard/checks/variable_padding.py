"""Integer spectral certificate and rational rate checks for VARIABLE_PADDING."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb
from pathlib import Path
import json

root = next(p for p in Path(__file__).resolve().parents if (p/"lakefile.toml").exists())
W = json.loads((root/"external/c7_proof_bundle/certificates/witness_k5_367.json").read_text())["words"]
assert len(W) == 367 and all(len(x)==5 and all(0<=a<7 for a in x) for x in W)
assert all(any(2 <= (a-b)%7 <= 5 for a,b in zip(x,y)) for x,y in combinations(W,2))

# The three values 2cos(2pi j/7), j=1,2,3, in decreasing order.
scale = 10**10
lo = [12469796037, -4450418680, -18019377359]
def cubic(x):
    return x**3 + scale*x*x - 2*scale**2*x - scale**3
assert all(cubic(x)*cubic(x+1)<0 for x in lo)
upper = [x+1 for x in lo]
bounds = [1000,1,3,40,450,450]
peak = [0]*6
for k in product(range(7),repeat=5):
    count = [0]*7
    a,b,c,d,e = k
    for i,j,l,m,n in W:
        count[(a*i+b*j+c*l+d*m+e*n)%7] += 1
    value = scale*sum(t*t for t in count)
    for shift,u in enumerate(upper,1):
        value += u*sum(count[i]*count[i-shift] for i in range(7))
    w = 5-k.count(0)
    peak[w] = max(peak[w],value)
    assert 1000*value <= bounds[w]*scale*367**2
print("Squared bias upper estimates", [x/(scale*367**2) for x in peak])

def ln(x):
    """Rigorous lower bound within 1e-15, using range reduction."""
    x = Q(x)
    def series(y):
        z = (y-1)/(y+1)
        assert 0 <= z <= Q(1,3)
        return sum(2*z**i/i for i in range(1,43,2))
    if x<1:
        return -ln(1/x)-Q(1,10**16)
    k=0
    while x>2:
        k+=1
        x/=2
    assert k<=12
    return k*series(Q(2))+series(x)

def H(x):
    return -x*ln(x)-(1-x)*ln(1-x)

p = Q(".47265")
d = Q(".033")
b = ln(Q(7,3))
eps = Q(1,10**12)
Tupper = 7*Q(-lo[2],2*scale)/(1+Q(-lo[2],2*scale))
assert (ln(Tupper)+b)/2+eps < Q("1.02327988")
assert b/4+eps < Q(".21182447")
assert p*b+(1-p)*ln(367)/5 > Q("1.02331384")
assert p*b/2+Q(".36")*d > Q(".21211766")
t=1/(10*p-1)
assert (1-p)*2*sum(comb(5,j)*Q(bounds[j],1000)*t**j for j in range(1,6)) < Q(".025")
assert ln(p)+eps+Q(".025") < -Q(".72")
assert (1-p)*ln(Q(".45")+Q(".55")*Q(".9")**5)/5+eps < -Q(".026")
D=H(d)+d*ln(6)
assert D+eps < Q(".20415")
assert D-p*b/2-Q(".36")*d+eps < -Q(".0079")
assert D-p*b-Q(".72")*d+eps < -Q(".220")
assert ln(6*(1-d)/d)>Q(".72")
x=Q(".15")
assert H(x)+x*ln(6)+eps < Q(".692")
assert b-Q(".346")>Q(".501")
assert b/2-x*ln(Q(".75"))-eps>Q(".4668")
assert b-Q(".692") > -x*ln(Q(".75"))
assert (scale+upper[0])*4 < 9*scale
assert Q(".473")*b+Q(".527")*ln(Q("3.2588588840205")) > Q("1.02335")
print("Seed, entropy, mask, thinning, flat holes and midpoint margins OK")

q=1-p
assert 2*sum(comb(5,j)*Q(bounds[j],1000)*t**j for j in range(1,6)) < Q(".048")
for y in (Q(0),q):
    assert (d+Q(".06")*(q-y))*(sum(y**j/(j+1) for j in range(5))-Q(".048"))>Q(".044")
assert all((d+Q(".06")*q)/(j+1) < Q(".06")/j for j in range(2,5))
assert ln(Q(".45")+Q(".55")*Q(".9")**5)/5+eps < -Q(".05")
assert D+eps<p*b/2+Q(".022")*q
assert Q(".06")*ln(6*(1-d)/d)+eps<Q(".32")<b/2-Q(".022")
assert p*b/2+Q(".022")*q>b/4+eps
assert b*(ln(Tupper)-ln(367)/5)+eps < Q(".044")*(ln(Tupper)-b)
print("Upper half of Priority line OK")
