"""Rational checks for the positive mixture and the ten-square control."""
from winding import F, C, a, b, diff, err, links, pi, trig, u

qhi = trig(pi/7)+err
ulo = 1/(2*qhi)
r, t = 2*a/u, 2*b/(1+u)
rhi = 2*a/ulo
c = F('.517')
assert 1-c > c*qhi*rhi and 1-F('.45') > F('.45')*rhi
p = F('.26302')
assert p < ulo/(1+2*ulo)
x, y = c*(r-1), c*(1-t)
assert x > 0 and 0 < y < 1
assert p*(x-x*x/2)-(1-p)*(y+y*y/(2*(1-y))) > F('.00049')
gain = 2*(a+b)/(1+2*u)-1
assert gain > F('.00054')*(1+qhi)*rhi
assert 2*gain > F('.124')*rhi*(2*(pi+err)/49)**2

edges = [(i, C.index(v), diff(w,v)) for i,w in enumerate(C) for v in links[w]]
counts = [sum(sum(j in (2,5) for j in d)==k for _,_,d in edges) for k in range(3)]
assert counts == [10,14,2]


def mean(z):
    return (14*z+4*z*z)/(10+14*z+2*z*z)


z = F('.62130')
assert mean(z) < 2*ulo/(1+2*ulo) < 2*u/(1+2*u) < mean(F('.62131'))
assert (F('.62131')/z)**2 < F('1.00004')
scale = 10**15
roots = [(trig(2*j*pi/7),trig(2*j*pi/7,1)) for j in range(7)]
indices = range(10)
weights = {(i,j): z**sum(v in (2,5) for v in d) for i,j,d in edges}
rows = [sum(w for (i,j),w in weights.items() if i==k) for k in indices]


def square(A):
    out = {}
    for i in indices:
        for j in indices:
            re = im = 0
            for k in indices:
                x,y = A[i,k]
                v,w = A[k,j]
                re += x*v-y*w
                im += x*w+y*v
            out[i,j] = re//scale, im//scale
    return out


def check(l,m):
    A = {(i,j):(0,0) for i in indices for j in indices}
    for i,j,d in edges:
        h,k = [(v-w+u)//7 for v,w,u in zip(d,C[j],C[i])]
        A[i,j] = tuple(int(v*scale*weights[i,j]/rows[i]) for v in roots[(l*h+m*k)%7])
    # Exact powers have infinity norm <=1. Bound error in induced infinity norm.
    delta = 2*err+F(20,scale)
    for _ in range(10):
        A = square(A)
        delta = (2+delta)*delta+F(20,scale)
    upper = max(sum(abs(x)+abs(y) for (k,j),(x,y) in A.items() if k==i) for i in indices)
    assert F(upper,scale)+delta < F('.998')**1024


for l in range(7):
    for m in range(7):
        if l or m:
            check(l,m)
assert (1+48*F('.998'))/49*F('1.00004') < 1-F('.0018')
print("Mixture, residual bounds and 48 nonconstant character tests passed")
