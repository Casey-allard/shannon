"""Discrete delay and phase-rate controls. No continuous radar assumptions."""
from itertools import product
import numpy as np

if not __debug__:
    raise RuntimeError("enable assertions")


def pilots(m):
    assert m>=2 and m%7
    b=m*m
    out=np.full(7*b,-1,dtype=int)
    for k in range(7):
        out[k*b:k*b+m]=0
        out[k*b+m:(k+1)*b:m]=3
        out[k*b+m+1]=3 if k==0 else 0
    assert np.count_nonzero(out>=0)==14*m
    return out


def audit(m):
    p=pilots(m)
    n=len(p)
    t=np.arange(n)
    least=n
    # For slope 0 only offset 0 occurs, else test all seven offsets.
    for d,r in product(range(n),range(7)):
        if not (d or r):
            continue
        q=np.roll(p,d)
        mask=(p>=0)&(q>=0)
        for b in (range(7) if r else [0]):
            diff=(p-q+r*t+b)%7
            least=min(least,np.count_nonzero(mask & (diff>=2) & (diff<=5)))
    assert least>=1
    print(n, "sites,", n-14*m,"payload, minimum pilot witnesses",least)


def scores(x,y):
    # T(d,r)x_j=x_(j-d)+r*j. Evaluate both complex matched filters.
    n=len(x)
    j=np.arange(n)
    c=np.cos(2*np.pi/7)
    z=np.exp(2j*np.pi*np.arange(7)/7)
    def filter_at(k):
        a=z[k*x%7]
        b=z[k*(y[None,:]-np.arange(7)[:,None]*j)%7]
        return np.fft.ifft(np.fft.fft(b)*np.conjugate(np.fft.fft(a)))
    first = filter_at(1)
    symmetric = n*(c+.5)-(1+c)*first.real+.5*filter_at(2).real
    directed = n*np.cos(np.pi/7)-(np.exp(-1j*np.pi/7)*first).real
    return symmetric,directed


if __name__=='__main__':
    for m in (2,3,4,5,8):
        audit(m)
    x=pilots(4)
    n=len(x)
    rng=np.random.default_rng(238)
    x[x<0]=rng.integers(7,size=np.count_nonzero(x<0))
    j=np.arange(n)
    y=(np.roll(x,37)+5*j+rng.integers(2,size=n))%7
    s,t=scores(x,y)
    for r,d in product(range(7),range(n)):
        diff=(y-np.roll(x,d)-r*j)%7
        cosines=np.cos(2*np.pi*diff/7)
        actual=np.sum((1-cosines)*(np.cos(2*np.pi/7)-cosines))
        assert abs(s[r,d]-actual)<1e-9
        assert (s[r,d]<.5)==bool(np.all((diff<=1)|(diff==6)))
        assert (t[r,d]<.3)==bool(np.all(diff<=1))
    assert np.argwhere(t<.3).tolist()==[[5,37]]
    # With input 0, output 1 is symmetric-close to the wrong input 2.
    a,b=scores(np.array([2]),np.array([1]))
    assert a[0,0]<.5 and b[0,0]>.3
    print("FFT and direct checks agree on all",n*7,"bins. Recovered delay 37, ramp 5.")
