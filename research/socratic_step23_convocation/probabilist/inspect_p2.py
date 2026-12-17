
import numpy as np, itertools
p=np.load("p2star.npy").reshape(7,7)
p1=np.load("q1_p1.npy").reshape(7)
# h(z)=p(5z) coordinatewise
idx5=(np.arange(7)*5)%7
h=p[np.ix_(idx5,idx5)]
print("p support count", (p>1e-9).sum(), "h support", (h>1e-9).sum())
print("p values:", np.round(np.sort(p[p>1e-9]),5))
print("h values:", np.round(np.sort(h[h>1e-9]),5))
ph=np.fft.fftn(p); hh=np.fft.fftn(h)
print("check hhat(xi)=phat(3xi)?", np.allclose(hh, ph[np.ix_((np.arange(7)*3)%7,(np.arange(7)*3)%7)], atol=1e-8))
# enumerate level-1 coefficients of h
print("level1 hhat:")
for j in range(2):
    for sg in (1,6):
        xi=[0,0]; xi[j]=sg
        print("  ",xi, np.round(hh[xi[0],xi[1]],5), "abs2", round(abs(hh[xi[0],xi[1]])**2,5))
Q1=sum(abs(hh[tuple(xi)])**2 for j in range(2) for sg in (1,6) for xi in [tuple([sg if k==j else 0 for k in range(2)])])
print("Q1",Q1,"q",Q1/2,"Lambda",0.52604754-0.4739525*Q1/2)
# list top coefficients of h (by abs)
vals=[]
for xi in itertools.product(range(7),repeat=2):
    a=abs(hh[xi])
    if a>0.02: vals.append((round(float(np.real(hh[xi])),4),round(float(np.imag(hh[xi])),4),xi))
print(len(vals),"h coeffs >0.02:")
for v in sorted(vals,key=lambda t:-abs(t[0]+1j*t[1]))[:40]: print("  ",v)
