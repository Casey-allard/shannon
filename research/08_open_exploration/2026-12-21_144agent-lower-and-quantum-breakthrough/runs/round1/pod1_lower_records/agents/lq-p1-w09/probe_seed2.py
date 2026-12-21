import itertools, numpy as np, common
pts=common.load_seed(6)
M=len(pts)
B=np.zeros((7,)*6,dtype=np.int32); B[tuple(pts.T)]=1
# exact autocorrelation by direct shift on candidate shifts? Use FFT first to screen.
F=np.fft.fftn(B.astype(np.float64))
corr=np.rint(np.fft.ifftn(F*np.conj(F)).real).astype(np.int64)
print("max autocorr excluding 0:", int(np.sort(corr.ravel())[-2]), "expected M=",M)
idx=np.argwhere(corr==M)
print("shifts with autocorr==M:", [tuple(map(int,x)) for x in idx if any(x)][:20], "count nonzero", int((corr==M).sum())-1)
top=np.sort(corr.ravel())[-10:]
print("top autocorr values", top.tolist())
# fiber distribution over coords (1,2,3,5)
for subset in [(1,2,3,5),(0,1,2,3),(2,3,4,5),(0,2,3,5)]:
    other=[k for k in range(6) if k not in subset]
    from collections import Counter
    c=Counter(map(tuple,pts[:,subset].tolist()))
    sizes=Counter(c.values())
    print("base",subset,"other",other,"|proj|",len(c),"fiber size dist",dict(sorted(sizes.items())))
# Check linear relation candidates: for each (x0,x4) vs base? inspect given (x1,x2,x3,x5) fibers
from collections import defaultdict
d=defaultdict(list)
for p in pts: d[tuple(p[[1,2,3,5]])].append((int(p[0]),int(p[4])))
big=sorted(d.items(), key=lambda kv:-len(kv[1]))[:5]
print("largest fibers:", [(tuple(k),len(v),v[:12]) for k,v in big])
