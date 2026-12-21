import json, numpy as np
from pathlib import Path
ROOT = Path(__file__).resolve().parents[5]
SEEDS = ROOT / "seeds"
def load(d, M):
    pts=[]
    for line in (SEEDS/f"d{d}_M{M}.txt").read_text().splitlines():
        s=line.strip()
        if s and not s.startswith("#"): pts.append([int(x) for x in s.split()])
    return np.array(pts,dtype=np.int64)
def phi(pts,d):
    shape=(7,)*d
    occ=np.zeros(shape,dtype=np.float64)
    for p in pts: occ[tuple(p)]=1.0
    k=np.zeros(7); k[0]=k[1]=k[6]=1.0
    K=k
    for _ in range(d-1): K=np.multiply.outer(K,k)
    F=np.fft.fftn(occ)*np.fft.fftn(K)
    val=np.fft.ifftn(F).real
    val=np.rint(val).astype(np.int64)
    assert np.allclose(val, np.fft.ifftn(F).real, atol=1e-6)
    return occ, val
for d,M in [(4,108),(5,367),(6,1118)]:
    pts=load(d,M)
    occ,val=phi(pts,d)
    total=7**d
    print(f"d={d} M={M}: min={val.min()} max={val.max()} mean={val.mean():.6f} var={val.var():.6f}")
    print("  count Phi=0:", int((val==0).sum()), " Phi<0.7:", int((val<0.7).sum()), " Phi==1:", int((val==1).sum()))
    print("  quantiles:", {q: float(np.quantile(val,q)) for q in [0,0.0001,0.001,0.01,0.1,0.5,0.9,1.0]})
    print("  histogram:", {int(v):int((val==v).sum()) for v in range(int(val.min()), int(val.max())+1)})
    z=np.argwhere(val==0)
    print("  Phi=0 points (first 20):", z[:20].tolist(), " total:", len(z))
    if d==5:
        # for each Phi=0 point, how many points would need removal? count its forbidden conflicts
        # already 0 conflicts by def; print those points
        pass
