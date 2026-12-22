import sys, time, numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import lib94_copy as L
eng=L.N21CosetEngine()
t=np.array([0,0,3,0,0,6,0])
for name,tv in [('zero',np.zeros(7,dtype=int)),('tstar',t),('2t',(2*t)%7),('rand',np.zeros(7,dtype=int))]:
    t0=time.time(); rows,wt=eng.coset(tv); print(name,len(rows),rows.dtype,wt.dtype,time.time()-t0, flush=True)
    if name=='zero':
        print('y10 hist', [(v,int(np.sum((rows[:,10]==v))) ) for v in (-1,0,1)])
        print('w hist', np.bincount(wt)[:10])
