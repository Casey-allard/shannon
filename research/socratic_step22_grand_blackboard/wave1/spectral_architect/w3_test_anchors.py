import numpy as np, time
import w3_search as ws, w3_mixed as wm
rng=np.random.default_rng(0)
for (d,k) in [(2,1),(3,2)]:
    t0=time.time(); best=0.0; kktlast=0
    for t in range(30):
        p0=ws.dirichlet_init(d,0.3,rng)
        p,E,kkt=ws.local_solve(p0,d,k)
        kktlast=kkt
        if 1/E>best: best=1/E
    print(d,k,"dirichlet best",best,"time",round(time.time()-t0,2),"kkt",kktlast)
