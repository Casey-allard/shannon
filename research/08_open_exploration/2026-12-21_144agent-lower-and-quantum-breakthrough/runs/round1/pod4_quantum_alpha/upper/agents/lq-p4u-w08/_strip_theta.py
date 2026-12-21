import numpy as np, time
from _strip_fast import optimize
print("C5 above 2d:",flush=True)
for d,r in [(5,(2,3,2,2,2)),(5,(2,2,3,2,2)),(5,(2,3,2,3,1)),(6,(3,2,3,2,3)),(6,(2,3,2,3,3)),(7,(3,2,3,3,3)),(9,(4,4,4,4,4))]:
    t=time.time(); L,U=optimize(d,r,iters=600,restarts=4,lr=0.12)
    print("C5 d=%d r=%s sum=%d (%.3f d) loss=%.3e t=%.1f"%(d,r,sum(r),sum(r)/d,L,time.time()-t),flush=True)
print("C7 above 3d:",flush=True)
for d,r in [(7,(3,3,3,3,3,3,4)),(7,(4,3,3,3,3,3,4)),(7,(4,3,3,4,3,3,3)),(8,(3,4,4,4,4,4,4)),(8,(3,4,4,4,4,4,3)),(8,(3,4,3,4,4,4,4)),(5,(2,2,3,2,3,2,2))]:
    t=time.time(); L,U=optimize(d,r,iters=600,restarts=4,lr=0.12)
    print("C7 d=%d r=%s sum=%d (%.3f d) loss=%.3e t=%.1f"%(d,r,sum(r),sum(r)/d,L,time.time()-t),flush=True)
