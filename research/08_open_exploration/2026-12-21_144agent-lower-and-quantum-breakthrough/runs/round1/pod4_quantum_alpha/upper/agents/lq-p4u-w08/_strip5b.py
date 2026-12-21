from _strip_fast import optimize
import time
for d,r in [(5,(3,2,3,2,2)),(5,(3,2,3,2,1)),(5,(2,3,2,2,2)),(6,(3,3,2,3,2)),(6,(2,3,3,2,3)),(7,(3,3,3,3,3))]:
    t=time.time(); L,U=optimize(d,r,iters=900,restarts=8,lr=0.12)
    print("C5 d=%d r=%s sum=%d (%.3f d) loss=%.3e t=%.1f"%(d,r,sum(r),sum(r)/d,L,time.time()-t),flush=True)
