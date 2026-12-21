from _strip_fast import optimize
import time
for d,r in [(9,(4,4,4,4,4,4,4)),(9,(4,4,4,4,4,4,3)),(10,(5,4,5,4,5,4,4)),(10,(4,4,5,4,4,5,4)),(10,(5,4,4,5,4,5,4)),(11,(5,5,5,5,5,5,4)),(12,(5,5,5,5,5,5,5))]:
    t=time.time(); L,U=optimize(d,r,iters=500,restarts=3,lr=0.12)
    print("d=%d r=%s sum=%d (%.3f d) loss=%.3e t=%.1f"%(d,r,sum(r),sum(r)/d,L,time.time()-t),flush=True)
