import numpy as np, time
from _strip_fast import optimize
tests=[(5,(2,3,2,3,2,2,1)),(5,(3,2,3,2,3,1,1)),(5,(2,2,3,2,2,3,1)),(5,(3,2,2,3,2,2,1)),
       (6,(2,3,3,2,3,3,2)),(6,(3,3,2,3,2,3,2)),(6,(2,2,3,3,2,3,3)),(6,(3,2,3,2,3,2,3))]
for d,r in tests:
    t=time.time(); L,U=optimize(d,r,iters=500,restarts=3,lr=0.12)
    print("d=%d ranks=%s sum=%d (%.2fd) loss=%.3e t=%.1f"%(d,r,sum(r),sum(r)/d,L,time.time()-t),flush=True)
# >3d lowest-excess patterns for d=5,6
tests2=[(5,(2,3,2,3,2,3,1)),(5,(3,2,3,2,2,2,2)),(5,(2,2,3,2,3,2,2)),
        (6,(2,3,3,3,2,3,3)),(6,(3,3,2,3,3,2,3)),(6,(2,2,3,3,2,3,3)),(6,(3,2,3,2,3,3,2))]
for d,r in tests2:
    t=time.time(); L,U=optimize(d,r,iters=500,restarts=3,lr=0.12)
    print("EXCESS d=%d ranks=%s sum=%d (%.2fd) loss=%.3e t=%.1f"%(d,r,sum(r),sum(r)/d,L,time.time()-t),flush=True)
