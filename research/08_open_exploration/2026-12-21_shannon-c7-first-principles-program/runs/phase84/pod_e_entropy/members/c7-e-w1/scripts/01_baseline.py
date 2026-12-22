import sys, time, json, math
sys.path.insert(0, 'scripts')
import numpy as np
import n18_lib as L
K = np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]], dtype=np.int64)
t0=time.time(); rec = L.evaluate(K); t1=time.time()
print('time', t1-t0, 'rank', rec['rank'], 'piv', rec['pivots'], 'bad', rec['hit_bad'], 'D', rec['D'])
for k in ['R_phi','R2','R_J','R_full','C_full','Z','E_a','target']:
    print(k, repr(rec[k]))
print(repr(L.rref_mod7(K)[1]))
# warm no-cache timing
L._cache.clear()
t0=time.time(); rec2=L.evaluate(K,use_cache=False); print('again', time.time()-t0)
