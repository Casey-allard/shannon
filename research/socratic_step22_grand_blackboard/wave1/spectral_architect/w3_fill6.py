import numpy as np, time
import w3_run_cell as rc, w3_search as ws, w3_mixed as wm

# fix (1,1) with the exact support {0,2,4}: min p^T Q p = 1/3 -> psi=3
p=np.zeros(7); p[[0,2,4]]=1.0/3
print('(1,1) check',wm.energy(p,1,1), 1/wm.energy(p,1,1))
rc.save_cell(1,1,3.0,p)

# tensor fills for (6,1),(6,2),(6,4)
for (d,k,a,b,c,e) in [(6,1,5,1,1,0),(6,2,5,2,1,0),(6,4,5,4,1,0),(6,2,5,1,1,1),(6,4,5,3,1,1),(6,1,5,0,1,1)]:
    if rc.load_cell(a,b) is None or rc.load_cell(c,e) is None:
        print('missing',a,b,c,e); continue
    p=rc.tensor_init(d,k,a,b,c,e); init=1/wm.energy(p,d,k)
    p2,E,kkt=ws.local_solve(p,d,k); v=1/E
    print('tensor',(a,b),(c,e),'init %.6f'%init,'-> %.6f'%v,'kkt %.1e'%kkt,flush=True)
    old=rc.load_cell(d,k); oldv=1/wm.energy(old,d,k) if old is not None else 0
    if v>oldv: rc.save_cell(d,k,v,p2)
