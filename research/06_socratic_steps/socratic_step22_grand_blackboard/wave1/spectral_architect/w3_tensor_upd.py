import numpy as np
import w3_run_cell as rc, w3_search as ws, w3_mixed as wm

def try_tensor(d,k,a,b,c,e):
    p=rc.tensor_init(d,k,a,b,c,e)
    if p is None: print('missing',a,b,c,e); return
    init=1/wm.energy(p,d,k)
    p2,E,kkt=ws.local_solve(p,d,k)
    print('tensor',(a,b),(c,e),'init %.6f'%init,'-> %.9f'%(1/E),'kkt %.1e'%kkt,flush=True)
    old=rc.load_cell(d,k); oldv=1/wm.energy(old,d,k) if old is not None else 0
    if 1/E>oldv: rc.save_cell(d,k,1/E,p2); print('   saved')

try_tensor(4,3,3,3,1,0)
try_tensor(6,3,5,3,1,0)
