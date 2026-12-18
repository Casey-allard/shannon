import numpy as np, time
import w3_run_cell as rc, w3_search as ws, w3_mixed as wm
best=0; bp=None
specs=[(5,3,1,0),(4,3,2,0),(4,2,2,1),(4,1,2,2),(3,2,3,1),(3,1,3,2),(2,1,4,2),(2,2,4,1),(3,3,3,0),(1,0,5,3),(2,0,4,3),(1,1,5,2),(0,0,6,3)]
for s in specs:
    a,b,c,e=s
    if rc.load_cell(a,b) is None or rc.load_cell(c,e) is None: continue
    p=rc.tensor_init(6,3,a,b,c,e)
    t0=time.time(); p2,E,kkt=ws.local_solve(p,6,3)
    v=1/E
    print('tensor',(a,b),(c,e),'init',1/wm.energy(p,6,3),'->',v,'kkt %.1e'%kkt,'t %.1f'%(time.time()-t0),flush=True)
    if v>best: best=v; bp=p2
print('best tensor',best)
if bp is not None:
    old=rc.load_cell(6,3); oldpsi=1/wm.energy(old,6,3) if old is not None else 0
    print('old',oldpsi)
    if best>oldpsi: rc.save_cell(6,3,best,bp,extra=dict(source='tensor'))
