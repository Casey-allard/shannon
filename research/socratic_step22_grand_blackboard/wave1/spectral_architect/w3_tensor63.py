import numpy as np, time
import w3_run_cell as rc, w3_search as ws, w3_mixed as wm

def do_tensor(d,k,a,b,c,e):
    p=rc.tensor_init(d,k,a,b,c,e)
    if p is None: print('missing',a,b,c,e); return 0
    t0=time.time(); p2,E,kkt=ws.local_solve(p,d,k)
    print('tensor',(a,b),(c,e),'init psi',1/wm.energy(p,d,k),'-> local',1/E,'kkt',kkt,'t',round(time.time()-t0,1),flush=True)
    return 1/E,p2

d,k=6,3
best=0; bp=None
for spec in [(5,3,1,0),(4,3,2,0),(4,2,2,1),(4,1,2,2),(3,2,3,1),(3,1,3,2),(2,1,4,2),(2,2,4,1),(3,3,3,0),(5,4,1,-1)]:
    try:
        v=do_tensor(d,k,*spec)
    except Exception as ex:
        print('spec',spec,'err',ex); continue
    if isinstance(v,tuple) and v[0]>best: best=v[0]; bp=v[1]
print('best tensor',best)
if bp is not None and best>rc.load_cell(d,k) is not None:
    pass
