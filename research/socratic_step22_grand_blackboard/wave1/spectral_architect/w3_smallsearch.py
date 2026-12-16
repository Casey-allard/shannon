import numpy as np, time
import w3_search as ws, w3_mixed as wm, w3_run_cell as rc
words=ws.load_words()
for (d,k) in [(2,2),(3,3),(1,0),(1,1)]:
    # blurred init: for k=d, combinations(range(d),d)=1 -> blur 0 (d-k=0)
    p0=ws.blurred_init(np.array(words[d]) if d in words else None,d,k,0,blur=0.04) if d in words else None
    if p0 is None:
        p0=np.ones(7**d)/7**d
    p,E,kkt=ws.local_solve(p0,d,k)
    print(d,k,"psi %.6f"%(1/E),"root %.6f"%(1/E)**(1/d),"kkt %.2e"%kkt)
    rc.save_cell(d,k,1.0/E,p)
