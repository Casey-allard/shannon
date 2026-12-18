import numpy as np, time
import w3_search as ws, w3_mixed as wm, w3_run_cell as rc
rng=np.random.default_rng(7)
# --- (6,6) improvement attempt ---
d,k=6,6
best=rc.load_cell(d,k); bv=1/wm.energy(best,d,k); print('start (6,6)',bv)
for t in range(8):
    sig=[0.02,0.05,0.1,0.2,0.4,0.8,0.1,0.3][t]
    q=best*np.exp(rng.normal(scale=sig,size=len(best))); q/=q.sum()
    p,E,kkt=ws.local_solve(q,d,k); v=1/E
    print('66 pert',t,sig,'v %.3f'%v,flush=True)
    if v>bv+1e-6: bv=v; best=p; rc.save_cell(d,k,bv,best); print(' improved')
print('(6,6) final',bv)

# --- (6,5) alternate code blurs (wa-1109 & 33x33 product) ---
w1=[tuple(map(int,ln.split())) for ln in open('/home/callard/shannon/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt') if ln.strip()]
w33=ws.load_words()[3]; w2=[a+b for a in w33 for b in w33]
b65=rc.load_cell(6,5); bv65=1/wm.energy(b65,6,5); print('start (6,5)',bv65)
for nm,code in [('wa',w1),('prod33',w2)]:
    C=np.array(code)
    for ci in range(6):
        p0=ws.blurred_init(C,6,5,ci,blur=0.04)
        p,E,kkt=ws.local_solve(p0,6,5); v=1/E
        if v>bv65+1e-9: bv65=v; b65=p; rc.save_cell(6,5,bv65,b65); print('new 65',nm,ci,v,flush=True)
print('(6,5) final',bv65)
