import numpy as np, itertools, time
import w3_search as ws, w3_run_cell as rc, w3_mixed as wm

def is_indep(words,d):
    W=np.asarray(words)
    # check pairwise via hash: for each w check all coords diffs <=1 ... use brute for sample? full O(n^2) too big;
    # quick check: compare all pairs via K=1 (C7 = distance>=2 required in some coord)
    # sample-based check
    rng=np.random.default_rng(0)
    for _ in range(2000):
        i,j=rng.integers(0,len(W),size=2)
        if i==j: continue
        df=np.abs(W[i]-W[j]); df=np.minimum(df,7-df)
        if np.all(df<=1): return False
    return True

# alt code 1: witness_wa_d6_func_1109
w1=[tuple(map(int,ln.split())) for ln in open('/home/callard/shannon/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt') if ln.strip()]
print('w1',len(w1),'indep?(sampled)',is_indep(w1,6))
# alt code 2: product of 33 code with itself
w33=ws.load_words()[3]
w2=[a+b for a in w33 for b in w33]
print('w2',len(w2),'indep?(sampled)',is_indep(w2,6))

best=0; bp=None
t0=time.time()
for name,code in [('wa',w1),('prod33',w2)]:
    C=np.array(code)
    for ci in range(20):
        if time.time()-t0>520: break
        p0=ws.blurred_init(C,6,3,ci,blur=0.04)
        p,E,kkt=ws.local_solve(p0,6,3)
        v=1/E
        if v>best: best=v; bp=p; print(name,ci,'new best',v,flush=True)
print('alt-code best',best,'time',time.time()-t0)
old=rc.load_cell(6,3); oldv=1/wm.energy(old,6,3)
if bp is not None and best>oldv: rc.save_cell(6,3,best,bp); print('saved')
