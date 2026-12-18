import numpy as np, json, math
import w3_search as ws, w3_run_cell as rc, w3_mixed as wm
words=ws.load_words()
# (2,0),(2,1),(3,0),(3,1),(3,2): use blur inits (d=2: k=1 combos 2; d=3: k=1,2 combos 3)
for (d,k) in [(2,0),(2,1),(3,0),(3,1),(3,2)]:
    import itertools
    combos=list(itertools.combinations(range(d),k)); best=0; bp=None
    for ci in range(len(combos)):
        p0=ws.blurred_init(np.array(words[d]),d,k,ci,blur=0.04)
        p,E,kkt=ws.local_solve(p0,d,k)
        if 1/E>best: best=1/E; bp=p
    rc.save_cell(d,k,best,bp)
    print(d,k,'psi %.9f'%best,'root %.9f'%best**(1.0/d))
