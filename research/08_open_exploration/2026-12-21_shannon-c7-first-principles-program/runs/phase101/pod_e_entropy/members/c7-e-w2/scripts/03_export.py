#!/usr/bin/env python3
"""Export greedy-basis coordinate pair instance for C++ search/BnB."""
from pathlib import Path
import json, numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
for name in ['n21','n24new','n30new']:
    P=np.load(OUT/f'pairs_{name}.npz'); G=np.load(OUT/f'greedy_{name}.npz')
    v=(G['Z'].astype(np.int64)[P['pair_rows']])%7
    w=P['w'].astype(np.int64); q=P['q']
    d=v.shape[1]; M=len(q)
    with open(OUT/f'inst_{name}.txt','w') as f:
        f.write(f'{d} {M}\n')
        for i in range(M):
            f.write(str(int(w[i]))+' '+'%.17g'%float(q[i])+' '+' '.join(map(str,v[i].tolist()))+'\n')
    print(name,d,M,'qsum',float(q.sum()),'written',flush=True)
