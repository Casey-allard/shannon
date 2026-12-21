import json, numpy as np
from pathlib import Path
CAM=None; HERE=Path(__file__).resolve().parent
for q in HERE.parents:
    if (q/'runs/phase9').is_dir(): CAM=q; break
D=json.load(open(CAM/'runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json'))
for o in D:
    if abs(o['s']-.56)>1e-9 and abs(o['s']-.6)>1e-9: continue
    p=np.array(o['p']); P=p.reshape(7,7)
    print('\ns',o['s'],'m',o['m'])
    print('P symmetric?',np.max(np.abs(P-P.T)))
    print('rank',np.linalg.matrix_rank(P, tol=1e-8),'sv',np.round(np.linalg.svd(P,compute_uv=False),6))
    # unique weights
    w=np.round(P,9); vals,counts=np.unique(w[w>0],return_counts=True)
    print('unique positive weights',len(vals),list(zip(np.round(vals,6),counts))[:20])
    # support rows
    print('support matrix:'); 
    for i in range(7):
        print(' '.join('#' if P[i,j]>1e-9 else '.' for j in range(7)))
