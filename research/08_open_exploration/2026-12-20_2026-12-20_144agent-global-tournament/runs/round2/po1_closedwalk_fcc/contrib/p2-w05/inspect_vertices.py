import numpy as np
from collections import Counter
for name in ['C5','C7','Cbar7','P6','C9','Pet']:
    V=np.load(f'verts_{name}.npy'); w=np.load(f'w_{name}.npy')
    V[np.abs(V)<1e-9]=0
    print('=====',name,'n=',len(w),'nverts',len(V),'w=',[round(float(x),6) for x in w])
    rows=[]
    for v in V:
        idx=[int(i) for i in range(len(v)) if v[i]>1e-9]
        vals=[round(float(v[i]),5) for i in idx]
        norms=[round(float(v[i]/w[i]),6) for i in idx]
        rows.append((tuple(idx),vals,norms))
    print(' support size counts',Counter(len(r[0]) for r in rows))
    for idx,vals,norms in rows[:15]:
        print('   ',idx,vals,'norm_to_w',norms)
