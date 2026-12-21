import numpy as np, json
V=np.load('verts_C7.npy'); V[np.abs(V)<1e-12]=0
w=float(np.load('w_C7.npy')[0]); b=V[13]
y=b/w
qv=np.load('qverts_C7.npy'); mis=json.load(open('facets_C7.json'))['mis'] if False else None
import json
mis=json.load(open('facets_C7.json'))['mis']
print('w',w,'b',b,'y',y)
print('tight MIS (sum=1):')
for IS in mis:
    s=sum(b[v] for v in IS)
    if abs(s-1)<1e-8: print(' ',IS,s)
print('tight QSTAB verts q·y=1 (nonzero):')
for q in qv:
    if np.linalg.norm(q)<1e-12: continue
    val=float(q@y)
    if abs(val-1)<1e-8: print(' ',np.round(q,6),val)
print('all qverts with nonzero entries:')
for q in qv:
    if np.linalg.norm(q)>1e-12:
        print(' ',np.round(q,6))
