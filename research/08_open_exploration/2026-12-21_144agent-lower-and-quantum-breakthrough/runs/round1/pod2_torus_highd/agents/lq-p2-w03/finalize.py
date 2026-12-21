#!/usr/bin/env python3
"""Final re-evaluation + exact conflict demonstration for best lattice found."""
import json, hashlib, sys
from fractions import Fraction
import numpy as np
sys.path.insert(0, '/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod2_torus_highd/tools')
from pod2_exact import verify_torus, check_bound, sha256_file

r=json.load(open('hill_B_result.json'))
B=np.array(r['B'],dtype=np.int64)
d=int(round(float(np.linalg.det(B.astype(float)))))
M=abs(d)
C=np.rint(d*np.linalg.inv(B.astype(float))).astype(np.int64)
assert np.array_equal(B@C,d*np.eye(7,dtype=np.int64))
if d<0: C=-C
# enumerate R = image(C mod M) via HNF reps
from genB import col_hnf_lower_simple
H=col_hnf_lower_simple(B)
diag=[abs(int(H[i,i])) for i in range(7)]
arr=np.zeros((1,7),dtype=np.int64)
for j in range(7):
    dj=diag[j]
    if dj==1: continue
    t=np.arange(dj,dtype=np.int64)
    term=t.reshape(1,dj,1)*C[:,j].reshape(1,1,7)
    arr=(arr[:,None,:]+term)%M
    arr=arr.reshape(-1,7)
assert len(arr)==M and len(np.unique(arr,axis=0))==M
cyc=np.minimum(arr,M-arr); mx=cyc.max(axis=1); z=(arr==0).all(axis=1); mx[z]=M
mincyc=int(mx.min()); imin=int(mx.argmin())
t=(2*M+6)//7
out={
 'kind':'best_general_lattice_d7',
 'B':B.tolist(),'det':d,'M':M,'mincyc':mincyc,'t_required':t,
 'rmin7':7.0*mincyc/M,'ok':bool(7*mincyc>=2*M),
 'worst_r':[int(x) for x in arr[imin]],
 'check_bound_3904':check_bound(M,7),
 'note':'NOT a valid packing: rmin7=7*mincyc/M < 2, i.e. 7*mincyc < 2M. Stored as best exact lattice found.'
}
# sha256 of canonical B JSON
out['B_sha256']=hashlib.sha256(json.dumps(B.tolist(),separators=(',',':')).encode()).hexdigest()
json.dump(out,open('best_lattice.json','w'),indent=1)
print('BEST',json.dumps({k:v for k,v in out.items() if k!='check_bound_3904'}))
# Build exact rational torus points x = (7/2) * r / M in [0,7/2)
pts=[]
for rr in arr:
    pts.append([str(Fraction(7*int(x),2*M)) for x in rr])
print('n_points',len(pts),'dims',len(pts[0]))
v=verify_torus(pts,7,need_min_sep=True)
print('verify_torus on best lattice points =>',json.dumps(v))
json.dump({'verify_torus_best_lattice':v,'M':M,'mincyc':mincyc,'t':t},open('final_verify_best.json','w'),indent=1)
