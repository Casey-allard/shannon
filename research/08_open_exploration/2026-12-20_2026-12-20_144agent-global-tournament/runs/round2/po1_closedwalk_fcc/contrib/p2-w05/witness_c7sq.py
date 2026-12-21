import numpy as np, json
from closure_scan import scan_pair, ADJ
r=scan_pair('C7','C7',verbose=False)
print('best',repr(r['max_weight']),'argmax',r['argmax'])
VG=np.load('verts_C7.npy'); VH=VG.copy()
VG[np.abs(VG)<1e-12]=0; VH[np.abs(VH)<1e-12]=0
bi=r['argmax']['b_index']; ci=r['argmax']['c_index']
b=VG[bi]; c=VH[ci]
I=[tuple(x) for x in r['argmax']['independent_set']]
print('b=',repr(b),'sum',b.sum(),'min',b.min())
print('c=',repr(c),'sum',c.sum(),'min',c.min())
print('I=',I,'size',len(I))
val=sum(b[u]*c[v] for u,v in I)
print('exact recomputed weight',repr(val))
w=np.load('w_C7.npy')[0]
print('w_C7',repr(w))
print('b/w=',b/w)
print('c/w=',c/w)
# verify independent set in C7 strong C7
A=ADJ['C7']; n=7
bad=[]
for ii in range(len(I)):
    for jj in range(ii+1,len(I)):
        u,v=I[ii]; up,vp=I[jj]
        adj=((u==up or A[u,up]) and (v==vp or A[v,vp]))
        if adj: bad.append((I[ii],I[jj]))
print('adjacent pairs in I:',bad)
# membership checks for b,c in C(C7): STAB independent sets and QSTAB vertices
tmp=np.load('qverts_C7.npy')
mis=json.load(open('facets_C7.json'))['mis']
for label,vec in [('b',b),('c',c)]:
    print(label,'max over MIS sums',max(sum(vec[v] for v in IS) for IS in mis))
    print(label,'max over QSTAB vertices q·(vec/w)',max(float(q@(vec/w)) for q in tmp))
