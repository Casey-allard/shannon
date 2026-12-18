import sys, numpy as np, itertools, time
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts')
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
eng=C7FFTWedderburnEngine(3)
N=343; pows=np.array([49,7,1])
coords=eng.coords
# B3 action bn_v on vertex indices
bn=eng.bn_v  # (48, 343)
# k2 weights: enumerate classes +/- d
diff_tab=eng.diff_tab
# enumerate all anchored ordered pairs (d1,d2) distinct nonzero
allidx=np.arange(1,N)
# for k2: type via canonical min over B3: v_bn_min[d]
vmin=eng.v_bn_min
w2={}; keys2=np.unique(vmin[1:])
# map key->index in sorted order: indices 1..16 correspond to sorted keys2
k2idx={int(k):1+i for i,k in enumerate(keys2)}
for d in range(1,N):
    key=int(vmin[d]); i=k2idx[key]; w2[i]=w2.get(i,0)+1
w2v=np.zeros(eng.n_vars); 
for i,w in w2.items(): w2v[i]=w/2.0  # each class counted twice via d and -d
print('w2', w2v[1:17].astype(int), 'sum', w2v.sum())
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/round6/archive_synth/il_n3_y.npy'); c=343*y
print('sum w2*c2 =', w2v@c, 'c1^2=', c[0]**2, 'c1*(c1-1)=', c[0]*(c[0]-1))
# k3 weights: vectorized canonicalization
# represent anchored triple {0,d1,d2}; d1,d2 in 1..342, d1!=d2
t0=time.time()
D1,D2=np.meshgrid(np.arange(1,N), np.arange(1,N), indexing='ij')
m=(D1!=D2); D1=D1[m]; D2=D2[m]
print('n ordered pairs',len(D1))
def canon3(d1,d2):
    # three anchors: 0 (-> {d1,d2}), d1 (-> {-d1, d2-d1}), d2 (-> {-d2, d1-d2})
    neg=lambda a: (-a)%7 if False else None
    # use index arithmetic via coords
    c1=coords[d1]; c2=coords[d2]
    c0=np.zeros_like(c1)
    aset=[(c0,c1,c2),(c1,c0,c2),(c2,c0,c1)]
    best=np.full(len(d1), np.uint64(0xFFFFFFFFFFFFFFFF), dtype=np.uint64)
    for (ca,cb,cc) in aset:
        da=((cb-ca)%7)@pows; db=((cc-ca)%7)@pows
        # apply all g in B3
        # bn maps vertex index; compute via bn[:, da]
        for g in range(bn.shape[0]):
            xa=bn[g,da].astype(np.uint64); xb=bn[g,db].astype(np.uint64)
            lo=np.minimum(xa,xb); hi=np.maximum(xa,xb)
            cand=(lo<<np.uint64(12))|hi
            np.minimum(best,cand,out=best)
    return best
best=canon3(D1,D2)
print('canon time',round(time.time()-t0,1))
keys=np.unique(best); print('n unique k3 keys',len(keys))
# sort all keys including k2 to find global index: k3 indices after 17
# map via searchsorted: global index = 1+16 + pos if keys sorted as in engine (numeric sorted by packed value)
idx=np.searchsorted(keys,best).astype(int)+17
cnt=np.bincount(idx,minlength=eng.n_vars).astype(float)
w3=cnt/6.0
print('w3 sum', w3.sum(), 'should 19437')
print('sum w3*c3 =', w3@c, 'C(34,3)=', 34*33*32/6, ' C(c1,3)', c[0]*(c[0]-1)*(c[0]-2)/6)
print('w3 nonzero orbits', (w3>0).sum())
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/w3.npy', w3)
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/w2.npy', w2v)
# compare c[17:423] pattern vs typical weights
print('c3 stats vs weights: c3 mean', c[17:423].mean(), 'weighted mean', (w3*c).sum()/w3.sum())