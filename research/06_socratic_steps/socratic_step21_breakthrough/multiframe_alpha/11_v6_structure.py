import numpy as np, itertools
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
A=np.load(R+'/results/adj_K6.npy'); n=A.shape[0]
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); code={tuple(r):i for i,r in enumerate(P.tolist())}
U5=np.loadtxt(T+'/frames/U_lowe_K5.txt',dtype=np.int64); U5i=np.array(sorted(code[tuple(r)] for r in U5.tolist()))
V6=np.array(sorted(set(range(n))-set(U5i.tolist())))
N6=[set(np.nonzero(A[v])[0].tolist()) for v in V6]
# distinct neighborhoods
uniq={frozenset(s) for s in N6}; print('V6',len(V6),'distinct N in U5',len(uniq))
# how many distinct sizes
print('size hist', np.bincount([len(s) for s in N6]).tolist())
# dominance: N(a) subset N(b), a!=b -> remove b
dom=0; removed=set()
for i in range(len(V6)):
    if i in removed: continue
    for j in range(len(V6)):
        if i==j or j in removed: continue
        if N6[i] <= N6[j]: removed.add(j); dom+=1
print('V6 domination removals:',dom,'remaining',len(V6)-len(removed))
# twins
from collections import defaultdict
d=defaultdict(list)
for i,s in enumerate(N6): d[frozenset(s)].append(i)
print('twin classes>1:',sum(1 for v in d.values() if len(v)>1), 'max', max(len(v) for v in d.values()))