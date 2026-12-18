#!/usr/bin/env python3
import numpy as np
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
A=np.load(R+'/results/adj_K6.npy')
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64)
code={tuple(r):i for i,r in enumerate(P.tolist())}
for nm,p in [('K5mis',T+'/m2/alpha_U_lowe_K5_mis.txt'),('I_tandon',T+'/data/I_tandon.txt'),('X_tandon',T+'/data/X_tandon.txt')]:
    Q=np.loadtxt(p,dtype=np.int64); idx=np.array([code[tuple(r)] for r in Q.tolist()])
    S=set(idx.tolist()); cnt=A[:,idx].sum(1)
    ones=np.nonzero(cnt==1)[0]
    print(nm,'cnt1 vertices:',len(ones))
    for u in ones:
        nb=np.nonzero(A[u,idx])[0][0]; print('  u',u,P[u].tolist(),'blocks on',idx[nb],P[idx[nb]].tolist())
    # pairs among cnt1 sharing blocker and nonadjacent
    for i in range(len(ones)):
        for j in range(i+1,len(ones)):
            u,v=ones[i],ones[j]
            bu=np.nonzero(A[u,idx])[0][0]; bv=np.nonzero(A[v,idx])[0][0]
            if bu==bv: print('   pair share blocker',bu,'nonadj?',not A[u,v])
    # 2-for-3 check: vertices cnt2 whose blocker pair subsets overlap
    twos=np.nonzero(cnt==2)[0]
    from collections import defaultdict
    d=defaultdict(list)
    for u in twos:
        bl=tuple(np.nonzero(A[u,idx])[0].tolist()); d[bl].append(int(u))
    print('   cnt2 groups with same blocker pair:', sum(1 for v in d.values() if len(v)>1), 'max group', max(len(v) for v in d.values()) if d else 0)