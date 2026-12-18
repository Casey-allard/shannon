import numpy as np, json
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
A=np.load(R+'/results/adj_K6.npy'); P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64)
code={tuple(r):i for i,r in enumerate(P.tolist())}
U5=np.loadtxt(T+'/frames/U_lowe_K5.txt',dtype=np.int64); U5i={code[tuple(r)] for r in U5.tolist()}
V6=[i for i in range(len(P)) if i not in U5i]; print('V6 size',len(V6))
for nm,p in [('K5mis',T+'/m2/alpha_U_lowe_K5_mis.txt'),('I_tandon',T+'/data/I_tandon.txt'),('X_tandon',T+'/data/X_tandon.txt')]:
    Q=np.loadtxt(p,dtype=np.int64); idx=np.array([code[tuple(r)] for r in Q.tolist()])
    cnt=A[:,idx].sum(1)
    from collections import Counter
    c=Counter(cnt[V6].tolist()); print(nm,'V6 cnt dist',dict(sorted(c.items())))
    print('  min',cnt[V6].min(),'num<=3',sum(1 for v in V6 if cnt[v]<=3), 'argmin', P[V6[int(np.argmin(cnt[V6]))]].tolist())
    # also cnt for U5\S and for V6: within V6 is there adjacency? (frames independent)
    print('  edges inside V6:', int(A[np.ix_(V6,V6)].sum()//2))