import sys, time, itertools, json
sys.path.insert(0,'scripts')
import numpy as np
import n18_lib as L
K = np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
ALL = np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16)  # 117649 x 6 all column vectors
print('ALL',ALL.shape)
t=time.time()
V = (L._CO.astype(np.int16) @ K.astype(np.int16)) % 7
H = (V==3)|(V==4); cnt=H.sum(axis=1)
t=time.time()
tot_adm=0
cs=[]
for j in range(18):
    Aj = L._CO[(cnt==0)|((cnt==1)&H[:,j])]
    # compute Aj @ ALL.T mod 7 in chunks
    badmask = np.zeros(len(ALL), dtype=bool)
    for s in range(0,len(Aj),20):
        block=Aj[s:s+20].astype(np.int16)
        W = (block @ ALL.T) % 7
        badmask |= np.any(~((W==3)|(W==4)), axis=0)
    adm = ALL[~badmask]
    cs.append(len(adm))
    tot_adm += len(adm)
    print(j, 'Aj', len(Aj), 'admissible v', len(adm))
print('total admissible v', tot_adm, 'time', time.time()-t)
