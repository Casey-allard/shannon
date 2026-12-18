import numpy as np
def load(p): return np.array([list(map(int,l.split())) for l in open(p) if l.strip()],dtype=np.int16)
V7=load('/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt')
V6=load('/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt')
u=np.array([0,0,0,0,0,1,2]); print('d7 occ', np.bincount((V7@u)%7,minlength=7))
u6=np.array([1,6,1,6,0,6]); print('d6 occ', np.bincount((V6@u6)%7,minlength=7))
# d7: check if witness has structure in last 2 coords: counts by (x6,x7)
from collections import Counter
c=Counter(map(tuple,V7[:,5:].tolist())); print('d7 last2 distinct',len(c),'top',c.most_common(12))
c6=Counter(map(tuple,V6.tolist())); print('d6 distinct tuples',len(c6))
# random controls for d=6,7 via occupancy expectation
print('d6 random mean std',1109/7, (1109*(1/7)*(6/7))**0.5)
print('d7 random mean std',3686/7, (3686*(1/7)*(6/7))**0.5)
