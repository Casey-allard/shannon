import json, numpy as np, itertools
d=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json'))
V=[tuple(x) for x in d['vertices']]
w=np.exp(2j*np.pi/7)
labs=list(itertools.product(range(7),repeat=3))
F=np.array([[w**int(sum(l*x for l,x in zip(lab,v))) % 7 if False else w**(sum(l*x for l,x in zip(lab,v))%7) for v in V] for lab in labs])
ab=np.abs(F); ab[0]=0
mx=ab.max(axis=1)
idx=np.argsort(-mx)[:15]
for i in idx: print(labs[int(i)], round(float(mx[i]/33),4))
print('max bias',mx.max()/33)
def canon(lab): return tuple(sorted(min(x,7-x) for x in lab))
print('top canon',canon(labs[int(idx[0])]))
print('ties',int((mx>0.999*mx.max()).sum()))
h=np.bincount([canon(l) for l in labs],minlength=1)
from collections import Counter
print(Counter(canon(l) for l in labs))