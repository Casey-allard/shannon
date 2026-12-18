import json, numpy as np, itertools
from collections import Counter
d=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json'))
V=[tuple(int(t) for t in x) for x in d['vertices']]
w=np.exp(2j*np.pi/7)
labs=list(itertools.product(range(7),repeat=3))
S=np.array([sum(w**(sum(l*x for l,x in zip(lab,v))%7) for v in V) for lab in labs])
ab=np.abs(S); ab[0]=0
mx=ab.max(); print('max bias',mx/33, '|S|max', mx)
idx=np.argsort(-ab)[:15]
for i in idx: print(labs[int(i)], round(float(ab[int(i)]/33),4))
print('ties',int((ab>0.999*mx).sum()))
def canon(lab): return tuple(sorted(min(x,7-x) for x in lab))
print('top canon',canon(labs[int(idx[0])]))
print(Counter(canon(lab) for lab in labs))
print('spectrum quantiles', np.round(np.quantile(ab,[0,.25,.5,.75,.9,.99,1])/33,4))