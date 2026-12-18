import json, numpy as np, itertools, collections
d=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json'))
V=[tuple(x) for x in d['vertices']]; print('size',len(V),'unique',len(set(V)))
w=np.exp(2j*np.pi/7)
# check independent
def bad(a,b):
    return all((x-y)%7 in (0,1,6) for x,y in zip(a,b))
cnt=0
for i in range(len(V)):
    for j in range(i+1,len(V)):
        if bad(V[i],V[j]): cnt+=1
print('conflicting pairs',cnt)
labs=list(itertools.product(range(7),repeat=3))
F=np.array([[w**sum(l*x for l,x in zip(lab,v)) for v in V] for lab in labs])
ab=np.abs(F); ab[0]=0
order=np.argsort(-ab.max(axis=1))[:12]
for i in map(int,order[:12]): print(labs[i], round(float(ab[i])/33,4))
print('max bias',ab.max()/33)
# orbit class under signed coordinate permutations of | entries |
def canon(lab):
    return tuple(sorted(abs(x) if x<=3 else 7-x for x in lab))
print('top canon',canon(labs[order[0]]))
# count ties
print('ties', int((ab>0.999*ab.max()).sum()))