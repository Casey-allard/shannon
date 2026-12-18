#!/usr/bin/env python3
import numpy as np, json, itertools
D='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/'
codes=[tuple(map(int,l.split())) for l in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt') if l.strip()]
TH=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
w=np.exp(2j*np.pi/7)
chars=np.array([[w**((a*(i//7)+b*(i%7))%7) for i in range(49)] for a in range(7) for b in range(7)])
Ms=[]
for C in codes:
    v=np.zeros(49); v[list(C)]=1
    F=np.abs(chars@v); Ms.append(F[1:].max()/10)
Ms=np.array(Ms)
rall=np.load(D+'r_all980.npy'); supp=(rall>0).sum(1)
# epsilon
lam=np.array([1+2*(1/(2*np.cos(np.pi/7)))*np.cos(2*np.pi*k/7) for k in range(7)])
lam0=lam[0]; Dv=lam/lam0
eps=np.zeros(980)
for i,C in enumerate(codes):
    arr=np.zeros((7,7)); 
    for c in C: arr[c//7,c%7]=1
    F=np.fft.fft2(arr); p=np.abs(F)**2
    idx=np.indices((7,7)); Z=((idx[0]==3)|(idx[0]==4)|(idx[1]==3)|(idx[1]==4)); Z[0,0]=True
    eps[i]=p[~Z].sum()/(49*10)
print('bias values/counts:',dict(zip(*[x.tolist() for x in np.unique(np.round(Ms,4),return_counts=True)])))
print('eps values/counts:',dict(zip(*[x.tolist() for x in np.unique(np.round(eps,5),return_counts=True)])))
print('supp counts:',dict(zip(*[x.tolist() for x in np.unique(supp,return_counts=True)])))
print('corr bias eps',np.corrcoef(Ms,eps)[0,1])
# crosstab
import collections
ct=collections.Counter(zip(np.round(Ms,4).tolist(),np.round(eps,5).tolist(),supp.tolist()))
for k,v in sorted(ct.items()): print(k,v)
json.dump(dict(bias=Ms.tolist(),eps=eps.tolist(),supp=supp.tolist()), open(D+'final980_stats.json','w'))
