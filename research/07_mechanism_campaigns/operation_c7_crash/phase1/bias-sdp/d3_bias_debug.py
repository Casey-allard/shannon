import json, numpy as np, itertools
d=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json'))
V=[tuple(int(t) for t in x) for x in d['vertices']]
w=np.exp(2j*np.pi/7)
labs=list(itertools.product(range(7),repeat=3))
S=np.array([[sum(w**(sum(l*x for l,x in zip(lab,v))%7) for v in V) for lab in labs]])
print('shape',S.shape)
print('S0',S[0,0], '|S0|',abs(S[0,0]))
print('parseval', (abs(S)**2).sum(), 343*33)
print('max off', np.abs(S[0,1:]).max(), 'argmax', np.argmax(np.abs(S[0,1:])), labs[int(np.argmax(np.abs(S[0,1:])))+1])
print('min off', np.abs(S[0,1:]).min())
print('hist top', np.sort(np.abs(S[0,1:]))[-5:])