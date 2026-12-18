import json, math
import numpy as np
P='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_graph_results.json'
d=json.load(open(P))['triv']
D=np.array(d['D'],float); Pm=np.array(d['P'],float); w0=np.array(d['weights'],float)
s=0.3887395330; dE=1
print('D',D)
print('P shape',Pm.shape)
print('weights',w0)
def lam(w,P=Pm):
    # try both orientations
    return min(np.sum(P[:,nu]*w/w[nu]) for nu in range(len(w)))
def Deff(w,D=D):
    return w.sum()**2/(np.sum(w**2/D))
def B(w):
    l=lam(w); return (1-s)/(dE*(l-s))*Deff(w), l
print('claimed best',d['best'],'from w:',B(w0))
# brute random positive w search
rng=np.random.default_rng(0); best=(1e9,None)
for t in range(200000):
    w=np.exp(rng.normal(scale=2.5,size=10))  # lognormal
    l=lam(w)
    if l<=s: continue
    b=(1-s)/(dE*(l-s))*Deff(w)
    if b<best[0]: best=(b,w.copy())
print('random lognormal best',best[0])
# try w=D (perron)
print('w=D bound', B(D))
