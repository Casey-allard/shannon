import numpy as np
th=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7)); c=1/(2*np.cos(np.pi/7))
lam=np.array([1+2*c*np.cos(2*np.pi*k/7) for k in range(7)])
def stats(d, rows):
  arr=np.zeros((7,)*d); 
  for row in rows: arr[tuple(row)]=1.0
  F=np.fft.fftn(arr); p=np.abs(F)**2; M=len(rows)
  idx=np.indices((7,)*d); Z=np.zeros((7,)*d,bool)
  for ax in range(d): Z |= (idx[ax]==3)|(idx[ax]==4)
  Z0=Z.copy(); Z0[(0,)*d]=True
  L=np.ones((7,)*d)
  for ax in range(d):
    sh=[1]*d; sh[ax]=7; L=L*lam.reshape(sh)
  eps=p[~Z0].sum()/(7**d*M); Q=(L[~Z0]*p[~Z0]).sum()/(7**d*M)
  return round(float(eps),5), round(float(Q),5), round(float(1-M/th**d),5), round(float(Q/eps),4)
base='/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/'
for d,f in [(4,'seed_d4_108.txt'),(5,'seed_d5_367.txt'),(6,'seed_d6_1109.txt'),(7,'seed_d7_3686.txt')]:
  rows=[list(map(int,l.split())) for l in open(base+f) if l.strip()]
  print('seed',d,stats(d,rows))
for path,d in [('/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt',6),('/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt',7)]:
  rows=[list(map(int,l.split())) for l in open(path) if l.strip()]; print(d, stats(d,rows))
lines=open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').read().split('\n')
sets=[list(map(int,l.split())) for l in lines if l.strip()]
es=[stats(2,[(i//7,i%7) for i in s]) for s in sets]
import collections
print('d2 eps distinct', len(set(e[0] for e in es)), min(e[0] for e in es), max(e[0] for e in es), sum(e[0] for e in es)/len(es))
# d=1 calibration: max indep set {0,2,4}
print('d1 {0,2,4}', stats(1,[(0,),(2,),(4,)]))
print('d1 {0,1,3}', stats(1,[(0,),(1,),(3,)]))