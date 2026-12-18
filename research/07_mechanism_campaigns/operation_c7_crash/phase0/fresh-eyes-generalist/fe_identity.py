import numpy as np
th=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
c=1/(2*np.cos(np.pi/7))
lam=np.array([1+2*c*np.cos(2*np.pi*k/7) for k in range(7)])
print('theta',th,'lam',lam, '7/lam0',7/lam[0])
def check(d, rows):
  arr=np.zeros((7,)*d); 
  for row in rows: arr[tuple(row)]=1.0
  F=np.fft.fftn(arr); p=np.abs(F)**2; M=len(rows)
  idx=np.indices((7,)*d); inZ=np.zeros((7,)*d,bool)
  for ax in range(d): inZ |= (idx[ax]==3)|(idx[ax]==4)
  L=np.ones((7,)*d)
  for ax in range(d):
    sh=[1]*d; sh[ax]=7; L=L*lam.reshape(sh)
  W=(L[~inZ]*p[~inZ]).sum()/(7**d*M)
  eps=p[~inZ].sum()/(7**d*M)
  return round(float(th**d-M),6), round(float(th**d*W),6), round(float(eps),5), round(float(W/eps),4)
base='/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/'
for d,f in [(4,'seed_d4_108.txt'),(5,'seed_d5_367.txt'),(6,'seed_d6_1109.txt'),(7,'seed_d7_3686.txt')]:
  rows=[list(map(int,l.split())) for l in open(base+f) if l.strip()]
  print(d, check(d,rows))
lines=open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').read().split('\n')
sets=[list(map(int,l.split())) for l in lines if l.strip()]
import random
for s in sets[:4]:
  print(2, check(2,[(i//7,i%7) for i in s]))