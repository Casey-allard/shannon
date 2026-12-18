import numpy as np
w=np.exp(2j*np.pi/7)
def bias(path):
  data=[list(map(int,l.split())) for l in open(path) if l.strip()]
  d=len(data[0]); M=len(data); N=7**d
  arr=np.zeros((7,)*d); 
  for row in data: arr[tuple(row)]=1.0
  F=np.fft.fftn(arr)
  ab=np.abs(F); ab.flat[0]=0
  mx=ab.max(); idx=np.unravel_index(ab.argmax(), ab.shape)
  # second largest distinct excluding negatives
  return d,M,mx/M,idx
base='/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/'
for f in ['seed_d4_108.txt','seed_d5_367.txt','seed_d6_1109.txt','seed_d7_3686.txt']:
  print(bias(base+f))
print(bias('/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt'))
print(bias('/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt'))
# C5^2 optimal code bias (Z_5^2)
w5=np.exp(2j*np.pi/5)
arr=np.zeros((5,5));
for i in range(5): arr[i,(2*i)%5]=1
F=np.fft.fftn(arr); ab=np.abs(F); ab.flat[0]=0; print('C5^2 code bias', ab.max()/5, np.unravel_index(ab.argmax(),ab.shape), 'nonzero count', (ab>1e-9).sum())
# C5^1 2-set
arr=np.zeros(5); arr[[0,1]]=1; F=np.abs(np.fft.fft(arr)); F[0]=0; print('C5 2-set bias', F.max()/2)