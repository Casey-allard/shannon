import numpy as np, itertools, json
lines=open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').read().split('\n')
sets=[tuple(map(int,l.split())) for l in lines if l.strip()]
print(len(sets))
w=np.exp(2j*np.pi/7)
# character table for Z7^2
chars=[]
for a in range(7):
  for b in range(7):
    chars.append(np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)]))
chars=np.array(chars)
ms=[]; es=[]; hyps=[]; nspike=[]
for s in sets:
  v=np.zeros(49); v[list(s)]=1.0
  F=chars@v
  ab=np.abs(F)
  m=ab[1:].max()/10.0
  ms.append(m)
  es.append((ab**4).sum()/7**2/10000.0)
  nspike.append(int((ab[1:]>0.999*ab[1:].max()).sum()))
ms=np.array(ms); es=np.array(es)
print('m: min %.4f max %.4f mean %.4f'%(ms.min(),ms.max(),ms.mean()))
print('m hist', np.round(np.quantile(ms,[0,0.05,0.25,0.5,0.75,0.95,1]),4))
print('E: min %.3f max %.3f mean %.3f'%(es.min(),es.max(),es.mean()))
print('nspike hist', {k:nspike.count(k) for k in set(nspike)})
# number of distinct max-bias characters per code (mod sign)
for i,s in enumerate(sets[:5]): print(s, 'm=%.4f'%ms[i])
# check: hyperplane concentration (max fractional line) for all
# for each primitive ell in PG(1,7): 8 directions (a,b) up to scalar
dirs=[]
for a,b in itertools.product(range(7),repeat=2):
  if (a,b)==(0,0): continue
  # canonical representative: first nonzero entry =1
  if a!=0:
    if a!=1: continue
  else:
    if b!=1: continue
  dirs.append((a,b))
print('dirs',len(dirs))
hmax=[]
for s in sets:
  best=0
  for a,b in dirs:
    cnt=np.zeros(7,int)
    for i in s: cnt[(a*(i//7)+b*(i%7))%7]+=1
    best=max(best,cnt.max())
  hmax.append(best)
import collections
print('hyperplane max hist', dict(collections.Counter(hmax)))
print('corr m vs hmax', np.corrcoef(ms,hmax)[0,1])