import numpy as np, itertools, collections, json
w=np.exp(2j*np.pi/7)
lines=open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').read().split('\n')
sets=[tuple(map(int,l.split())) for l in lines if l.strip()]
chars=[]; labels=[]
for a in range(7):
  for b in range(7):
    labels.append((a,b)); chars.append(np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)]))
chars=np.array(chars)
ms=[]; profs=collections.Counter(); tops=collections.Counter()
for s in sets:
  v=np.zeros(49); v[list(s)]=1
  F=chars@v; ab=np.abs(F); ab[0]=0
  im=ab.argmax(); a,b=labels[im]; ms.append(ab[im]/10)
  cnt=np.zeros(7,int)
  for i in s: cnt[(a*(i//7)+b*(i%7))%7]+=1
  profs[tuple(sorted(cnt.tolist(),reverse=True))]+=1
  # canonical direction (a,b) mod sign
  tops[(a,b)]+=1
print('m counts', dict(collections.Counter(np.round(ms,4))))
print('top profiles', profs.most_common(20))
print('num top dirs', len(tops), list(tops.items())[:12])
# relation to additive decomposition (sumset size)
ss=[]
G=set(range(49))
for s in sets:
  S=set(s); sm=set()
  for x in S:
    for y in S:
      sm.add(((x//7+y//7)%7)*7+(x%7+y%7)%7)
  ss.append(len(sm))
print('sumset sizes', collections.Counter(ss))
import numpy as np
print('corr m vs sumset', np.corrcoef(ms,ss)[0,1])
for v in set(np.round(ms,4)):
  print(v, 'sumset', collections.Counter(np.array(ss)[np.round(ms,4)==v].tolist()))