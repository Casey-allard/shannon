import sys, time, json
import numpy as np
sys.path.insert(0,'.')
from cyclic_search import f_values, threshold
out=[]
t0=time.time()
Ms=list(range(368,526))
cs=[]; meta=[]
for M in Ms:
    for q in range(2,40):
        c=[1,q,q*q%M,q*q*q%M,pow(q,4,M)]
        cs.append(c); meta.append((M,q))
# also reversed geometric and shifted variants
for M in Ms:
    for q in range(2,40):
        c=[pow(q,4,M),q*q*q%M,q*q%M,q,1]
        cs.append(c); meta.append((M,-q))
for i,(M,q) in enumerate(meta):
    pass
# batch per M
byM={}
for c,(M,q) in zip(cs,meta): byM.setdefault(M,[]).append((c,q))
bestall=[]
for M in Ms:
    arr=np.array([c for c,q in byM[M]],dtype=np.int64)
    f=f_values(arr,M)
    th=threshold(M)
    i=int(np.argmax(f))
    bestall.append((float(f[i])/M, M, byM[M][i][1], int(f[i]), th, [int(x) for x in arr[i]]))
bestall.sort(reverse=True)
print('time',time.time()-t0)
for x in bestall[:15]: print(round(x[0],4),x[1],'q',x[2],'f',x[3],'th',x[4],'c',x[5])
json.dump(bestall[:40],open('geo_test_result.json','w'),indent=1)
