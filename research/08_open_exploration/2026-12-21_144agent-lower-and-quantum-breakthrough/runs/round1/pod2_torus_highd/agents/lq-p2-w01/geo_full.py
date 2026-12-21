import sys, time, json
import numpy as np
sys.path.insert(0,'.')
from cyclic_search import f_values, threshold
t0=time.time(); out=[]
Ms=list(range(368,526))
for M in Ms:
    qs=np.arange(0,M,dtype=np.int64)
    q2=qs*qs%M; q3=q2*qs%M; q4=q3*qs%M
    Q=np.stack([np.ones(M,dtype=np.int64), qs, q2, q3, q4],axis=1)
    f=f_values(Q,M)
    g=np.gcd.reduce(Q,axis=1); g=np.gcd(g,M)
    ok=(g==1)
    if ok.any():
        idx=np.nonzero(ok)[0]; i=idx[np.argmax(f[idx])]
        th=threshold(M)
        out.append((float(f[i])/M,M,int(qs[i]),int(f[i]),th,[int(x) for x in Q[i]],bool(f[i]>=th)))
out.sort(reverse=True)
print('time',time.time()-t0)
for x in out[:20]: print(round(x[0],5),'M',x[1],'q',x[2],'f',x[3],'th',x[4],'ok',x[6],'c',x[5])
print('any ok:', [x for x in out if x[6]][:5])
with open('geo_full_result.json','w') as fh: json.dump(out[:60],fh,indent=1)
