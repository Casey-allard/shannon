import numpy as np, time
import w3_search as ws, w3_mixed as wm
rng=np.random.default_rng(1)
words=ws.load_words()
d,k=3,2
t0=time.time(); best=0.0
# blurred inits from 33-code all axis combos
for ci in range(3):
    p0=ws.blurred_init(np.array(words[3]),d,k,ci,blur=0.04)
    p,E,kkt=ws.local_solve(p0,d,k)
    if 1/E>best: best=1/E
    print("blur ci",ci,"psi",1/E,"kkt",kkt)
# sparse inits
for m in [20,30,35,40,50,60]:
    b=0
    for t in range(50):
        p0=ws.sparse_init(d,m,rng)
        p,E,kkt=ws.local_solve(p0,d,k)
        if 1/E>b: b=1/E
    print("sparse m",m,"best",b)
    if b>best: best=b
print("best total",best,"expected",33.317667207394095,"time",time.time()-t0)
