import numpy as np, time
import w3_search as ws, w3_mixed as wm
words=ws.load_words()
print({d:len(v) for d,v in words.items()})
for (d,k,ci) in [(4,2,0),(5,4,0),(6,3,0)]:
    t0=time.time()
    p0=ws.blurred_init(np.array(words[d]),d,k,ci,blur=0.04)
    t1=time.time()
    p=ws.polish(p0,d,k,max_iter=200)
    t2=time.time()
    E=wm.energy(p,d,k)
    print("d,k",d,k,"init time",round(t1-t0,2),"polish200",round(t2-t1,2),"psi after200",1/E)
