import numpy as np, time
import w3_search as ws, w3_mixed as wm
words=ws.load_words()
t0=time.time()
p0=ws.blurred_init(np.array(words[6]),6,3,0,blur=0.04)
print('init done',time.time()-t0,'sum',p0.sum())
t0=time.time(); p,E,kkt=ws.local_solve(p0,6,3); print('local_solve time',round(time.time()-t0,1),'psi',1/E,'kkt',kkt,'supp',int((p>1e-8).sum()))
