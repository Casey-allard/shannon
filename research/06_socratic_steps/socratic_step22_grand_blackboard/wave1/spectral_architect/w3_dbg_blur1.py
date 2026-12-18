import numpy as np
import w3_search as ws, w3_mixed as wm
words=ws.load_words()
p0=ws.blurred_init(np.array(words[5]),5,4,1)
p=ws.polish(p0,5,4,max_iter=2500)
E=wm.energy(p,5,4)
print('my polish only from pidx1:',1/E)
r=ws.kkt_polish(p,5,4)
print('after kkt_polish:', None if r is None else (1/r[1], r[2]))
p2,E2,kkt=ws.local_solve(p0,5,4)
print('local_solve:',1/E2)
