import numpy as np
import w3_run_cell as rc, w3_search as ws, w3_mixed as wm
# (6,0) = theta^6 (uniform optimal? verify: min p^T L^{otimes d} p = theta^{-d})
p=np.ones(7**6)/7**6; print('(6,0) uniform energy',wm.energy(p,6,0),'psi',1/wm.energy(p,6,0),'theta^6',wm.TH**6)
rc.save_cell(6,0,wm.TH**6,p)
# (6,5) blur search via run_cell
