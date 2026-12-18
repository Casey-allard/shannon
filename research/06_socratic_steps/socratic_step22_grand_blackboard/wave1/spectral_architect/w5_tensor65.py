import numpy as np
import w3_run_cell as rc, w3_search as ws, w3_mixed as wm
p=rc.tensor_init(6,5,5,5,1,0)
print('init psi',1/wm.energy(p,6,5))
p2,E,kkt=ws.local_solve(p,6,5)
print('local psi',1/E,'kkt',kkt)
old=rc.load_cell(6,5); print('old',1/wm.energy(old,6,5))
if 1/E>1/wm.energy(old,6,5): rc.save_cell(6,5,1/E,p2); print('saved')
# also try tensor (5,5)+(1,0) variants orientations? tried important one.
