import numpy as np
import w3_search as ws, w3_mixed as wm, w3_run_cell as rc
words=ws.load_words()
for d in [4,5,6]:
    coords=np.asarray(words[d])
    p0=ws.coords_to_p(coords,d)   # uniform on max IS code
    p,E,kkt=ws.local_solve(p0,d,d)
    print('d',d,'(d,d) psi %.6f'%(1/E),'kkt %.2e'%kkt, 'vs alpha lower', {4:108,5:367,6:1109}[d])
    rc.save_cell(d,d,1/E,p)
