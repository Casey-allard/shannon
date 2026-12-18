import numpy as np, json
import importlib.util
spec=importlib.util.spec_from_file_location('h','r3_holo_d2_all.py'); h=importlib.util.module_from_spec(spec); spec.loader.exec_module(h)
c7_3=np.array([[0,1,1],[0,4,2],[0,4,4],[0,6,0],[0,6,5],[1,1,4],[1,1,6],[1,3,0],[1,6,3],[2,1,2],[2,3,3],[2,3,5],[2,5,6],[2,6,1],[3,0,4],[3,0,6],[3,2,0],[3,4,1],[3,5,4],[4,0,2],[4,2,5],[4,3,3],[4,4,6],[5,0,5],[5,1,0],[5,3,1],[5,5,2],[5,5,4],[5,6,0],[6,0,3],[6,2,3],[6,2,5],[6,4,6]],dtype=np.int16)
Y,ap=h.bags_for_vec([tuple(int(x) for x in w) for w in c7_3.tolist()],0,3); masks=h.legal_masks(Y,10)
for r in range(7):
    W=masks[r].astype(float)
    for it in range(2000):
        rs=W.sum(1,keepdims=True); cs=W.sum(0,keepdims=True)
        if rs.min()<1e-15 or cs.min()<1e-15:
            print('r',r,'died at it',it,'rsmin',rs.min(),'csmin',cs.min()); break
        W=W/rs; W=W/cs
        err=max(np.max(np.abs(W.sum(1)-1)),np.max(np.abs(W.sum(0)-1)))
        if it%200==0: print('r',r,'it',it,'err',err)
        if err<1e-11: print('r',r,'conv it',it); break
    else: print('r',r,'no conv err',err)
