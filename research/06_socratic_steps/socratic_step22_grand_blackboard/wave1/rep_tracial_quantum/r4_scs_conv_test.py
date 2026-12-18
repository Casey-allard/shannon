
import numpy as np, scipy.sparse as sp, scs
b=np.array([1.0,0.0,1.0,0.0,np.sqrt(2.0),1.0])
for scaling in [1.0, 1.0/np.sqrt(2.0)]:
    bb=b.copy()
    if scaling!=1.0: bb[4]=1.0
    A=sp.csc_matrix((6,1)); c=np.zeros(1)
    data={'A':A,'b':bb,'c':c}
    cone={'z':0,'l':0,'s':[3]}
    sol=scs.solve(data,cone,verbose=False)
    print('try', scaling, sol['info']['status'], sol['info'].get('pobj'))
