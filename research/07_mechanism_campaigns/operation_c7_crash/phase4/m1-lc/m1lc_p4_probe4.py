import numpy as np, math
from scipy.sparse.csgraph import connected_components
u1=1/(2*math.cos(math.pi/7))
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
for s,S in [(u1,S56),(0.58,S58)]:
    digs=np.array([np.unravel_index(i,(7,7)) for i in S])
    d=np.abs(digs[:,None,:]-digs[None,:,:]); d=np.minimum(d,7-d)
    mask=(d<=1).all(2)
    nc,lab=connected_components(mask.astype(int),directed=False)
    print('\ns=%.4f ncomp=%d sizes=%s'%(s,nc,np.bincount(lab)))
    for c in range(nc):
        pts=digs[lab==c]
        print(' comp',c,'size',len(pts),'pts',pts.tolist())
        # invariants
        print('   x+y mod7:',np.unique((pts[:,0]+pts[:,1])%7),' x-y mod7:',np.unique((pts[:,0]-pts[:,1])%7))
        print('   x+3y:',np.unique((pts[:,0]+3*pts[:,1])%7),' 3x-y:',np.unique((3*pts[:,0]-pts[:,1])%7))
    # also look at all support invariants
    print(' all x+y:',np.bincount((digs[:,0]+digs[:,1])%7,minlength=7))
    print(' all x-y:',np.bincount((digs[:,0]-digs[:,1])%7,minlength=7))
