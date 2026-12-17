import numpy as np, math
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
u1=1/(2*math.cos(math.pi/7))
for s in ['0.554958','0.560000','0.580000','0.600000','0.620000']:
    p=z['p2_'+s].reshape(7,7)
    supp=np.argwhere(p>1e-12)
    print('s=',s,'supp',len(supp),'max',p.max(),'min supp',p[p>0].min())
    if s in ['0.554958','0.600000']:
        print(' support coords:', [tuple(x) for x in supp])
        print(' p values sorted:', np.round(np.sort(p[p>0]),5))
        print(np.round(p,5))

