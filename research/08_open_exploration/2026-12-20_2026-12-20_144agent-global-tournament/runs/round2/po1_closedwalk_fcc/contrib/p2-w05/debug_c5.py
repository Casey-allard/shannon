import numpy as np
from explore_corners import *
A=cycle(5)
qv,cl=qstab_vertices(A)
print('cliques',cl)
print('qverts shape',qv.shape)
print(np.round(qv,3))
verts,w,qv2,mis=c_corner_vertices(A)
print('mis',mis)
print('w',w)
print('nverts',len(verts))
print(np.round(verts,5))
print('min per vertex',verts.min(axis=1))
print('max min',verts.min(axis=1).max())
