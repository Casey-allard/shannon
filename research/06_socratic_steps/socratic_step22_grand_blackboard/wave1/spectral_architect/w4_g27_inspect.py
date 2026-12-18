import sys, numpy as np
sys.path.insert(0,'/home/callard/shannon/scripts')
from calibration_suite import build_g27
verts,A=build_g27()
A=np.asarray(A,float)
print(type(verts),len(verts),A.shape,A.dtype)
print('row sums',A.sum(1)[:5], 'eig',np.round(np.linalg.eigvalsh(A),4))
print('diag max',np.abs(np.diag(A)).max(), 'min off',A.min(),'max',A.max())
