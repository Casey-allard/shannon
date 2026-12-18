
import numpy as np, scipy.sparse as sp, clarabel
b=np.array([1.0,0.0,1.0,0.0,np.sqrt(2.0),1.0])  # svec_colmajor of [[1,0,0],[0,1,1],[0,1,1]]
A=sp.csc_matrix((6,1)); q=np.zeros(1)
sol=clarabel.DefaultSolver(sp.csc_matrix((1,1)), q, A, b, [clarabel.PSDTriangleConeT(3)], clarabel.DefaultSettings())
s=sol.solve(); print('status',s.status); print('x',s.x,'s',np.array(s.s))
