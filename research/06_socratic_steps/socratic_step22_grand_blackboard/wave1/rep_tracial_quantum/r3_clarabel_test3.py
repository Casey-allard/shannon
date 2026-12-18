
import numpy as np, scipy.sparse as sp, clarabel
# 3x3 test: M=[[1,0,x],[0,1,0],[x,0,1]]>=0 -> x=1 ; put coefficient only at presumed index for (0,2)
pairs=[(0,0),(0,1),(1,1),(0,2),(1,2),(2,2)]
# build b const svec(M0) with M0 = identity
b=np.zeros(6); b[0]=1; b[2]=1; b[5]=1
col=np.zeros(6); col[3]=np.sqrt(2)   # (0,2) position
A=sp.csc_matrix((-col).reshape(6,1))
sol=clarabel.DefaultSolver(sp.csc_matrix((1,1)), np.array([-1.0]), A, b, [clarabel.PSDTriangleConeT(3)], clarabel.DefaultSettings())
s=sol.solve(); print('order test x=',s.x, 'expect 1')
# also print svec of a known matrix to compare: from solution s
print('s=',np.array(s.s)[:10] if hasattr(s,'s') else None)
