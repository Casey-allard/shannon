
import numpy as np, scipy.sparse as sp, clarabel

def test(order, scale):
    # variables: x (only). minimize -x, x>=0 ;  M=[[1,x],[x,1]]>=0
    n=1
    q=np.array([-1.0])
    # svec entries for upper triangle in "order": diag first? We'll construct per candidate
    # We'll just build mapping from (i,j), i<=j to index
    if order=='col':
        pairs=[(0,0),(1,0),(1,1)]   # column-major ordering of lower/upper?
    elif order=='row':
        pairs=[(0,0),(0,1),(1,1)]
    # svec(M): value diagonal: 1 for (0,0),(1,1); x for offdiag scaled
    # Build svec(const) and coefficient of x
    b=np.zeros(3); col=np.zeros(3)
    for k,(i,j) in enumerate(pairs):
        if i==j: b[k]=1.0
        else: col[k]=scale
    # initialize s = b - A x; want s = svec(M) => A = -col
    A=sp.csc_matrix((-col).reshape(3,1))
    cone=clarabel.PSDTriangleConeT(2)
    solver=clarabel.DefaultSolver(sp.csc_matrix((1,1)), q, A, b, [cone], clarabel.DefaultSettings())
    sol=solver.solve()
    return sol.x, sol.status

for order in ['col','row']:
    for scale in [1.0, np.sqrt(2)]:
        try:
            print(order,scale,test(order,scale))
        except Exception as e:
            print('err',e)
