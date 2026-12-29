"""Two attached pair rows, all B129 cases. Run on Wick (large matrices)."""
from itertools import product

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")

unit = 10**14
cosines = [unit, 62348980185873, -22252093395631, -90096886790241]


def poly(x):
    return 8*x**3 + 4*unit*x**2 - 4*unit**2*x - unit**3


assert all(poly(x-2)*poly(x+2) < 0 for x in cosines[1:])
co = np.array(cosines + cosines[:0:-1], dtype=np.int64)


def lee(x):
    return abs((x+3) % 7 - 3)


def triple(X):
    return np.array([sum(t, ()) for t in product(X, repeat=3)])


Q = list(product(range(7), repeat=2))
D = triple([(x,y) for x,y in Q if lee(x) <= 2 and lee(x)+lee(y) <= 3])
A = triple([(x,y) for x,y in Q if max(lee(y),lee(x+y),lee(x-y)) <= 2])
idx = 7**np.arange(5,-1,-1)


def flip(x):
    return x[:,[4,5,2,3,0,1]] * [1,1,1,-1,1,1] % 7


def limbs(x):
    # Base 2^18, signed digits. Every digit product sum is exact in binary64.
    assert -(2**54) < x.min() <= x.max() < 2**54
    return [((abs(x) >> k) % 2**18 * np.sign(x)).astype(float) for k in (0,18,36)]


def residual(N, Y, den):
    m, n = N.shape
    assert n <= 8000 and Y.shape == (n,m)
    assert 3*n*2**36 < 2**53 and den < 2**108
    left, right = limbs(N), limbs(Y)
    R = np.zeros((m,m), dtype=np.int64)
    for k in range(6,-1,-1):
        # Even before cancellation the previous digit times the radix fits.
        assert -(2**44) < R.min() <= R.max() < 2**44
        R *= 2**18
        R.flat[::m+1] -= (den >> (18*k)) % 2**18
        for i in range(3):
            if 0 <= k-i < 3:
                R += (left[i] @ right[k-i]).astype(np.int64)
    return max(-int(R.min()), int(R.max()))


def certify(root):
    if root:
        H = np.array([[3,1,3,1,0,0],[0,0,3,-1,3,1]])
    else:
        H = np.array([[3,-1,1,3,0,0],[0,0,3,-1,1,3]])

    def canon(x):
        others = [(-x)%7]
        if root:
            others.extend([flip(x), (-flip(x))%7])
        return x[np.logical_and.reduce([x@idx <= y@idx for y in others])]

    E = canon(D[(lee(D@H.T) <= 1).all(axis=1)])
    W = np.bincount(np.concatenate([((A+np.array(t)@H)%7)@idx
                                     for t in product(range(-2,3),repeat=2)]),
                    minlength=7**6)
    assert W[0] == 1
    W[0] = 0
    L = canon(triple(Q)[W == 0])
    assert (len(E),len(L)) == ((590,11080) if root else (1120,19957))
    assert not E[0].any() and not L[0].any()
    b = np.eye(len(E))[0]
    rng = np.random.default_rng(0)
    I = np.r_[0,rng.permutation(np.arange(1,len(L)))[:8*len(E)]]
    order = 2 if root else 1
    while True:
        X = L[I]
        N = co[E@X.T % 7]
        if root:
            N += co[E@flip(X).T % 7]
        M = N/(unit*order)
        G = M@M.T
        z = M.T@np.linalg.solve(G,b)
        if z.min() > 0:
            break
        I = I[z>0]
        assert len(I) >= len(E) and I[0] == 0

    scale = 2**51
    Y = np.rint((M.T@np.linalg.inv(G))*scale).astype(np.int64)
    den = scale*unit*order
    err = residual(N,Y,den)
    assert abs(Y).max()*int(1) < 2**53 and len(E) <= 1200
    # Bound sums via Python integers, avoiding overflow.
    rows = [sum(map(int,row)) for row in abs(Y)]
    e = len(E)*err + 2*order*sum(rows)
    low = int(Y[:,0].min())
    assert e < den and low*(den-e) > max(rows)*e
    print("root" if root else "terminal", len(E),len(L),len(I),
          "min",low/scale,"error",e/den,"correction",max(rows)*e/(scale*(den-e)))


certify(True)
certify(False)
