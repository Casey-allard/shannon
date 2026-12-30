"""Small numerical cross-checks of the exact identities in SEQUENTIAL_ROUNDING."""
from itertools import product
import numpy as np

def check(q, n, code=None, tensor=None):
    points = list(product(range(q), repeat=n))
    z = np.array(points)
    N = len(z)
    waves = np.exp(2j*np.pi*(z @ z.T)/q)
    if code is not None:
        basis = waves[:, [points.index(x) for x in code]] / np.sqrt(N)
        P = basis @ basis.conj().T
    elif tensor is not None:
        P = np.kron(tensor, tensor)
    else:
        basis = np.linalg.qr(waves[:, :2] + np.eye(N, 2))[0]
        P = basis @ basis.conj().T
    def same(x, y):
        np.testing.assert_allclose(x, y, atol=1e-9, rtol=1e-10)
    same(P @ P, P)
    r = round(np.trace(P).real)
    U = V = C = H = 0.
    later = []
    for h, w in zip(points, waves):
        Q = w[:, None]*P*w.conj()
        A = P @ Q
        U += np.trace(A).real
        v = np.trace(A @ A).real
        V += v
        C += np.linalg.norm(A-A.conj().T)**2
        edge = any(h) and set(h) <= {0, 1, q-1}
        if edge:
            H += v
        if any(h):
            later.append((Q, edge))
    same(C, 2*(U-V))
    same(U, N*np.sum(P.diagonal()**2))
    reflected = 0.
    for i, a in enumerate(z):
        for j, c in enumerate(z):
            b = np.ravel_multi_index(((a+c-z) % q).T, (q,)*n)
            path = P[i]*P[:, j]
            reflected += np.linalg.norm(path-path[b])**2
    same(C, N*reflected)
    if code is not None:
        same([r, C, H], [len(code), 0, 0])
    else:
        assert C > 0 and H > 0
        p = min(1, r/(2*(C+H)))
        # Translation symmetry gives the average full later cost.
        # Check every start in a fixed order by translating back.
        total = 0.
        for x in z:
            state = P
            for (Q, edge), h in sorted(zip(later, z[1:]), key=lambda t: tuple((t[1]+x) % q)):
                if tuple((h+x) % q) <= tuple(x):
                    continue
                B = np.eye(N)-Q
                state = (1-p)*state+p*(B@state@B + (0 if edge else Q@state@Q))
            total += p*np.trace(state).real/N
        assert total >= p*r-p*p*(C+H)-1e-9
    return P, r, U, V, C, H

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    check(5, 2, [(i, 2*i % 5) for i in range(5)])
    check(7, 2, [(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(4,0),(5,2),(6,4)])
    for q in (5, 7):
        P, r, U, V, C, H = check(q, 1)
        *_, C2, H2 = check(q, 2, tensor=P)
        np.testing.assert_allclose([C2, H2], [2*(U**2-V**2), (r+H)**2-r**2])
        assert len({(2*a-q+1) % q for a in range(q)}) == q
    print('C5 and C7 projection identities and survival checks passed')
