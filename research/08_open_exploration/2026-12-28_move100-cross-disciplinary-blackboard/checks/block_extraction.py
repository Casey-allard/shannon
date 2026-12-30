"""Controls for BLOCK_EXTRACTION. Small dense arrays only for the Weyl example."""
from itertools import product
from collections import Counter
import numpy as np


def same(x, y):
    np.testing.assert_allclose(x, y, atol=1e-9, rtol=1e-9)


def magnetic(p):
    # Frequency labels index the orthonormal operator basis X^a Z^b / sqrt(p).
    I = np.eye(p)
    X = np.roll(I, 1, axis=0)
    Z = np.diag(np.exp(2j*np.pi*np.arange(p)/p))
    labels = np.array(list(product(range(p), repeat=2)))
    basis = np.column_stack([(np.linalg.matrix_power(X, int(a)) @
                              np.linalg.matrix_power(Z, int(b))).ravel()
                             for a, b in labels])/np.sqrt(p)
    v = (I[:, 0]+2*I[:, 1])/np.sqrt(5)
    R = np.outer(v, v)

    def op(left, right):
        return basis.conj().T @ np.kron(left, right.T) @ basis

    P, F = op(I, R), op(R, I)
    same(P @ P, P)
    same(P.diagonal(), 1/p)
    W = p*abs(P)**2
    assert np.linalg.eigvalsh(W)[-2] < 1-1e-6
    U, V = op(X, I), op(Z, I)
    same(V@U, np.exp(2j*np.pi/p)*U@V)
    for shift, M in [([1, 0], U), ([0, 1], V)]:
        rows = np.ravel_multi_index(((labels+shift) % p).T, (p, p))
        same(abs(M[rows, np.arange(p*p)]), 1)
        vals = (M.conj().T@F).diagonal()
        same(vals, vals[0])
        assert abs(vals[0]) > 1e-6
    total = np.zeros_like(F)
    for a, b in labels:
        M = np.linalg.matrix_power(U, int(a)) @ np.linalg.matrix_power(V, int(b))
        same(M@P, P@M)
        total += M@F@M.conj().T
        phase = np.exp(2j*np.pi*(labels@[a, b])/p)
        Q = phase[:, None]*P*phase.conj()
        same(F@Q, Q@F)
        same(np.linalg.norm(F@Q)**2, 1)
        # Directly compare the two sides of the source error identity.
        S = np.diag((labels[:, 0] == 0).astype(float))
        A = M.conj().T@S-P@M.conj().T
        B = M.conj().T@(phase[:, None]*S*phase.conj())-Q@M.conj().T
        same(np.linalg.norm(A), np.linalg.norm(B))
    same(total/p**2, np.eye(p*p)/p)


def quotient(p, generator):
    # Compute incidences twice, by points and by all lifts in the quotient.
    n = len(generator)
    add = lambda x, y: tuple((a+b) % p for a, b in zip(x, y))
    L = [tuple(i*a % p for a in generator) for i in range(p)]
    B = list(product((0, 1, -1), repeat=n))
    def coset(x):
        return min(add(x, y) for y in L)
    Y = {coset((0,)*n), coset((0,)*(n-1)+(1,)), coset((2,)*n)}
    S = {add(t, l) for t in Y for l in L}
    counts = Counter(coset(h) for h in B)
    point_count = sum(add(x, h) in S for x in S for h in B)
    block_count = p*sum(k for t in Y for h, k in counts.items()
                        if coset(add(t, h)) in Y)
    assert point_count == block_count
    assert counts[(0,)*n] == sum(x in set(product((0, 1, p-1), repeat=n)) for x in L)
    return counts[(0,)*n]


def tagged(p):
    # Period <(1,2)> and the two-point thinning {0,(1,2)}.
    a = np.array(list(product(range(p), repeat=2)))
    restriction = (a[:, 0]+2*a[:, 1]) % p
    root = np.exp(2j*np.pi/p)
    M = (1+root**(restriction[:, None]-restriction))/p**2
    phase = root**(restriction**2)
    tag = root**(2*np.arange(p))
    P = (np.kron(np.ones((p, p)), M) +
         np.kron(np.outer(tag, tag.conj()), phase[:, None]*M*phase.conj()))/p
    same(P@P, P)
    same(P.diagonal(), 4/p**3)
    assert np.linalg.eigvalsh(p**3/4*abs(P)**2)[-2] <= 2/3+1e-9
    wave = abs(1+root**np.arange(p))
    c = min(np.mean((wave-np.roll(wave, j))**2) for j in range(1, p))
    # Translation of tag indices cancels. Test every base displacement.
    for h, u in zip(a, restriction):
        idx = np.ravel_multi_index(((a+h)%p).T, (p, p))
        idx = (np.arange(p)[:, None]*p**2+idx).ravel()
        loss = np.linalg.norm(abs(P)-abs(P[np.ix_(idx, idx)]))**2
        if u:
            assert loss >= c*2/6-1e-9
        else:
            same(loss, 0)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    for p in (5, 7):
        magnetic(p)
        tagged(p)
        assert quotient(p, (1, 2)) == 1
        assert quotient(p, (1, 1)) == 3
    assert quotient(7, (1, 2, 3)) == 1
    print('Tagged phases, Weyl averaging and quotient counts passed for C5 and C7')
