"""Numerical controls for SURVIVAL and G208. No large arrays."""
from itertools import product
import numpy as np


def same(x, y):
    np.testing.assert_allclose(x, y, atol=1e-9, rtol=1e-9)


def square(x):
    return np.vdot(x, x).real


def comm(x, y):
    return x @ y - y @ x


def survival(q):
    # Direct finite history recursion versus resolvent, on a noncommuting orbit.
    a = np.arange(q)
    basis = np.linalg.qr(np.column_stack([a+1j, a*a-1j*a]))[0]
    P = basis @ basis.conj().T
    orbit = [np.roll(P, (h, h), axis=(0, 1)) for h in a]
    I = np.eye(q)
    J = np.eye(q*q)
    T = sum(np.kron(I-Q, (I-Q).conj()) +
            (h not in [0, 1, q-1])*np.kron(Q, Q.conj())
            for h, Q in enumerate(orbit))/q
    L = q*(J-T)
    A = (np.linalg.pinv(L, hermitian=True) @ P.ravel()).reshape(q, q)
    same((L @ A.ravel()).reshape(q, q), P)
    assert np.linalg.eigvalsh(A).min() >= -1e-9
    assert np.trace(A).real <= q//2 + 1e-9
    assert np.trace(A).real >= np.trace(P@A).real - 1e-9
    # One explicit expansion over every choice and outcome for three steps.
    total = 0.
    for seq in product(range(q), repeat=3):
        for bits in product(range(2), repeat=3):
            Z = I/q
            keep = set()
            for x, yes in zip(seq, bits):
                R = orbit[x] if yes else I-orbit[x]
                Z = R@Z@R
                if yes:
                    keep.difference_update([(x-1)%q, (x+1)%q])
                    keep.add(x)
            total += len(keep)*np.trace(Z).real/q**3
    same(total, np.trace(((J+T+T@T)@P.ravel()).reshape(q, q))/q)


def orbit_check(q):
    a = np.arange(q)
    u = np.eye(q)[:, 0]
    v = np.exp(2j*np.pi*a**2/q)/np.sqrt(q)
    P = np.kron(np.diag(u), np.outer(u, u)) + np.kron(
        np.diag(np.roll(u, 2)), np.outer(v, v.conj()))
    F = np.kron(np.diag(u+np.roll(u, 2)), np.eye(q))
    z = np.array(list(product(a, repeat=2)))
    Fourier = np.exp(2j*np.pi*z@z.T/q)/q
    M = Fourier@P@Fourier.conj().T
    same(M.diagonal(), 2/q**2)
    C = D = H = 0.
    for h in z:
        idx = np.ravel_multi_index(((z-h)%q).T, (q, q))
        Q = P[np.ix_(idx, idx)]
        C += square(comm(Q, P))
        D += square(comm(Q, F))
        if set(h) <= {0, 1, q-1}:
            D += square(Q@F@Q)
            if any(h):
                H += square(Q@P@Q)
    same([C, D, H], [4*(q-1)/q, 6, 0])
    # Parseval and modulus rounding on the same flat projection.
    W = q**2/2*abs(M)**2
    gap = 1-np.linalg.eigvalsh(W)[-2]
    errors = energy = 0.
    for h in z:
        idx = np.ravel_multi_index(((z+h)%q).T, (q, q))
        X = np.zeros_like(M)
        j = np.arange(q*q)
        vals = M[idx, j]
        X[idx, j] = vals
        energy += square(comm(M, X))
        errors += square(abs(vals)-np.linalg.norm(vals)/q)
    same(C, q*q*energy)
    assert 2*gap*errors <= C + 1e-9


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    for q in (5, 7):
        survival(q)
        orbit_check(q)
    print('Pentagon and heptagon survival, orbit and phase controls passed')
