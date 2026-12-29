"""Residual theta of two overlapping copies of the four-port example."""

from itertools import product, combinations, permutations
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")


def d(x):
    return min(x % 7, -x % 7)


F = range(7)
Q = list(product(F, repeat=2))
D = [x for x in Q if d(x[0]) <= 2 and d(x[0]) + d(x[1]) <= 3]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y)) % 7


if "--all" in sys.argv:
    from scipy.fft import fftn, ifftn
T = np.array([(2, 1), (2, 2), (2, 4), (1, 1)])


def pair(i, j, T=T):
    h = np.zeros((7, 4), int)
    h[0, :2] = T[i]
    h[0, 2:] = T[j]
    h[1:4, :2] = np.delete(T, i, 0)
    h[4:, 2:] = np.delete(T, j, 0)
    return h


def masks(h):
    n = len(h)
    W = np.zeros((7,) * n, bool)
    E = np.array([x + y for x, y in product(D, repeat=2)]) @ h.T % 7
    if ((abs((E + 3) % 7 - 3) <= 1).all(axis=1)).sum() != 1:
        return None
    W[tuple(E.T)] = True
    for i in range(n):
        W = W | np.roll(W, 1, i) | np.roll(W, -1, i)
    V = np.array(list(product(range(-2, 3), repeat=n)))
    M = V @ h
    keep = np.ones(len(V), bool)
    for r, s in (M[:, :2].T, M[:, 2:].T):
        keep &= (abs((np.stack((s, r + s, r - s)) + 3) % 7 - 3) <= 2).all(axis=0)
    B = np.zeros_like(W)
    B[tuple(V[keep].T)] = True
    B.flat[0] = False
    return W, B


def share(I, J, s):
    h = np.zeros((8 - len(I), 4), int)
    h[: len(I), :2] = T[list(I)]
    h[: len(I), 2:] = T[list(J)] * np.array(s)[:, None]
    h[len(I) : 4, :2] = np.delete(T, I, 0)
    h[4:, 2:] = np.delete(T, J, 0)
    return h


def stream(n):
    for I in combinations(range(4), n):
        for J in permutations(range(4), n):
            for s in product((-1, 1), repeat=n - 1):
                h = share(I, J, (1,) + s)
                case = masks(h)
                if case is None:
                    continue
                W, B = case
                yield I, J, s, W, B


unit = 10**14
cosines = [
    unit,
    62348980185873,
    -22252093395631,
    -90096886790241,
    -90096886790241,
    -22252093395631,
    62348980185873,
]


def poly(x):
    return 8 * x**3 + 4 * unit * x**2 - 4 * unit**2 * x - unit**3


assert all(poly(x - 2) * poly(x + 2) < 0 for x in cosines[1:4])


def transform(a):
    # Integer coefficients in Z[X]/(X^7-1). Each stage combines disjoint sets of inputs.
    assert (
        a.dtype == np.int64
        and max(abs(int(a.min())), abs(int(a.max()))) * a.size < 2**63
    )
    z = np.zeros(a.shape + (7,), np.int64)
    z[..., 0] = a
    for i in range(a.ndim):
        x = z.swapaxes(i, 0).reshape(7, -1, 7)
        y = np.zeros_like(x)
        for k in range(7):
            for j in range(7):
                y[k] += np.roll(x[j], j * k, axis=1)
        z = y.reshape(z.shape).swapaxes(i, 0)
    # Rounded cosine center with absolute error <= 2 * sum |a| in units above.
    M = z.reshape(-1, 7)
    ans = M[:, 0].astype(object) * unit
    for j in range(1, 4):
        ans += (M[:, j] + M[:, 7 - j]).astype(object) * cosines[j]
    return ans.reshape(a.shape), 2 * int(abs(a).sum())


def swap(Z):
    return Z[:, [0, 4, 5, 6, 1, 2, 3]]


def rows(B, exchange):
    idx = 7 ** np.arange(6, -1, -1)
    V = np.argwhere(B)
    if not exchange:
        return V[V @ idx < (-V % 7) @ idx]
    return V[
        (V @ idx < (-V % 7) @ idx)
        & (V @ idx <= (swap(V)) @ idx)
        & (V @ idx <= (-swap(V) % 7) @ idx)
    ]


def gram(V, H, exchange):
    G = np.zeros((len(V), len(V)), dtype=H.dtype)
    for j, v in enumerate(V):
        u = swap(v[None])[0] if exchange else v
        for y in (v, -v, u, -u):
            G[j] += H[tuple(((V + y) % 7).T)]
    return G


def positive(i, j, model=T):
    W, B = masks(pair(i, j, model))
    return proposal(W, B, rows(B, i == j), i == j)


def proposal(W, B, V, exchange):
    from scipy.fft import fftn, ifftn

    N = W.size
    print("dimension", W.ndim, "support", W.sum(), "moments", len(V), flush=True)
    # Invert only the Gram matrix on nonzero frequency orbits.
    G = gram(V, fftn(~W).real, exchange) / (4 * N)
    inv = np.linalg.inv(G)
    print("inverse norm", np.abs(inv).sum(axis=1).max(), flush=True)
    a = np.zeros(W.shape)
    a.flat[0] = 1
    x = a.copy()
    for step in range(800):
        f = fftn(a).real
        g = np.minimum(f - 0.001, 0)
        g[B] = f[B]
        b = a - ifftn(g).real
        b[W] = 0
        b.flat[0] = 1
        a = b + (step / (step + 3)) * (b - x)
        x = b
        if step % 20 == 19 and np.max(abs(f[B])) < 0.001 and f[~B].min() > 0.001:
            break
    r = fftn(a).real[tuple(V.T)]
    k = inv @ r
    q = np.zeros_like(a)
    U = swap(V) if exchange else V
    for t in (V, -V, U, -U):
        np.add.at(q, tuple((t % 7).T), k / 4)
    a[~W] -= ifftn(q).real[~W]
    f = fftn(a).real
    print(step, "estimate", f[~B].min(), abs(f[B]).max(), flush=True)
    return W, B, V, inv, a, exchange


def validate(W, B, V, inv, a, exchange, Yscale=10**6):
    n = len(V)
    N = W.size
    # Exact Gram matrix up to 2 units per entry.
    Gscale = 10**9
    t, e = transform((~W).astype(np.int64))
    assert e * Gscale < N * unit
    H = ((t * Gscale + N * unit // 2) // (N * unit)).astype(np.int64)
    del t
    G = (gram(V, H, exchange) + 2) // 4
    assert np.array_equal(G, G.T)
    Y = np.rint(Yscale * inv).astype(np.int64)
    assert min(Y.min(), G.min()) >= -(10**9) and max(Y.max(), G.max()) <= 10**9
    norm = int(abs(Y).sum(axis=1).max())
    assert norm < 4 * 10**9
    den = Yscale * Gscale
    # Verify exact integer residual in blocks, rejecting before integer row sums can overflow.
    r = 0
    for i in range(0, n, 64):
        residual = Y[i : i + 64] @ G.T
        rows = np.arange(len(residual))
        residual[rows, i + rows] -= den
        assert int(abs(residual).max()) * n < 2**63
        r = max(r, int(abs(residual).sum(axis=1).max()))
    r += 2 * n * norm
    assert r < den
    # norm of inverse of true G is <= norm * Gscale / (den-r)
    # Round a to integers, average over inversion and exchange.
    scale = 10**12
    b = np.rint(a * scale).astype(np.int64)
    assert b.min() >= -scale and b.max() <= scale
    b = b + (b.transpose(0, 4, 5, 6, 1, 2, 3) if exchange else b)
    b = b + np.roll(np.flip(b), 1, tuple(range(b.ndim)))
    assert b.flat[0] == 4 * scale and np.count_nonzero(b[W]) == 1
    t, e = transform(b)
    eps = int(max(abs(t[B]))) + e
    margin = int(min(t[~B])) - e
    print(
        "inverse bound",
        norm * Gscale / (den - r),
        "moment error",
        eps / (4 * scale * unit),
        "margin",
        margin / (4 * scale * unit),
        flush=True,
    )
    assert margin > 0 and margin**2 * (den - r) > n * eps**2 * norm * Gscale


def negative(item):
    I, J, s, W, B = item
    a = np.zeros(W.shape)
    a.flat[0] = 1
    x = a.copy()
    for step in range(3000):
        f = fftn(a).real
        g = np.minimum(f, 0)
        g[B] = f[B]
        y = ifftn(g).real
        if step % 10 == 9 and y.flat[0] > 1.05 * np.sum(abs(y[~W])):
            v = np.rint(g * 1.0e9).astype(np.int64)
            assert v[~B].max() <= 0
            t, e = transform(v)
            if t.flat[0] - e > sum(abs(t[~W])) + int((~W).sum()) * e:
                return step
        b = a - y
        b[W] = 0
        b.flat[0] = 1
        a = b + step / (step + 3) * (b - x)
        x = b
    print("unresolved", I, J, s, y.flat[0], np.sum(abs(y[~W])), flush=True)
    return -1


def exceptional():
    def images(i, x):
        return {
            dot(t, T[i])
            for t in D
            if all(d(dot(t, h) - s) <= 1 for h, s in zip(np.delete(T, i, 0), x))
        }

    # Clique F7^3 x F7 x L, with L in the private offsets at 24.
    L = [
        tuple(map(int, t))
        for t in "000 001 010 011 550 121 122 436 560 445 566 446 132 435 556 131".split()
    ]
    assert len(set(L)) == 16
    assert all(images(0, x) for x in product(F, repeat=3))
    for x, y in product(L, repeat=2):
        A = images(2, [a - b for a, b in zip(x, y)])
        assert len({(t + i) % 7 for t in A for i in (-1, 0, 1)}) == 7
    assert 343 * 1000**13 < 16 * 3317**13 // 7**6
    print("21–24 clique certificate verified")


def go(p):
    print("Checking", p, flush=True)
    validate(*positive(*p))
    print("Full theta", p, flush=True)


if __name__ == "__main__":
    exceptional()
    good = [(0, 0), (0, 1), (0, 3), (1, 3), (2, 3), (3, 3)]
    valid = {(i[0], j[0]) for i, j, s, W, B in stream(1)}
    assert valid == {(i, j) for a, b in good + [(0, 2)] for i, j in ((a, b), (b, a))}
    print("12 locally separating ordered pairs")
    if "--all" in sys.argv:
        import multiprocessing as mp

        with mp.get_context("fork").Pool(8) as pool:
            for n, count in [(4, 1), (3, 29), (2, 56)]:
                steps = pool.map(negative, list(stream(n)))
                assert len(steps) == count and min(steps) >= 0
                print(n, "common rows, strict separators", len(steps), flush=True)
            pool.map(go, good)
        print("All overlap cases verified")
