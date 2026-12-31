"""Numerical regression of physical and band calculations, up to 343 sites."""
from itertools import product

import numpy as np

if not __debug__:
    raise ValueError("Assertions required")

u = 0.5 / np.cos(np.pi / 7)
theta = 7 / (1 + 2 * u)
z = np.exp(2j * np.pi / 7)


def check(n):
    domain = np.array(list(product(range(7), repeat=n)))
    band = np.array(list(product((0, 1, 2, 5, 6), repeat=n)))
    shifts = np.array(list(product((-1, 0, 1), repeat=n)))
    N, M = len(domain), theta**n
    m = 3
    h = np.zeros(N)
    for i, x in enumerate(domain):
        if all(j in (0, 2, 4) for j in x[1:]):
            labels = x[1:] // 2
            h[i] = np.cos(2 * np.pi * (3 * x[0] / 7 + labels[1:] @ labels[:-1] / m))
    scale = (M * (1 - M / N) / (h @ h)) ** 0.5
    lift = M / N + scale * h
    transform = z ** ((domain @ domain.T) % 7)
    spectrum = transform @ lift
    assert abs(lift @ lift - M) < 1e-10
    assert abs(spectrum[0] - M) < 1e-10
    assert max(abs(spectrum[1:])) <= (7 * m * M / 2) ** 0.5 + 1e-10
    assert max(abs(spectrum[1:][~np.isin(domain[1:, 0], (3, 4))])) < 1e-10
    lam = np.prod(1 + 2 * u * np.cos(2 * np.pi * band / 7), axis=1)
    ix = {tuple(x): i for i, x in enumerate(band)}
    factors = u ** np.count_nonzero(shifts, axis=1)
    U = np.sqrt(lam[:, None] / N) * z ** ((band @ domain.T) % 7)
    hard = np.all(np.isin((domain[:, None] - domain) % 7, (0, 1, 6)), axis=2)
    code = np.all(np.isin(domain, (0, 2, 4)), axis=1).astype(float)
    for f in (code, lift, np.sin(np.arange(N))):
        P = (U * f) @ U.conj().T
        delta = P @ P - P
        layer = 0
        recovered = 0
        for d in domain:
            choices = [[k for k in range(5) if (k - a) % 7 < 5][:3] for a in d]
            rows = (np.array(list(product(*choices))) - 2) % 7
            a = np.array([ix[tuple(x)] for x in rows])
            b = np.array([ix[tuple(x)] for x in (rows - d) % 7])
            rhs = N * delta[a, b] / np.sqrt(lam[a] * lam[b])
            R = np.linalg.solve(z ** ((rows @ shifts.T) % 7) * factors, rhs)
            loss = np.vdot(R, R).real / N
            recovered += loss
            if d[0] == 1:
                layer += loss
        if f is lift:
            W = M * (1 - M / N)
            assert np.isclose(layer, 3 * W**2 / (28 * 3**(n-1)), rtol=1e-10)
            for shift in shifts:
                actual = lift @ np.roll(lift.reshape((7,)*n), shift, axis=tuple(range(n))).ravel()
                target = M**2/N
                if not np.any(shift[1:]):
                    target += W * np.cos(6*np.pi*shift[0]/7)
                assert np.isclose(actual, target, rtol=1e-10)
        square = f**2
        physical = square @ hard @ square - 2 * (square @ f) + f @ f
        assert np.isclose(physical, recovered, rtol=1e-9, atol=1e-10)
        assert (physical < 1e-10) == (f is code)
    print(n, "physical loss, band inversion, lift passed")


for dim in (1, 2, 3):
    check(dim)
