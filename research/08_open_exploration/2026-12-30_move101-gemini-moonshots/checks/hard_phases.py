"""Regression checks of the hard-shift lift and guard digit, independent of a solver."""
from fractions import Fraction as F
from itertools import product
from math import cos, log, pi, sqrt

import numpy as np

if not __debug__:
    raise ValueError("Assertions required")

c = cos(pi/7)
q = c / (1 + c)
T = 7*q
rho = (5-T)/2
a = log(3*q) / log(1/q)


def log_bounds(x):
    # Positive power series for log(x) when x >= 1.
    if x < 1:
        low, high = log_bounds(1/x)
        return -high, -low
    y = (x-1)/(x+1)
    low = 2*sum(y**j/j for j in range(1, 81, 2))
    return low, low + 2*y**81/(81*(1-y*y))


def rates():
    # 8c^3 - 4c^2 - 4c + 1 = 0, increasing on [.89, 1].
    def poly(x):
        return 8*x**3 - 4*x*x - 4*x + 1

    lo = F("0.90096886")
    hi = F("0.90096888")
    assert poly(lo) < 0 < poly(hi)
    lower, upper = (x/(1+x) for x in (lo, hi))
    assert (5-7*lower)/2 < F(".842")
    assert 7 * F(".842")**12 < 1
    # At k/n = 1/4 the self and cross bases are both strictly below one.
    assert (3*upper)**4 * upper**2 < 1
    assert (3*upper)**4 * upper * F(5, 7)**3 < 1
    assert (7*lower)**3 > F(7, 3)**4
    assert (3*upper)**36 * upper**17 < 1
    assert (3*lower)**100 * lower**47 > 1
    assert (3*upper)**200 * upper**47 * F(5, 7)**153 < 1
    # Bound k/n in the limit, bias exponent and exception bases.
    qlog = log_bounds(1/upper)[0]
    left = log_bounds(3*lower)[0]/(2*log_bounds(1/lower)[1])
    right = log_bounds(3*upper)[1]/(2*qlog)
    assert left > 0 and right < F(".25")
    assert (1-right)*log_bounds(7*lower)[0]/2 > F(".458300")
    assert (1-left)*log_bounds(7*upper)[1]/2 < F(".458301")
    assert (1-right)*log_bounds(7*lower**2)[0]/2 > log_bounds(1/F(".841166"))[1]
    assert (right*log_bounds(F(7))[1]+2*(1-right)*log_bounds(1/lower)[1]
            < log_bounds(F("4.96"))[0])
    assert (log_bounds(3*upper)[1] + left*log_bounds(upper)[1]
            + (1-left)*log_bounds(F(5, 7))[1] < log_bounds(F(".923"))[0])
    assert 3*upper**2 < F(".675")
    print("bias endpoint, self, cross, relative L1 base, exceptions base")
    print((1-a/2)*log(T)/2, 3*q*q**a, 3*q*q**(a/2)*(5/7)**(1-a/2),
          (q*sqrt(7))**(-(1-a/2)), 7**(a/2)*q**(-2*(1-a/2)))


def guard():
    # Work directly on the seven samples. Recover the factor from
    # the three inner roots and check support after inverse transform.
    special = np.array([0, 0, 0, 1, 1, 0, 0])
    for t in (12, 13, 20, 21, 40):
        values = 1 - (-rho)**(t + special)
        coeff = np.fft.ifft(values)
        roots = np.roots(np.roll(coeff.real, 3)[::-1])
        inside = roots[abs(roots) < 1]
        assert len(inside) == 3
        factor = np.zeros(7)
        factor[2:6] = np.poly(inside).real
        factor *= sqrt(values.mean()) / np.linalg.norm(factor)
        spectrum = np.fft.fft(factor)
        assert np.max(abs(abs(spectrum)**2 - values)) < 1e-10
        assert np.max(abs(np.fft.ifft(spectrum)[[0, 1, 6]])) < 1e-10
    print("guard factors and support passed")

def direct():
    # The 3-letter example exercises two cancellation steps. The
    # separate guard test reaches t >= 12 without a 7^13 array.
    v = np.ones(7)/sqrt(7)
    wave = np.cos(6*pi*np.arange(7)/7)*sqrt(2/7)
    atom = np.eye(7)[0]
    sign = np.array([1, 0, -1, 0, 1, 0, 0])/sqrt(3)
    tail_hat = np.zeros(7)
    tail_hat[0] = sqrt(q)
    tail_hat[[3, 4]] = -sqrt((1-q)/2)
    tail = np.fft.ifft(tail_hat, norm="ortho").real

    def tensor(x, y, z):
        return np.einsum("i,j,k->ijk", x, y, z)

    layers = [sqrt(1-q)*tensor(wave, sign, atom),
              sqrt(q*(1-q))*tensor(v, wave, atom),
              q*tensor(v, v, tail)]
    h = sum(layers)
    assert abs(h.sum()-T**1.5) < 1e-12
    for shift in product((-1, 0, 1), repeat=3):
        translate = np.roll(h, shift, axis=(0, 1, 2))
        assert abs((h*translate).sum() - (shift == (0, 0, 0))) < 1e-12
    A = np.fft.fftn(h, norm="ortho")
    assert np.max(abs(A[np.ix_(*([[0, 1, 2, 5, 6]]*3))].ravel()[1:])) < 1e-12
    assert np.max(abs(abs(A)**2 - sum(abs(np.fft.fftn(x, norm="ortho"))**2
                                     for x in layers))) < 1e-12
    print("prefix cancellations and band support passed")


rates()
guard()
direct()


def repair():
    # Two prefix digits, two terminal digits, last one guarded.
    digits = np.arange(7)
    constant = np.ones(7)/sqrt(7)
    wave = np.cos(6*pi*digits/7)*sqrt(2/7)
    delta = np.eye(7)[0]
    # Two orthogonal sign rows on the same two separated terminal words.
    rows = np.zeros((7, 7))
    rows[0, [0, 2]] = (0.5, 0.5)
    rows[2, [0, 2]] = (0.5, -0.5)
    signed = (delta + np.eye(7)[2])/sqrt(2)
    early = (sqrt(1-q)*np.einsum("i,jk,l->ijkl", wave, rows, delta)
             + q**0.5*sqrt(1-q)*np.einsum("i,j,k,l->ijkl", constant, wave, signed, delta))
    order = np.isin(digits, (3, 4)).astype(int)
    law = (1 - (-rho)**(order[:, None]+order[None, :]))/49
    law[0, 0] = q*q
    terminal = q*np.einsum("i,j,kl->ijkl", constant, constant,
                           np.fft.ifftn(np.sqrt(law), norm="ortho").real)

    def corr(v):
        return np.fft.ifftn(abs(np.fft.fftn(v))**2).real

    R, R0 = corr(early+terminal), corr(terminal)
    fixed = R0.copy()
    fixed[:, :, 0, 0] = R[:, :, 0, 0]
    assert fixed.min() > -1e-12 and R.min() < -1e-4
    assert abs(fixed.sum()-T**4) < 1e-10
    for s in product((-1, 0, 1), repeat=4):
        assert abs(fixed[s] - int(not any(s))) < 1e-12
    spectrum = np.fft.fftn(fixed)
    assert spectrum.real.min() > -1e-10 and abs(spectrum.imag).max() < 1e-10
    diff = abs(np.fft.fftn(early))**2
    assert np.allclose(spectrum, abs(np.fft.fftn(terminal))**2
                       + diff.mean(axis=(2, 3), keepdims=True))
    print("orthogonality and positive correlation repair passed")


repair()
