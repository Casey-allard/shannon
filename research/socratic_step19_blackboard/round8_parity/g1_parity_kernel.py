"""Seat gamma, check 1: the Lovasz exclusion kernel is a convex mixture of parity involutions (C5, C7), not for C9.
eta_1 = 1 - (q/theta)(X - e0),  X = Lovasz kernel (X(0)=1, X(+-1)=0, sum = theta).
Claim P1: r1 * eta_1 = a*I + b*tau as circulants, tau = I - 2*Proj(freq +-hstop), b = g/2, a = 1-g/2, g = q/(2(1+cos(pi/q))).
Claim P1': spectrum of flat ghost  Y = p^2 J + p(1-lam) I + 2 p lam E_B[P_B^odd],  eigen at xi: p(1 - lam (1-g)^{#stop(xi)}).
Standalone: numpy only."""
import numpy as np, itertools
for q in (5, 7, 9, 11):
    c1 = np.cos(np.pi / q); th = q * c1 / (1 + c1); r1 = th / q; g = q / (2 * (1 + c1)); hs = (q - 1) // 2
    d = np.arange(q)
    X = (c1 + np.cos(2 * np.pi * hs * d / q)) / (1 + c1)
    assert abs(X[0] - 1) < 1e-12 and abs(X[1]) < 1e-12 and abs(X.sum() - th) < 1e-12 and X.min() > -1e-12
    eta = 1 - (q / th) * X; eta[0] = 1.0
    assert abs(eta[1] - 1) < 1e-12
    tau = -(4 / q) * np.cos(2 * np.pi * hs * d / q); tau[0] += 1
    a, b = 1 - g / 2, g / 2
    e0 = np.zeros(q); e0[0] = 1
    err = np.abs(r1 * eta - (a * e0 + b * tau)).max()
    etah = np.fft.fft(eta).real
    print(f"C{q}: theta={th:.6f} g={g:.6f} a={a:+.6f} b={b:.6f} 1-g={1-g:+.6f}  |r1*eta-(aI+b tau)|={err:.1e}")
    print("     eta_1 =", np.round(eta, 6))
    print("     r1*eta_hat =", np.round(r1 * etah, 6))
    # flat spectrum check on q^2
    n = 2
    eta_n = np.multiply.outer(eta, eta)
    p = r1 ** n
    Y = p * p * (1 - eta_n); Y[0, 0] = p
    Yh = np.fft.fftn(Y).real
    ok = True
    for xi in itertools.product(range(q), repeat=n):
        k = sum(1 for x in xi if x in (hs, q - hs))
        pred = p * (1 - (1 - g) ** k) + (p * p * q ** n if xi == (0,) * n else 0)
        ok &= abs(Yh[xi] - pred) < 1e-10
    print(f"     flat spectrum p(1-(1-g)^k) on C{q}^2: {'OK' if ok else 'FAIL'};  min eig = {Yh.min():+.3e}  (PSD iff |1-g|<=1)")
