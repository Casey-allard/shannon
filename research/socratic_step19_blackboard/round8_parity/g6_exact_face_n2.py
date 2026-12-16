"""Seat gamma, check 6 (standalone, numpy): level-1 optimal translation-invariant pair functions on C7^2 whose spectrum
avoids R and the pure-axis +-3 frequencies (the support forced by Lemma gamma-4) exist: a one-parameter family.
rho(k) = Fourier diagonal (trace-one convention), B_2-invariant: a on (3,1)-type, b on (3,2)-type, c on (3,3)-type."""
import itertools, numpy as np
c1 = np.cos(np.pi / 7); th = 7 * c1 / (1 + c1)
cyc = lambda a: min(a % 7, (-a) % 7)
def build(c):
    b = (th ** 2 / 49 - 5.851 * c) / 6.494
    # solve exactly instead of using rounded coefficients
    K = [k for k in itertools.product(range(7), repeat=2)]
    cls = lambda k: tuple(sorted(map(cyc, k)))
    A = []; rhs = []
    for D in ((1, 0), (1, 1)):
        row = [sum(np.cos(2 * np.pi * (k[0] * D[0] + k[1] * D[1]) / 7) for k in K if cls(k) == t) for t in ((1, 3), (2, 3))]
        A.append(row); rhs.append(-th ** 2 / 49 - c * sum(np.cos(2 * np.pi * (k[0] * D[0] + k[1] * D[1]) / 7) for k in K if cls(k) == (3, 3)))
    a, b = np.linalg.solve(np.array(A), np.array(rhs))
    rho = np.zeros((7, 7)); rho[0, 0] = th ** 2 / 49
    for k in K:
        t = cls(k)
        if t == (1, 3): rho[k] = a
        elif t == (2, 3): rho[k] = b
        elif t == (3, 3): rho[k] = c
    return a, b, rho
for c in (0.0, 0.01, 0.02, 0.03, 0.038):
    a, b, rho = build(c)
    X = np.fft.fft2(rho).real            # physical kernel X(D); trace-one => X(0) = sum rho = 1 expected
    edge = max(abs(X[D]) for D in itertools.product(range(7), repeat=2) if any(D) and max(map(cyc, D)) <= 1)
    print(f"c={c:.3f}: a={a:+.5f} b={b:+.5f}  sum rho={rho.sum():.6f}  max|X on edges|={edge:.1e}  min rho={rho.min():+.1e}  "
          f"value 49*rho(0)={49*rho[0,0]:.4f}  min X on non-edges={min(X[D] for D in itertools.product(range(7), repeat=2) if max(map(cyc, D)) >= 2):+.4f}")
print("\nPhysical kernel at c = 0 (the only member with X >= 0, which level 2 needs since y2 = E[(x_u x_v)^2] >= 0), by difference type;")
print("rho_flat = X(D)/(p^2 (1-eta_2(D)))-normalised ratio to the flat ghost (flat = 1):")
a, b, rho = build(0.0); X = np.fft.fft2(rho).real
r1 = th / 7; eta1 = {0: 1.0, 1: 1.0, 2: 1 - (c1 + np.cos(2 * np.pi / 7)) / c1, 3: 1 - (c1 - np.cos(3 * np.pi / 7)) / c1}
seen = {}
for D in itertools.product(range(7), repeat=2):
    t = tuple(sorted(map(cyc, D)))
    if any(D): seen.setdefault(t, []).append(X[D])
for t in sorted(seen):
    v = seen[t]; f = 1 - eta1[t[0]] * eta1[t[1]]
    # trace-one convention: X(0)=1 corresponds to y1; pair density relative to flat: X(D)/(r1^2 (1-eta))
    print(f"  {t}: X = {np.mean(v):+.5f} (spread {np.ptp(v):.1e})" + (f"   ratio to flat = {np.mean(v)/(r1**2*f):.4f}" if f > 1e-9 else "   (edge)"))
