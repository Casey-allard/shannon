"""Seat gamma, check 5 (standalone, numpy only).
(a) Lemma gamma-4 on the exact case C5^2 (Las2 = 5 = theta^2): the pair spectrum of the uniform mixture of all
    maximum codes must vanish on R (no stop-band coordinate) and on the pure-axis stop-band frequencies.
(b) Defect table D_n = ln(theta^n / Las2(G^n)) and step defects eps_n = 1 - l_{n+1}/(theta l_n) from repo-certified values."""
import itertools, math, numpy as np
q = 5; V = list(itertools.product(range(q), repeat=2))
cyc = lambda a: min(a % q, (-a) % q)
adj = lambda u, v: u != v and cyc(u[0] - v[0]) <= 1 and cyc(u[1] - v[1]) <= 1
codes = [c for c in itertools.combinations(range(25), 5) if all(not adj(V[i], V[j]) for i, j in itertools.combinations(c, 2))]
Y = np.zeros((q, q))
for c in codes:
    for i in c:
        for j in c: Y[(V[i][0] - V[j][0]) % q, (V[i][1] - V[j][1]) % q] += 1
Y /= len(codes) * 25
Yh = np.fft.fft2(Y).real
print(f"C5^2: {len(codes)} maximum codes; pair spectrum 25*nu(xi) by class:")
for name, test in (("R (coords in {0,+-1})", lambda x: all(cyc(a) <= 1 for a in x) and any(x)),
                   ("pure axis +-2", lambda x: sorted(map(cyc, x)) == [0, 2]),
                   ("face Z* (>=2 nonzero, some +-2)", lambda x: all(x) and any(cyc(a) == 2 for a in x))):
    vals = [Yh[x] / Y[0, 0] for x in V if test(x)]
    print(f"   {name:34s} #={len(vals):2d}  min={min(vals):+.2e} max={max(vals):+.4f}")
print("\nDefects (signed Las2; sources: r8 s6.2/7.3, Stage 38 D1, Stage 39 T1-4, Stage 41 M1/A41):")
tabs = {"C5": (math.sqrt(5), [(2, 2), (5, 5), (10.53754, 10.53754), (25, 25)]),
        "C7": (7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)), [(3, 3), (10.016679, 10.016679), (34.10, 34.375), (114.95502, 116.70599)]),
        "G27": (9.0, [(6, 6), (42.6212, 42.6212), (360.2607, 367.61), (2855.2095, 3189.6421)])}
for G, (th, L) in tabs.items():
    print(f" {G}: theta={th:.6f}")
    for n, (lo, hi) in enumerate(L, 1):
        D = (math.log(th ** n / hi), math.log(th ** n / lo))
        s = f"   n={n}: l_n in [{lo}, {hi}]  D_n in [{D[0]:.4f}, {D[1]:.4f}]"
        if n > 1:
            plo, phi = L[n - 2]
            s += f"   step ratio l_n/(theta l_(n-1)) in [{lo/(th*phi):.4f}, {hi/(th*plo):.4f}]"
        print(s)
