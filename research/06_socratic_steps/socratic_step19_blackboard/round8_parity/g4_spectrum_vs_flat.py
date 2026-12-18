"""Seat gamma, check 4: pair spectrum nu(xi) = Yhat(xi)/(7^n y1) of codes, Las2 optimum and flat ghost at n=3,
by frequency class. Prediction from P1: flat has nu*7^n = 1-(1-g)^k, k = #(+-3 coords): 1.841, 0.292, 1.595.
Reads g2_y2_vs_flat.json. numpy only."""
import json, itertools, pathlib, collections, numpy as np
c1 = np.cos(np.pi / 7); th = 7 * c1 / (1 + c1); r1 = th / 7; g = 7 / (2 * (1 + c1))
dat = json.loads(pathlib.Path("g2_y2_vs_flat.json").read_text())
def typ(v): return tuple(sorted(min(int(x) % 7, 7 - int(x) % 7) for x in v))
for n, Mc in ((2, 10), (3, 33)):
    N = 7 ** n; rows = dat[str(n)]["rows"]; val = dat[str(n)]["val"]
    f = {tuple(r[0]): r[3] for r in rows}
    spec = {}
    for nm, M, col in (("codes", Mc, 4), ("Las2", val, 5), ("flat", th ** n, None)):
        y1 = M / N
        Y = np.zeros((7,) * n)
        for D in itertools.product(range(7), repeat=n):
            t = typ(D)
            if not any(D): Y[D] = y1
            elif t in f: Y[D] = y1 * y1 * f[t] * (1.0 if col is None else {tuple(r[0]): r[col] for r in rows}[t])
        Yh = np.fft.fftn(Y).real / (N * y1) * N        # = 7^n * nu(xi); average over xi is 1
        assert Yh.min() > -2e-3, (nm, Yh.min())
        spec[nm] = Yh
    cls = collections.defaultdict(list)
    for xi in itertools.product(range(7), repeat=n):
        if not any(xi): continue
        t = typ(xi); k = sum(1 for x in t if x == 3); nz = sum(1 for x in t if x)
        name = ("R (no +-3)" if k == 0 else "pure axis +-3" if (k == 1 and nz == 1) else f"{k} x +-3")
        cls[name].append(xi)
    print(f"\nn={n}:  7^n*nu(xi) averaged over the class (uniform spectrum = 1); P1 prediction for flat = 1-(1-g)^k")
    print("class            #freq    codes     Las2     flat    Las2/codes   (Las2-codes)/(flat-codes)")
    for name in sorted(cls):
        v = {nm: float(np.mean([spec[nm][x] for x in cls[name]])) for nm in spec}
        print(f"{name:15s} {len(cls[name]):5d}  {v['codes']:8.4f} {v['Las2']:8.4f} {v['flat']:8.4f}   {v['Las2']/v['codes']:8.4f}     {(v['Las2']-v['codes'])/(v['flat']-v['codes']):+8.3f}")
    for nm in spec:
        Pi = sum((1 - g) ** sum(1 for x in typ(xi) if x == 3) * spec[nm][xi] for xi in itertools.product(range(7), repeat=n)) / N
        print(f"   parity functional Pi = E_nu[(1-g)^k]  {nm}: {Pi:+.4f}")
