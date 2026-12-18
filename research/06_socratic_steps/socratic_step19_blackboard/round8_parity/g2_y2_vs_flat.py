"""Seat gamma, check 2: pair moments of the Las2 optimum of C7^n (n=2,3) and of real codes, in units of the flat
Lovasz ghost:  rho(D) = y2(D) / (y1^2 (1 - eta_n(D))).   Flat ghost has rho = 1 for every non-edge D.
Prediction being tested: the optimum is 'flat corrected only at small k_ne'  (k_ne = # coordinates of D in {+-2,+-3}).
Las2: Stage 41 engine (read-only import).  Codes n=3: search/upper/c7_cube_33_orbits.txt ; n=2: brute force (980 codes)."""
import sys, itertools, collections, json, pathlib
import numpy as np
sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
c1 = np.cos(np.pi / 7); th = 7 * c1 / (1 + c1); r1 = th / 7
eta1 = {0: 1.0, 1: 1.0, 2: 1 - (c1 + np.cos(2 * np.pi / 7)) / c1, 3: 1 - (c1 - np.cos(3 * np.pi / 7)) / c1}
def typ(v): return tuple(sorted(min(int(x) % 7, 7 - int(x) % 7) for x in v))
def kne(t): return sum(1 for x in t if x >= 2)
def eta(t): return float(np.prod([eta1[x] for x in t]))
out = {}
for n in (2, 3):
    N = 7 ** n
    ntype = collections.Counter(typ(v) for v in itertools.product(range(7), repeat=n))
    # codes
    if n == 3:
        tot_w = 0; pair_ct = collections.Counter()
        for line in pathlib.Path("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt").read_text().splitlines():
            if line.startswith("#") or not line.strip(): continue
            f = line.split(); w = int(f[2]); masks = [int(h, 16) for h in f[3:10]]
            pts = [(s, b // 7, b % 7) for s, mk in enumerate(masks) for b in range(49) if mk >> b & 1]
            c = collections.Counter(typ(tuple(a - b for a, b in zip(p, r))) for p in pts for r in pts if p != r)
            for t, k in c.items(): pair_ct[t] += w * k
            tot_w += w
        Mc = 33
    else:
        V = list(itertools.product(range(7), repeat=2))
        adj = lambda p, r: p != r and max(typ((p[0] - r[0], p[1] - r[1]))) <= 1
        codes = []
        def ext(cur, start):
            if len(cur) == 10: codes.append(tuple(cur)); return
            if len(cur) + (49 - start) < 10: return
            for i in range(start, 49):
                if all(not adj(V[i], V[j]) for j in cur): ext(cur + [i], i + 1)
        ext([], 0)
        assert len(codes) == 980
        pair_ct = collections.Counter(); tot_w = len(codes)
        for cd in codes:
            for i in cd:
                for j in cd:
                    if i != j: pair_ct[typ((V[i][0] - V[j][0], V[i][1] - V[j][1]))] += 1
        Mc = 10
    code_y2 = {t: pair_ct[t] / tot_w / ntype[t] / N for t in pair_ct}   # prob(x and x+D both chosen)
    eng = C7FFTWedderburnEngine(n)
    p2t = {(int(i), int(j)): k for k, (i, j) in enumerate(zip(eng.triu_i, eng.triu_j))}
    sol = eng.solve_admm(signed=True, max_iters=3000, rho_init=5.0, alpha=1.0, aa_mem=15, tol=1e-9, log_every=10**9)
    y = sol["y"]; val = eng.N * y[0]
    las = {}
    for s in range(1, eng.n_st):
        D = (2 * eng.st_coords[s]) % 7
        vid = int(eng.VID_rep[eng.triu_to_rep[p2t[(s, s)]], 0])
        las.setdefault(typ(D), []).append(float(y[vid]))
    las = {t: float(np.mean(v)) for t, v in las.items()}
    print(f"\n=== n={n}: Las2 signed = {val:.5f} (r_p={sol['r_p']:.1e}, r_d={sol['r_d']:.1e}); theta^n={th**n:.4f}; codes M={Mc}")
    print("type D     k_ne  #vec  1-eta_n   rho_codes  rho_Las2   Las2/codes")
    rows = []
    for t in sorted(las, key=lambda t: (kne(t), t)):
        f = 1 - eta(t)
        rc = code_y2.get(t, 0.0) / ((Mc / N) ** 2 * f); rl = las[t] / (y[0] ** 2 * f)
        rows.append((t, kne(t), ntype[t], f, rc, rl))
        print(f"{t}  {kne(t)}   {ntype[t]:4d}  {f:7.4f}   {rc:8.4f}   {rl:8.4f}   {(las[t]/code_y2[t] if code_y2.get(t) else float('nan')):7.4f}")
    for k in range(1, n + 1):
        sel = [r for r in rows if r[1] == k]
        w = np.array([r[2] * r[3] for r in sel])
        print(f"  k_ne={k}: flat-weighted mean rho  codes {np.dot(w,[r[4] for r in sel])/w.sum():.4f}   Las2 {np.dot(w,[r[5] for r in sel])/w.sum():.4f}"
              f"   spread(Las2) [{min(r[5] for r in sel):.3f},{max(r[5] for r in sel):.3f}]")
    # parity statistic: sum_D eta_n(D) y2(D) / y1^2  over non-edges (flat value: sum eta(1-eta))
    tot_l = sum(ntype[r[0]] * eta(r[0]) * r[5] * r[3] for r in rows); tot_c = sum(ntype[r[0]] * eta(r[0]) * r[4] * r[3] for r in rows)
    tot_f = sum(ntype[r[0]] * eta(r[0]) * r[3] for r in rows)
    print(f"  parity statistic  sum_D eta_n(D) y2(D)/y1^2 :  flat {tot_f:.4f}   codes {tot_c:.4f}   Las2 {tot_l:.4f}")
    out[n] = dict(val=float(val), rows=[(list(r[0]),) + tuple(float(x) for x in r[1:]) for r in rows])
pathlib.Path("g2_y2_vs_flat.json").write_text(json.dumps(out, indent=1))
