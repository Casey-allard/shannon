"""n = 3: pair statistics of the Las2 optimum of C7^3 versus the uniform mixture of ALL 33-point codes.
a(D) = expected number of x with x and x+D both chosen (D a fixed difference vector), grouped by the
type of D = sorted cyclic distances of its coordinates.
Las2 side: Stage 41 engine (read-only import). Code side: search/upper/c7_cube_33_orbits.txt (complete classification)."""
import sys, itertools, collections
import numpy as np
sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine

def typ(v): return tuple(sorted(min(int(x) % 7, 7 - int(x) % 7) for x in v))
ntype = collections.Counter(typ(v) for v in itertools.product(range(7), repeat=3))

# ---- code side
tot_w = 0; pair_ct = collections.Counter(); n_orb = 0
for line in open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt"):
    if line.startswith("#") or not line.strip(): continue
    f = line.split(); w = int(f[2]); masks = [int(h, 16) for h in f[3:10]]
    pts = [(s, b // 7, b % 7) for s, mk in enumerate(masks) for b in range(49) if mk >> b & 1]
    assert len(pts) == 33
    c = collections.Counter()
    for p in pts:
        for r in pts:
            if p != r:
                t = typ(tuple(a - b for a, b in zip(p, r)))
                assert max(t) >= 2, "not independent"
                c[t] += 1
    for t, k in c.items(): pair_ct[t] += w * k
    tot_w += w; n_orb += 1
print(f"codes: {n_orb} orbits, {tot_w} codes")
code_a = {t: pair_ct[t] / tot_w / ntype[t] for t in pair_ct}

# ---- Las2 side
eng = C7FFTWedderburnEngine(3)
p2t = {}
for k, (i, j) in enumerate(zip(eng.triu_i, eng.triu_j)): p2t[(int(i), int(j))] = k
res = {}
for signed in (False, True):
    sol = eng.solve_admm(signed=signed, max_iters=1200, rho_init=5.0, alpha=1.0, aa_mem=15, tol=1e-8, log_every=10**9)
    y = sol["y"]; val = eng.N * y[0]
    a = {}
    for s in range(1, eng.n_st):
        h = eng.st_coords[s]; D = (2 * h) % 7
        vid = int(eng.VID_rep[eng.triu_to_rep[p2t[(s, s)]], 0])
        assert eng.k_of_orb[vid] == 2
        a.setdefault(typ(D), []).append(eng.N * y[vid])
    res[signed] = (val, {t: (float(np.mean(v)), float(np.ptp(v))) for t, v in a.items()})
    print(f"Las2 {'signed' if signed else 'plus'}: value={val:.5f} r_p={sol['r_p']:.1e} r_d={sol['r_d']:.1e}")

print("\ntype D      #vectors   codes a(D)   Las2+ a(D)   Las2s a(D)   Las2s/codes")
for t in sorted(code_a.keys() | res[True][1].keys()):
    ca = code_a.get(t, 0.0); lp = res[False][1].get(t, (0, 0))[0]; ls = res[True][1].get(t, (0, 0))[0]
    print(f"{t}   {ntype[t]:5d}   {ca:10.5f}   {lp:10.5f}   {ls:10.5f}   {(ls / ca if ca else float('nan')):8.4f}")
for name, d in (("codes", code_a), ("Las2+", {t: v[0] for t, v in res[False][1].items()}), ("Las2s", {t: v[0] for t, v in res[True][1].items()})):
    print(f"{name}: E[N(N-1)] = {sum(d[t] * ntype[t] for t in d):.4f}")
print("max spread within a type (should be ~0):", max(v[1] for v in res[True][1].values()))
