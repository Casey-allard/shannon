#!/usr/bin/env python3
"""p99-w3: multi-coset / multi-column map bounds and independent searches.

(1) Exact penalty thresholds for raising an n21 single-step effective p above
    the fixed point p*.
(2) Conditional rank>=2 no-gain theorem (uses the rank-1 atom-probability
    concentration H*=max_{a!=0,c} P(a.y=c); we independently search H*).
(3) Independent rank-1 exhaustive pairs + random dense search on B=n21 coset 0.
(4) Independent random rank-2/3/7 multi-column map tests with direct full
    n21 spectrum lookup.
(5) Same tests on B=n63? (high dimensional; use formula q-distribution for
    columns along the two low directions only -- addressed in docs).
"""
import sys, json, time
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w3_lib as L
OUT = L.OUT
t0 = time.time()
getcontext().prec = 110
u = 1.0 / (2.0 * np.cos(np.pi / 7.0))
e3 = json.loads((OUT/"03_n63_exact.json").read_text())
D = lambda s: Decimal(s)
R0 = D(e3["R21"]["0"]); Rmin = D(e3["R21"]["1"]); delta = R0 - Rmin
pstar = D(e3["pstar21"]); gamma21 = D(e3["gamma21"]); gamma63 = D(e3["gamma63"])
R21 = [D(e3["R21"][str(c)]) for c in range(7)]
L2 = R21[2] - R0; L3 = R21[3] - R0
Rspec = np.load(Path(__file__).resolve().parents[5]/"phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy")
loss_min = D(repr(float(Rspec[(Rspec > float(R0) + 1e-12)].min() - float(R0))))
# exact high-coset losses from our Decimal values
L2d = R21[2]-R0; L3d = R21[3]-R0
ds = lambda x, n=60: format(x, f'.{n}f')
print("delta =", ds(delta, 70)); print("L2 =", ds(L2d, 70)); print("L3 =", ds(L3d, 70)); print("loss_min(table) =", loss_min)

# ---------------- thresholds
# effective p needed to make rate (R0 - delta*p)/21 equal gamma21
p_req21 = (R0 - Decimal(21) * gamma21) / delta
# max bad-coset mass (loss >= loss_min) allowing gain > delta*p*
bad_cap = delta * (1 - pstar) / (delta + loss_min)
# same with L2 as minimal high loss (in-span 2t* cosets)
bad_cap_L2 = delta * (1 - pstar) / (delta + L2d)
Hmax = Decimal("0.909081")  # prior Phase98 numerical rank1 concentration (empty-search)
gain_rank2_bound = delta * (1 - (1 - Hmax)) - loss_min * (1 - Hmax)  # = delta*Hmax - loss_min*(1-Hmax)
print("p_req21 - p* =", ds(p_req21 - pstar, 70))
print("bad_cap (loss_min) =", ds(bad_cap, 70))
print("bad_cap (L2) =", ds(bad_cap_L2, 70))
print("rank>=2 no-gain bound at H*=0.909081: delta*H* - loss_min*(1-H*) =", ds(gain_rank2_bound, 50))
print("P_bad >= 1-H* =", Hmax and ds(1 - Hmax, 10))

# ---------------- load n21 coset rows (coset 0 and +t*)
rows0, wt0 = L.coset_rows(0)
rows1, wt1 = L.coset_rows(1)
w0 = u ** wt0.astype(np.float64); Z0 = w0.sum()
w1 = u ** wt1.astype(np.float64); Z1 = w1.sum()
r_float = [float(x) for x in R21]
r_vec = np.array(r_float)

def eval_dist(P, label=""):
    """P length-7 probability vector for a.y values; choose best shift tA along t*."""
    best = 1e9; bt = None
    for tA in range(7):
        E = sum(P[c] * r_float[(tA + c) % 7] for c in range(7))
        if E < best: best = E; bt = tA
    gain = r_float[0] - best
    return gain, bt

def eval_zero(P):
    """Zero-coset (tA=0) expected gain of R_new: E directly R_A(a.y t*)."""
    E = sum(P[c] * r_float[c] for c in range(7))
    return r_float[0] - E

# ---------------- rank1: coordinate, pairs exhaustive, random dense, coordinate ascent
print("\n--- rank1 search on B=n21 coset 0 ---", flush=True)
best_single = (0, None); best_single_z = (0, None)
for j in range(21):
    for c in range(1, 7):
        v = (c * rows0[:, j].astype(np.int64)) % 7
        P = np.bincount(v, weights=w0, minlength=7) / Z0
        g, t = eval_dist(P); gz = eval_zero(P)
        if g > best_single[0]: best_single = (g, ("single", j, c, t))
        if gz > best_single_z[0]: best_single_z = (gz, ("single", j, c))
print("best single coord", best_single, "delta*p0max=", float(delta) * 0.4968534945908336, flush=True)
best_pair = (0, None); best_pair_z = (0, None); n_pair = 0
for j in range(21):
    aj = rows0[:, j].astype(np.int64)
    for k in range(j + 1, 21):
        ak = rows0[:, k].astype(np.int64)
        for c1 in range(1, 7):
            for c2 in range(1, 7):
                v = (c1 * aj + c2 * ak) % 7
                P = np.bincount(v, weights=w0, minlength=7) / Z0
                g, t = eval_dist(P); gz = eval_zero(P)
                n_pair += 1
                if g > best_pair[0]: best_pair = (g, ("pair", j, k, c1, c2, t))
                if gz > best_pair_z[0]: best_pair_z = (gz, ("pair", j, k, c1, c2))
print("exhaustive pairs n=", n_pair, "best shift", best_pair, "best zero-shift", best_pair_z, "sec", round(time.time()-t0, 1), flush=True)
# random dense
rng = np.random.default_rng(9903)
best_rand = (0, None); best_rand_z = (0, None); maxatom = (0, None)
for it in range(6000):
    a = rng.integers(0, 7, size=21).astype(np.int64)
    if not a.any(): continue
    v = (rows0 @ a) % 7
    cnt = np.bincount(v, weights=w0, minlength=7) / Z0
    ma = cnt.max()
    if ma > maxatom[0]: maxatom = (float(ma), a.tolist())
    g, t = eval_dist(cnt); gz = eval_zero(cnt)
    if g > best_rand[0]: best_rand = (g, ("random", t, a.tolist()))
    if gz > best_rand_z[0]: best_rand_z = (gz, a.tolist())
print("random dense 6000: best shift gain", best_rand[0], "best zero-shift", best_rand_z[0], "max atom", maxatom[0], flush=True)
# coordinate ascent from best random and from single
best_any = max([best_single[0], best_pair[0], best_rand[0]])
start = best_rand[1][2] if best_rand[1] else [0]*21
a = np.array(start, dtype=np.int64)
v = (rows0 @ a) % 7; P = np.bincount(v, weights=w0, minlength=7) / Z0; cur = eval_dist(P)[0]
for it in range(300):
    improved = False
    for j in rng.permutation(21):
        old = int(a[j]); bestv = cur; besta = old
        row = rows0[:, j].astype(np.int64)
        for nv in range(7):
            if nv == old: continue
            v2 = (v + (nv - old) * row) % 7
            P2 = np.bincount(v2, weights=w0, minlength=7) / Z0
            g2 = eval_dist(P2)[0]
            if g2 > bestv + 1e-15: bestv = g2; besta = nv
        if besta != old:
            v = (v + (besta - old) * row) % 7; cur = bestv; a[j] = besta; improved = True
    if not improved: break
print("coordinate ascent from random best: gain", cur, "coord-opt baseline", best_single[0], flush=True)
# random atom maximum search (H* support)
rng2 = np.random.default_rng(9911)
maxatom2 = maxatom[0]
for it in range(4000):
    a = rng2.integers(0, 7, size=21).astype(np.int64)
    if not a.any(): continue
    v = (rows0 @ a) % 7
    ma = float((np.bincount(v, weights=w0, minlength=7) / Z0).max())
    if ma > maxatom2: maxatom2 = ma
print("random atom max over ~10000 dense functionals:", maxatom2, flush=True)

# ---------------- random multi-column maps rank k
print("\n--- random rank-k column maps U: F7^21 -> F7^7 ---", flush=True)
N = 7 ** 7
def eval_U(U):
    syn = (rows0 @ U.T) % 7  # (m,7)
    codes = np.zeros(len(rows0), dtype=np.int64); mul = 1
    for j in range(7):
        codes += syn[:, j] * mul; mul *= 7
    E = float(np.dot(w0, Rspec[codes]) / Z0)
    return r_float[0] - E, E

base_gain, base_E = eval_U(np.zeros((7, 21), dtype=np.int64))
res = {}
for k in (1, 2, 3, 4, 7):
    best = (1e9, None); gains = []
    ntests = 300 if k <= 3 else 100
    for it in range(ntests):
        # random rank-k map via random product A(kx21)*B(7xk)
        A = rng.integers(0, 7, size=(k, 21)).astype(np.int64)
        B = rng.integers(0, 7, size=(7, k)).astype(np.int64)
        U = (B @ A) % 7
        if np.linalg.matrix_rank(U) < 1: continue
        g, E = eval_U(U)
        gains.append(g)
        if E < best[0]: best = (E, g)
    res[k] = dict(n=ntests, best_E=best[0], best_gain=best[1],
                  mean_gain=float(np.mean(gains)), max_gain=float(np.max(gains)))
    print(f"rank {k}: best gain {best[1]:.8g}, max gain {np.max(gains):.8g}, mean {np.mean(gains):.8g}", flush=True)
# structured rank-2: U = columns along t* plus one perpendicular direction
tstar = L.TSTAR.astype(np.int64)
best_struct = (1e9, None)
for it in range(400):
    # choose a scalar functional a (sparse) for t* component and perturb one output row? construct
    # U = t* a^T + v b^T where v has support outside span(t*) coordinate1
    a = rng.integers(-1, 2, size=21).astype(np.int64)
    b = rng.integers(-1, 2, size=21).astype(np.int64)
    v = np.zeros(7, dtype=np.int64); v[1] = int(rng.integers(1, 7))  # outside span(t*)
    U = (np.outer(tstar, a) + np.outer(v, b)) % 7
    g, E = eval_U(U)
    if E < best_struct[0]: best_struct = (E, g)
print("structured rank2 (t* a + e1 b): best gain", best_struct[1], flush=True)

out = dict(
    delta=ds(delta, 80), L2=ds(L2d, 80), L3=ds(L3d, 80), loss_min=float(loss_min),
    pstar=ds(pstar, 80), gamma21=ds(gamma21, 80),
    p_req21_minus_pstar=ds(p_req21 - pstar, 80),
    bad_cap_lossmin=ds(bad_cap, 80), bad_cap_L2=ds(bad_cap_L2, 80),
    Hmax_assumed=float(Hmax), rank_ge2_bound_gain=ds(gain_rank2_bound, 60),
    P_bad_min_for_rank_ge2=ds(1-Hmax, 30),
    rank1=dict(single_gain=best_single[0], single_meta=str(best_single[1]),
               single_zero_gain=best_single_z[0], single_zero_meta=str(best_single_z[1]),
               pair_gain=best_pair[0], pair_meta=str(best_pair[1]),
               pair_zero_gain=best_pair_z[0], pair_zero_meta=str(best_pair_z[1]),
               random_gain=best_rand[0], random_meta=str(best_rand[1])[:200],
               random_zero_gain=best_rand_z[0],
               ascent_gain=float(cur), max_atom_random=maxatom2),
    multi=res, structured_rank2_best_gain=best_struct[1],
    elapsed=round(time.time()-t0, 1)
)
(OUT/"05_maps_bounds.json").write_text(json.dumps(out, indent=1))
print("saved; elapsed", out["elapsed"], flush=True)
