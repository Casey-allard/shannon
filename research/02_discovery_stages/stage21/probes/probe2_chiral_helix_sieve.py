#!/usr/bin/env python3
"""Probe 2: Prime-Inspired Covering-Multiplicity Landscape & Chiral Double-Helix Strands.

Tests:
1. Covering-multiplicity ('divisor-count') landscape m(y) = |N[y] ∩ S| across exact records
   for d = 2 (10), d = 3 (33), d = 4 (108), d = 5 (367) vs random maximal independent sets.
2. Opposite-chirality twisted double-helix strands S = L_+ ⊔ (σ(L_+) + δ) on d = 4, 5, 6
   (det(σ) = -1 or Z_7^x non-residue twist ×3 mod 7) + exact greedy maximal sub-codes.
3. Fibonacci/Sturmian vs periodic chirality-flipping spiral walks on d = 4, 5, 6.
"""
import itertools
import json
import os
import random
import time
import numpy as np

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/probes"
SEEDS = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
W8_JSON = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json"


def check_indep(pts):
    arr = np.asarray(pts, dtype=np.int32) % 7
    n = len(arr)
    uniq = len({tuple(r) for r in arr.tolist()}) == n
    if not uniq:
        return False
    for i in range(0, n, 256):
        D = (arr[i : i + 256, None, :] - arr[None, :, :]) % 7
        close = np.all((D == 0) | (D == 1) | (D == 6), axis=2)
        for a in range(close.shape[0]):
            close[a, i + a] = False
        if close.any():
            return False
    return True


def make_d2_10():
    pts = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    arr = np.array(pts, dtype=int)
    assert check_indep(arr)
    return arr


def load_d3_33():
    w = json.load(open(W8_JSON))
    pts = [coord for h, coord in w["vertices"] if h in (0, 1)]
    arr = np.array(pts, dtype=int) % 7
    assert len(arr) == 33 and check_indep(arr)
    return arr


def lee_l1_weights():
    return np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int32)


def compute_covering_landscape(S, d):
    """Exact m(y) = |N[y] ∩ S| across all 7^d vertices via 1D separable box convolution!"""
    grid = np.zeros((7,) * d, dtype=np.int32)
    grid[tuple(S.T)] = 1
    m = grid.copy()
    for ax in range(d):
        m = m + np.roll(m, 1, axis=ax) + np.roll(m, -1, axis=ax)
    is_s = grid.astype(bool)
    blocked = m[~is_s]
    hist = {int(k): int(v) for k, v in zip(*np.unique(blocked, return_counts=True))}

    # Also compute exact minimum Lee-L1 distance from each y ∉ S to S ∩ N[y]
    # Note: every x in S ∩ N[y] has x - y in {-1, 0, +1}^d, so its Lee-L1 distance is just Hamming weight!
    l1_grid = np.full((7,) * d, 99, dtype=np.int32)
    # Use shift convolutions over N[y] or FFT? Easy: for d<=5 (<=16807v), exact for x in S over 3^d offsets
    offs = np.array(list(itertools.product([-1, 0, 1], repeat=d)), dtype=np.int32)
    offs_l1 = np.sum(np.abs(offs), axis=1)
    min_l1 = np.full((7,) * d, 99, dtype=np.int32)
    for off, w1 in zip(offs, offs_l1):
        nbrs = (S + off[None, :]) % 7
        min_l1[tuple(nbrs.T)] = np.minimum(min_l1[tuple(nbrs.T)], w1)
    blocked_l1 = min_l1[~is_s]
    by_l1 = {}
    for dist in sorted(set(blocked_l1.tolist())):
        vals = blocked[blocked_l1 == dist]
        by_l1[str(dist)] = {
            "count": int(len(vals)),
            "mean_m": round(float(np.mean(vals)), 4),
            "max_m": int(np.max(vals)),
            "frac_m1": round(float(np.mean(vals == 1)), 4),
        }
    return {
        "M": int(len(S)),
        "uncovered_m0": int(np.sum(m == 0)),
        "blocked_count": int(len(blocked)),
        "blocked_mean_m": round(float(np.mean(blocked)), 4),
        "blocked_std_m": round(float(np.std(blocked)), 4),
        "blocked_min_m": int(np.min(blocked)),
        "blocked_max_m": int(np.max(blocked)),
        "frac_m_eq_1": round(float(np.mean(blocked == 1)), 4),
        "frac_m_ge_4": round(float(np.mean(blocked >= 4)), 4),
        "hist": hist,
        "by_min_L1": by_l1,
    }


def random_maximal_is(d, rng):
    """Build a uniform-random permutation greedy maximal IS of C_7^d."""
    nv = 7 ** d
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
    offs = np.array(list(itertools.product([-1, 0, 1], repeat=d)), dtype=np.int32)
    p7 = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int32)
    blocked = np.zeros(nv, dtype=bool)
    order = rng.permutation(nv)
    chosen = []
    for idx in order:
        if not blocked[idx]:
            chosen.append(coords[idx])
            nbrs = (coords[idx][None, :] + offs) % 7
            nidx = nbrs @ p7
            blocked[nidx] = True
    return np.array(chosen, dtype=int)


def is_valid_lin_subspace(basis):
    """Verify every nonzero Z_7 linear combo of basis lies outside {-1,0,1}^d."""
    d = len(basis[0])
    k = len(basis)
    pts = []
    for coeffs in itertools.product(range(7), repeat=k):
        v = [sum(c * b[j] for c, b in zip(coeffs, basis)) % 7 for j in range(d)]
        pts.append(v)
        if any(c != 0 for c in coeffs):
            if all(x in (0, 1, 6) for x in v):
                return False, None
    return True, np.array(pts, dtype=int)


def sample_valid_rank2_lattices(d, n_sample=12, seed=42):
    """Find diverse valid rank-2 (49-vertex) linear spirals L_+ <= Z_7^d."""
    rng = random.Random(seed)
    found = []
    seen = set()
    # Canonical first vector v1 = (1, a1, ...) with at least one non-{0,1,6} coord
    for _ in range(4000):
        v1 = (1, rng.randrange(7), *[rng.randrange(7) for _ in range(d - 2)])
        if all(x in (0, 1, 6) for x in v1):
            continue
        v2 = (0, 1, *[rng.randrange(7) for _ in range(d - 2)])
        if all(x in (0, 1, 6) for x in v2):
            continue
        ok, pts = is_valid_lin_subspace([v1, v2])
        if ok:
            key = frozenset(map(tuple, pts.tolist()))
            if key not in seen:
                seen.add(key)
                found.append((v1, v2, pts))
                if len(found) >= n_sample:
                    break
    return found


def greedy_max_indep_subset(pts_list, rng_trials=12, seed=7):
    arr = np.asarray(pts_list, dtype=np.int32) % 7
    # Deduplicate preserving order
    uniq = []
    seen = set()
    for r in arr.tolist():
        t = tuple(r)
        if t not in seen:
            seen.add(t)
            uniq.append(t)
    arr = np.array(uniq, dtype=np.int32)
    n = len(arr)
    if n == 0:
        return 0
    # Pairwise conflict matrix
    D = (arr[:, None, :] - arr[None, :, :]) % 7
    adj = np.all((D == 0) | (D == 1) | (D == 6), axis=2)
    np.fill_diagonal(adj, False)
    degs = np.sum(adj, axis=1)
    best = 0
    rng = np.random.default_rng(seed)
    # Min-degree first + randomized tie-breaking
    for tr in range(rng_trials):
        if tr == 0:
            order = np.argsort(degs)
        else:
            order = np.argsort(degs + rng.uniform(0, 1.5, size=n))
        used = np.zeros(n, dtype=bool)
        cnt = 0
        for idx in order:
            if not used[idx]:
                cnt += 1
                used |= adj[idx]
                used[idx] = True
        if cnt > best:
            best = cnt
    return best


def double_helix_probe():
    """Test opposite-chirality twisted double-helix strands L_+ ⊔ (σ(L_+) + δ) on d=4,5,6."""
    results = {}
    for d, rec in [(4, 108), (5, 367), (6, 1109)]:
        lattices = sample_valid_rank2_lattices(d, n_sample=10, seed=100 + d)
        # Opposite-chirality twists in Aut(C_7^d) and Z_7^x QNR flip (3 * coord mod 7):
        # 1) B_d element with odd parity of signs + odd perm (det = -1 in B_d, or simple reflection diag(-1,1,1,...))
        # 2) Swap + sign-flip + ×3 QNR twist (note ×3 maps C_7 edges to distance-3 non-edges!)
        perms = []
        # Reflection + cyclic shift:
        perms.append(("det-1_flip0_shift1", lambda pt, d=d: tuple(((-pt[(j + 1) % d]) if j == 0 else pt[(j + 1) % d]) % 7 for j in range(d))))
        # Alternating sign flip ×3 non-residue on odd coords + reversal:
        perms.append(("rev_altsign", lambda pt, d=d: tuple(((-pt[d - 1 - j]) if (j % 2 == 1) else pt[d - 1 - j]) % 7 for j in range(d))))
        # Pure QNR chiral flip ×3 on half coords:
        perms.append(("qnr3_half_shift1", lambda pt, d=d: tuple(((3 * pt[(j + 1) % d]) if (j % 2 == 1) else pt[(j + 1) % d]) % 7 for j in range(d))))
        # Full QNR chiral twist ×3:
        perms.append(("qnr3_all", lambda pt, d=d: tuple((3 * pt[j]) % 7 for j in range(d))))

        nv = 7 ** d
        p7 = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int32)
        offs = np.array(list(itertools.product([-1, 0, 1], repeat=d)), dtype=np.int32)

        best_exact_2strand = 0
        best_subset_2strand = 0
        best_cfg = None

        for v1, v2, L1 in lattices[:6]:
            # Blocked shifts δ for L1: since L1 is a subgroup, L1 - L1 = L1, so bad deltas for L1 vs (L2 + δ)
            # are EXACTLY δ ∈ (L1 + N[0] - L2) mod 7! Even faster: test L2 = σ(L1)
            for pname, fn in perms:
                L2 = np.array([fn(pt) for pt in L1], dtype=int)
                L2_valid = check_indep(L2)
                if d <= 5:
                    # Exact shift sieve across all 7^d shifts δ!
                    # Actually for linear L1, L2: only distinct cosets of L1 matter, or brute mark!
                    bad = np.zeros(nv, dtype=bool)
                    for a in L1:
                        # shifts d where (a - (b + d)) in {-1,0,1}^d => d = a - b - off
                        diff = (a[None, :] - L2) % 7  # 49 x d
                        for off in offs:
                            ds = (diff - off[None, :]) % 7
                            bad[ds @ p7] = True
                    free_deltas = np.where(~bad)[0]
                    if len(free_deltas) > 0:
                        d_idx = int(free_deltas[0])
                        delta = np.array([(d_idx // p7[j]) % 7 for j in range(d)], dtype=int)
                        cand = np.vstack([L1, (L2 + delta[None, :]) % 7])
                        # Deduplicate if overlap
                        uniq = len({tuple(r) for r in cand.tolist()})
                        assert check_indep(np.array(list({tuple(r) for r in cand.tolist()})))
                        if L2_valid and uniq > best_exact_2strand:
                            best_exact_2strand = uniq
                        best_subset_2strand = max(best_subset_2strand, uniq)
                        if best_cfg is None or uniq > best_cfg["size"]:
                            best_cfg = {"size": uniq, "twist": pname, "L2_valid": bool(L2_valid), "exact_free": True, "v1": v1, "v2": v2, "n_free_deltas": int(len(free_deltas))}
                # Also check greedy max independent subset inside L1 ∪ (L2 + δ) across 20 random shifts (for partial interleaving / overlapping QNR)
                rng = random.Random(99 + d)
                for _ in range(12):
                    delta = np.array([rng.randrange(7) for _ in range(d)], dtype=int)
                    union = np.vstack([L1, (L2 + delta[None, :]) % 7])
                    sz = greedy_max_indep_subset(union, rng_trials=8)
                    if sz > best_subset_2strand:
                        best_subset_2strand = sz
                        if best_cfg is None or sz > best_cfg["size"]:
                            best_cfg = {"size": sz, "twist": pname, "L2_valid": bool(L2_valid), "exact_free": False, "v1": v1, "v2": v2}

        # Rank-3 check for d=6 (size 343 per strand!) if any exists
        rank3_best = None
        if d == 6:
            rng = random.Random(2026)
            r3_found = None
            for _ in range(1500):
                b1 = (1, 0, 0, rng.randrange(7), rng.randrange(7), rng.randrange(7))
                b2 = (0, 1, 0, rng.randrange(7), rng.randrange(7), rng.randrange(7))
                b3 = (0, 0, 1, rng.randrange(7), rng.randrange(7), rng.randrange(7))
                ok, pts = is_valid_lin_subspace([b1, b2, b3])
                if ok:
                    r3_found = (b1, b2, b3, pts)
                    break
            if r3_found is not None:
                b1, b2, b3, L1 = r3_found
                best_r3_sub = 0
                best_r3_name = None
                for pname, fn in perms:
                    L2 = np.array([fn(pt) for pt in L1], dtype=int)
                    for trial in range(4):
                        delta = np.array([rng.randrange(7) for _ in range(d)], dtype=int)
                        sz = greedy_max_indep_subset(np.vstack([L1, (L2 + delta[None, :]) % 7]), rng_trials=4)
                        if sz > best_r3_sub:
                            best_r3_sub = sz
                            best_r3_name = pname
                rank3_best = {"basis": [b1, b2, b3], "single_strand": 343, "best_2strand_sub": best_r3_sub, "twist": best_r3_name}

        results[f"d{d}"] = {
            "record_target": rec,
            "single_rank2_strand": 49,
            "exact_conflict_free_2strand_max": best_exact_2strand,
            "best_subset_in_2strand_union": best_subset_2strand,
            "best_cfg": best_cfg,
            "d6_rank3_helix": rank3_best,
        }
    return results


def fibonacci_chiral_walk_probe():
    """Compare Fibonacci-indexed chirality flips vs periodic flips on Z_7^d."""
    fibs = {1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233, 377, 610, 987}
    out = {}
    for d in (4, 5, 6):
        rng = random.Random(77 + d)
        best_fib = 0
        best_per = 0
        # Test 30 spiral steps v with chiral flips s in B_d or ×3 QNR at step n
        for _ in range(30):
            v = np.array([rng.randrange(1, 7) for _ in range(d)], dtype=int)
            if all(x in (0, 1, 6) for x in v):
                continue
            step_len = 343 if d == 6 else (120 if d == 5 else 49)
            for mode in ("fib_sign_flip", "fib_qnr3_shift", "periodic2_sign_flip", "periodic3_shift"):
                pts = []
                cur = np.zeros(d, dtype=int)
                vel = v.copy()
                chir = 1
                for n in range(1, step_len + 1):
                    pts.append(cur.copy())
                    flip = (n in fibs) if mode.startswith("fib") else (n % (2 if "2" in mode else 3) == 0)
                    if flip:
                        if "sign" in mode:
                            vel = (-np.roll(vel, 1)) % 7
                        else:
                            vel = (3 * np.roll(vel, 1)) % 7
                        chir = -chir
                    cur = (cur + vel) % 7
                sz = greedy_max_indep_subset(pts, rng_trials=6)
                if mode.startswith("fib"):
                    best_fib = max(best_fib, sz)
                else:
                    best_per = max(best_per, sz)
        out[f"d{d}"] = {"best_fib_walk_sub": best_fib, "best_periodic_walk_sub": best_per}
    return out


def main():
    t0 = time.time()
    rng = np.random.default_rng(20261207)

    records = [
        ("d2_10", 2, make_d2_10()),
        ("d3_33", 3, load_d3_33()),
        ("d4_108", 4, np.loadtxt(os.path.join(SEEDS, "seed_d4_108.txt"), dtype=int)),
        ("d5_367", 5, np.loadtxt(os.path.join(SEEDS, "seed_d5_367.txt"), dtype=int)),
    ]

    landscape = {}
    for name, d, S in records:
        assert check_indep(S), f"Record {name} failed indep check!"
        rec_stats = compute_covering_landscape(S, d)
        # Compare vs 12 random maximal IS of C_7^d
        rand_means, rand_stds, rand_maxes, rand_M, rand_m1 = [], [], [], [], []
        for _ in range(12):
            R = random_maximal_is(d, rng)
            rs = compute_covering_landscape(R, d)
            rand_M.append(rs["M"])
            rand_means.append(rs["blocked_mean_m"])
            rand_stds.append(rs["blocked_std_m"])
            rand_maxes.append(rs["blocked_max_m"])
            rand_m1.append(rs["frac_m_eq_1"])
        landscape[name] = {
            "record": rec_stats,
            "random_maximal_baseline_n12": {
                "mean_M": round(float(np.mean(rand_M)), 2),
                "mean_blocked_m": round(float(np.mean(rand_means)), 4),
                "mean_blocked_std_m": round(float(np.mean(rand_stds)), 4),
                "mean_blocked_max_m": round(float(np.mean(rand_maxes)), 2),
                "mean_frac_m_eq_1": round(float(np.mean(rand_m1)), 4),
            },
        }

    helix = double_helix_probe()
    fib_walks = fibonacci_chiral_walk_probe()

    out = {
        "covering_multiplicity_landscape": landscape,
        "opposite_chirality_double_helix": helix,
        "fibonacci_vs_periodic_chiral_walks": fib_walks,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = os.path.join(OUT_DIR, "probe2_chiral_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
