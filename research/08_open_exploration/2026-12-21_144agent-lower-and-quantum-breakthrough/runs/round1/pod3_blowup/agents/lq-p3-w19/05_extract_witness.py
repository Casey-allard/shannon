#!/usr/bin/env python3
"""Step 5: extract the 2D-fiber gain-1 solution, build M=368 witness, verify twice.

Outputs:
  lq-p3-w19-discrete_z7-d5-M368-v1.json   (WITNESS_FORMAT.md)
  results_witness.json
  witness_verification_log.txt (also printed)
"""
import hashlib
import itertools
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"
D = 5
N = 7 ** D
OFFSETS = list(itertools.product((-1, 0, 1), repeat=D))
WITNESS_PATH = HERE / "lq-p3-w19-discrete_z7-d5-M368-v1.json"


def encode(pt):
    idx = 0
    for x in pt:
        idx = idx * 7 + x
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def load_seed():
    pts = []
    for line in SEED.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in line.split()))
    return pts


def conflicts(p, q):
    for a, b in zip(p, q):
        d = abs(a - b) % 7
        if 2 <= d <= 5:
            return False
    return True


def max_indep_bnb(pts):
    n = len(pts)
    if n == 0:
        return 0, []
    adjc = [0] * n
    for i in range(n):
        pi = pts[i]
        m = 0
        for j in range(n):
            if i == j:
                continue
            ok = False
            for a, b in zip(pi, pts[j]):
                d = abs(a - b) % 7
                if 2 <= d <= 5:
                    ok = True
                    break
            if ok:
                m |= 1 << j
        adjc[i] = m
    best_size = 0
    best_mask = 0

    def expand(Rsize, Rmask, P):
        nonlocal best_size, best_mask
        if P == 0:
            if Rsize > best_size:
                best_size = Rsize
                best_mask = Rmask
            return
        order = []
        bounds = []
        uncolored = P
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                bounds.append(color)
                uncolored &= ~b
                avail &= ~b & ~adjc[v]
        for i in range(len(order) - 1, -1, -1):
            if Rsize + bounds[i] <= best_size:
                return
            v = order[i]
            bv = 1 << v
            newP = P & adjc[v]
            if newP:
                expand(Rsize + 1, Rmask | bv, newP)
            else:
                if Rsize + 1 > best_size:
                    best_size = Rsize + 1
                    best_mask = Rmask | bv
            P &= ~bv

    expand(0, 0, (1 << n) - 1)
    chosen = [pts[i] for i in range(n) if (best_mask >> i) & 1]
    return best_size, chosen


def verify_two_methods(points, d=D):
    Nloc = 7 ** d
    M = len(points)
    assert M == len(set(points)), "duplicate points"
    for p in points:
        assert len(p) == d and all(0 <= x < 7 for x in p)

    def enc(pt):
        idx = 0
        for x in pt:
            idx = idx * 7 + x
        return idx

    # Method (i): big-integer bitset of selected centers; for each center p,
    # N[p] = {q : cyclic dist <=1 all coords} (3^d points) must intersect the
    # selected bitset in exactly {p}.  (Closed boxes may overlap; they need not
    # be disjoint.)
    S = 0
    for p in points:
        S |= 1 << enc(p)
    box_ok = True
    for p in points:
        box = 0
        for off in itertools.product((-1, 0, 1), repeat=d):
            q = tuple((p[k] + off[k]) % 7 for k in range(d))
            box |= 1 << enc(q)
        if (S & box) != (1 << enc(p)):
            box_ok = False
            break
    # Method (ii): independent direct O(M^2) cyclic Chebyshev pairwise loop.
    pair_ok = True
    min_cheb = 99
    for i in range(M):
        for j in range(i + 1, M):
            cheb = 0
            for a, b in zip(points[i], points[j]):
                delta = abs(a - b) % 7
                cd = delta if delta <= 3 else 7 - delta
                if cd > cheb:
                    cheb = cd
            if cheb < min_cheb:
                min_cheb = cheb
            if cheb < 2:
                pair_ok = False
                break
        if not pair_ok:
            break
    return box_ok, pair_ok, min_cheb


def main():
    t0 = time.time()
    seed = load_seed()
    M0 = len(seed)
    seed_index = {encode(p): i for i, p in enumerate(seed)}

    sig = [0] * N
    for i, p in enumerate(seed):
        bit = 1 << i
        for off in OFFSETS:
            q = tuple((p[k] + off[k]) % 7 for k in range(D))
            sig[encode(q)] |= bit

    improvements = []
    best_overall = (-10, None)
    best_gain = -10

    for F in itertools.combinations(range(D), 2):
        fixed_coords = [j for j in range(D) if j not in F]
        for fixed_vals in itertools.product(range(7), repeat=len(fixed_coords)):
            fiber_pts = []
            for free_vals in itertools.product(range(7), repeat=2):
                p = [0] * D
                for c, val in zip(F, free_vals):
                    p[c] = val
                for c, val in zip(fixed_coords, fixed_vals):
                    p[c] = val
                fiber_pts.append(tuple(p))
            fiber_idx = [encode(p) for p in fiber_pts]
            fiber_seedmask = 0
            removed_idx = []
            for ix in fiber_idx:
                if ix in seed_index:
                    removed_idx.append(ix)
                    fiber_seedmask |= 1 << seed_index[ix]
            allowed_out = [ix for ix in fiber_idx
                           if ix not in seed_index and (sig[ix] & ~fiber_seedmask) == 0]
            allowed_idx = removed_idx + allowed_out
            pts = [decode(ix) for ix in allowed_idx]
            al, chosen = max_indep_bnb(pts)
            gain = al - len(removed_idx)
            if gain > best_gain:
                best_gain = gain
            if gain > 0:
                removed_set = set(removed_idx)
                kept = [p for p in seed if encode(p) not in removed_set]
                full = kept + chosen
                improvements.append({
                    "F": list(F), "fixed_coords": fixed_coords,
                    "fixed_vals": list(fixed_vals),
                    "removed_seed_vertex_indices": removed_idx,
                    "removed_seed_points": [list(decode(ix)) for ix in removed_idx],
                    "n_removed": len(removed_idx),
                    "allowed_out_count": len(allowed_out),
                    "alpha_allowed": al, "gain": gain,
                    "M_full": len(full),
                    "chosen": [list(p) for p in chosen],
                })
                if len(full) > best_overall[0]:
                    best_overall = (len(full), full)

    print("improving 2D fibers:", len(improvements))
    for imp in improvements:
        print(json.dumps({k: imp[k] for k in ["F", "fixed_coords", "fixed_vals", "n_removed",
                                              "allowed_out_count", "alpha_allowed", "gain", "M_full"]}))
    if not improvements:
        out = {"d": D, "seed_M": M0, "improving_2d_fibers": 0,
               "max_gain": best_gain,
               "note": "exhaustive 2D coordinate fiber release found no gain>0; no witness written",
               "elapsed_s": round(time.time() - t0, 3)}
        (HERE / "results_fiber2D.json").write_text(json.dumps(out, indent=2) + "\n")
        (HERE / "witness_verification_log.txt").write_text("NO M=368 WITNESS FROM 2D FIBERS: exhaustive scan, max_gain=0\n")
        print(json.dumps(out, indent=2))
        return
    assert best_overall[0] >= 368
    M, full = best_overall
    full = sorted(full)
    assert len(full) == M and len(set(full)) == M

    box_ok, pair_ok, min_cheb = verify_two_methods(full, D)
    assert box_ok and pair_ok and min_cheb >= 2

    # Exact baseline inequality: M * 10^(16*d) > 32588407547461085^d
    BASE_NUM = 32588407547461085
    lhs = M * 10 ** (16 * D)
    rhs = BASE_NUM ** D
    beats_baseline = lhs > rhs
    assert beats_baseline

    # write WITNESS_FORMAT JSON
    wdoc = {
        "witness_id": "lq-p3-w19-discrete_z7-d5-M368-v1",
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": M,
        "points": [list(p) for p in full],
        "source": {
            "pod": "pod3_blowup",
            "agent": "lq-p3-w19",
            "method": "exact 2D coordinate-fiber release from seeds/d5_M367.txt: fix 3 coordinates, delete the seed points in that 7x7 fiber, restrict to vertices with no conflict with the fixed outside seed (conflict signature subset of fiber), solve exact maximum independent set by branch-and-bound on the complement with greedy-coloring bound",
        },
        "notes": "M=368 exact independent set in C7^{boxtimes 5}; obtained from the unique improving 2D fiber of the 3430 coordinate 2D fibers. Box/bitmask check I & N[p] == {p} for all p and independent pairwise cyclic Chebyshev check (min Chebyshev distance >= 2) both pass. Beats certified baseline 3.2588407547461085 at d=5: 368*10^80 > 32588407547461085^5.",
    }
    WITNESS_PATH.write_text(json.dumps(wdoc, indent=2) + "\n")
    sha = hashlib.sha256(WITNESS_PATH.read_bytes()).hexdigest()

    results = {
        "d": D, "seed_M": M0, "new_M": M,
        "improving_fibers": improvements,
        "witness_path": str(WITNESS_PATH),
        "witness_sha256": sha,
        "claimed_M": M,
        "distinct_points": len(set(full)),
        "box_bitmask_check_pass": box_ok,
        "direct_cyclic_pairwise_check_pass": pair_ok,
        "min_pairwise_cyclic_chebyshev": min_cheb,
        "baseline_inequality": {
            "M_times_10_pow_16d": str(lhs),
            "baseline_num_pow_d": str(rhs),
            "M_times_10_pow_16d_gt_baseline": beats_baseline,
        },
        "elapsed_s": round(time.time() - t0, 3),
    }
    (HERE / "results_witness.json").write_text(json.dumps(results, indent=2) + "\n")
    log = []
    log.append(f"witness={WITNESS_PATH}")
    log.append(f"sha256={sha}")
    log.append(f"M={M} distinct={len(set(full))} d={D}")
    log.append(f"method_i_box_bitmask_pass={box_ok}")
    log.append(f"method_ii_direct_cyclic_pairwise_pass={pair_ok}")
    log.append(f"min_pairwise_cyclic_chebyshev={min_cheb}")
    log.append(f"baseline_exact_inequality={lhs} > {rhs} : {beats_baseline}")
    (HERE / "witness_verification_log.txt").write_text("\n".join(log) + "\n")
    print("\n".join(log))


if __name__ == "__main__":
    main()
