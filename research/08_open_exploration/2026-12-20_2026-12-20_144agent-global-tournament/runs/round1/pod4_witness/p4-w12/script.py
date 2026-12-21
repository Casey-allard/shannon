#!/usr/bin/env python3
"""p4-w12: deterministic construction and diagnostics of flat-spectrum
independent sets in C_7^{boxtimes d}, d=4,5,6,7.

All independence claims are checked by exact integer bit-mask arithmetic.
All Fourier diagnostics are double-precision FFT (numerical, not exact).

Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Prints one JSON object to stdout.  Also (re)writes witnesses/*.txt.
"""
import hashlib
import itertools
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
WITNESS_DIR = BASE / "witnesses"
DATA_DIR = BASE.parent / "data"

# Deterministic construction parameters.
CONSTRUCTION = {
    4: {"greedy_seed": 4, "walk_seed": 104, "plateau_iters": 100000},
    5: {"greedy_seed": 5, "walk_seed": 105, "plateau_iters": 100000},
    6: {"greedy_seed": 6, "walk_seed": 106, "plateau_iters": 100000},
    7: {"greedy_seed": 7, "walk_seed": 107, "plateau_iters": 100000},
}

RECORD_FILES = [
    ("seed_d4_108.txt", 4),
    ("seed_d5_367.txt", 5),
    ("seed_d6_1109.txt", 6),
    ("seed_d7_3686.txt", 7),
    ("d7_WIT_STRIKE3_3670_coords.txt", 7),
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def coord_arrays(d):
    """coords[j, v] = j-th base-7 digit (least significant first) of v."""
    N = 7 ** d
    idx = np.arange(N, dtype=np.int64)
    coords = np.empty((d, N), dtype=np.int8)
    for j in range(d):
        coords[j] = (idx // (7 ** j)) % 7
    return coords


def offsets_choice(d):
    """All {-1,0,+1}^d offsets except zero, encoded 0,1,2."""
    return np.array(
        [o for o in itertools.product((0, 1, 2), repeat=d) if any(x != 1 for x in o)],
        dtype=np.int8,
    )


def greedy_fast(d, rng, coords):
    """Random-permutation greedy maximal independent set in C7^{boxtimes d}."""
    N = 7 ** d
    offs = np.array(
        [o for o in itertools.product((-1, 0, 1), repeat=d) if any(x != 0 for x in o)],
        dtype=np.int16,
    )
    powers = np.array([7 ** j for j in range(d)], dtype=np.int64)
    allowed = np.ones(N, dtype=bool)
    perm = rng.permutation(N)
    chosen = []
    for v in perm:
        v = int(v)
        if not allowed[v]:
            continue
        chosen.append(v)
        c = coords[:, v].astype(np.int16)
        nb = ((c[None, :] + offs) % 7) @ powers
        allowed[nb] = False
    return np.array(chosen, dtype=np.int64)


class Grower:
    """Precomputed shift tables for fast neighborhood computation on Z_7^d."""

    def __init__(self, d, coords):
        self.d = d
        self.N = 7 ** d
        self.coords = coords
        offs = offsets_choice(d)
        self.nb_count = len(offs)
        self.deltas = []
        for j in range(d):
            p = 7 ** j
            arr = np.empty((7, self.nb_count), dtype=np.int64)
            for a in range(7):
                o = offs[:, j].astype(np.int64) - 1
                newa = (a + o) % 7
                arr[a] = (newa - a) * p
            self.deltas.append(arr)

    def nb(self, v):
        nb = np.full(self.nb_count, v, dtype=np.int64)
        for j in range(self.d):
            a = int(self.coords[j, v])
            nb += self.deltas[j][a]
        return nb

    def adjacent(self, u, w):
        diff = (self.coords[:, u].astype(np.int16) - self.coords[:, w].astype(np.int16)) % 7
        return bool(np.all((diff <= 1) | (diff >= 6)))


def build_c(I, gr):
    c = np.zeros(gr.N, dtype=np.int16)
    for v in I:
        nb = gr.nb(int(v))
        c[nb] += 1
    return c


def grow_one_to_two(d, I, gr, rng, max_passes=30, verbose=False):
    """One 1->2 swap pass: remove v in I, greedily add a non-adjacent pair
    from vertices whose only blocker was v.  Net size increase +1 per swap."""
    I = list(map(int, I))
    c = build_c(I, gr)
    t0 = time.time()
    for p in range(max_passes):
        improved = 0
        order = rng.permutation(len(I))
        doomed = set()
        for oi in order:
            v = I[int(oi)]
            if v in doomed:
                continue
            nb_v = gr.nb(v)
            cand = nb_v[c[nb_v] == 1]
            if len(cand) < 2:
                continue
            c[nb_v] -= 1
            pair = None
            cand = cand[rng.permutation(len(cand))]
            for i in range(len(cand)):
                w1 = int(cand[i])
                if c[w1] != 0:
                    continue
                for k in range(i + 1, len(cand)):
                    w2 = int(cand[k])
                    if c[w2] != 0:
                        continue
                    if not gr.adjacent(w1, w2):
                        pair = (w1, w2)
                        break
                if pair:
                    break
            if pair is None:
                c[nb_v] += 1
                continue
            w1, w2 = pair
            c[gr.nb(w1)] += 1
            c[gr.nb(w2)] += 1
            doomed.add(v)
            I.append(w1)
            I.append(w2)
            improved += 1
        I = [x for x in I if x not in doomed]
        assert len(I) == len(set(I))
        if verbose:
            print(f"d={d} grow pass={p} improved={improved} M={len(I)} t={time.time()-t0:.1f}", file=sys.stderr)
        if improved == 0:
            break
    return np.array(sorted(I), dtype=np.int64)


def plateau_grow(d, I, gr, rng, iters):
    """Random walk on maximal independent sets via 1->k greedy fill.
    Pick v in I; remove it; greedily add non-adjacent vertices whose unique
    blocker was v.  If >=2 added the size grows; if 1 added it is a plateau
    (1->1) swap."""
    I = list(map(int, I))
    N = gr.N
    M = len(I)
    pos = np.full(N, -1, dtype=np.int32)
    pos[np.array(I, dtype=np.int64)] = np.arange(M, dtype=np.int32)
    c = build_c(I, gr)
    grown = 0
    plateau = 0
    for it in range(1, iters + 1):
        v = I[int(rng.integers(M))]
        nb_v = gr.nb(v)
        cand = nb_v[c[nb_v] == 1]
        if len(cand) == 0:
            continue
        c[nb_v] -= 1
        cand = cand[rng.permutation(len(cand))]
        added = []
        for w in cand:
            w = int(w)
            if c[w] != 0:
                continue
            added.append(w)
            c[gr.nb(w)] += 1
        w0 = added[0]
        i = int(pos[v])
        I[i] = w0
        pos[w0] = i
        pos[v] = -1
        for w in added[1:]:
            pos[w] = M
            I.append(w)
            M += 1
        if len(added) >= 2:
            grown += 1
        else:
            plateau += 1
    return np.array(sorted(I), dtype=np.int64), grown, plateau


def indices_to_coords(idx, d):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.empty((len(idx), d), dtype=np.int64)
    tmp = idx.copy()
    for j in range(d):
        out[:, j] = tmp % 7
        tmp //= 7
    return out


def coords_to_indices(arr, d):
    arr = np.asarray(arr, dtype=np.int64)
    assert arr.ndim == 2 and arr.shape[1] == d
    pw = np.array([7 ** j for j in range(d)], dtype=np.int64)
    return (arr * pw[None, :]).sum(axis=1)


def verify_exact_bitmask(coords, d):
    """Exact conflict count via Python big-int masks over positions in the set.

    For each position i, conflict_mask(i) = AND_j (B[j][c_j-1] | B[j][c_j] |
    B[j][c_j+1]) minus self.  A pair is conflicting iff all coordinate
    differences lie in {-1,0,1} mod 7.  Returns ordered/unordered counts.
    """
    coords = np.asarray(coords, dtype=np.int64)
    M = len(coords)
    masks = [[0] * 7 for _ in range(d)]
    for i in range(M):
        bit = 1 << i
        row = coords[i]
        for j in range(d):
            masks[j][int(row[j])] |= bit
    ordered = 0
    per_vertex_conflict_counts = []
    for i in range(M):
        row = coords[i]
        m = (1 << M) - 1
        for j in range(d):
            a = int(row[j])
            m &= masks[j][(a - 1) % 7] | masks[j][a] | masks[j][(a + 1) % 7]
        m &= ~(1 << i)
        k = m.bit_count()
        ordered += k
        per_vertex_conflict_counts.append(k)
    assert ordered % 2 == 0
    return {
        "M": M,
        "ordered_conflicting_pairs": ordered,
        "conflicting_unordered_pairs": ordered // 2,
        "vertices_with_conflict": int(sum(1 for x in per_vertex_conflict_counts if x > 0)),
        "method": "exact Python big-int coordinate bitmasks over positions in the set",
    }


def parse_coordinate_file(path, d):
    rows = []
    bad = 0
    duplicates = 0
    seen = set()
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(x) for x in s.replace(",", " ").split()]
            if len(vals) != d or any((v < 0 or v > 6) for v in vals):
                bad += 1
                continue
            t = tuple(vals)
            if t in seen:
                duplicates += 1
            seen.add(t)
            rows.append(vals)
    coords = np.array(rows, dtype=np.int64)
    return coords, {"parsed_rows": len(rows), "out_of_range_or_malformed": bad, "duplicate_rows": duplicates, "unique_rows": len(seen)}


def gf7_rank(rows, d):
    """Rank over F_7 of an array of frequency vectors."""
    A = [[int(x) % 7 for x in r] for r in rows]
    rank = 0
    m = len(A)
    for col in range(d):
        piv = None
        for r in range(rank, m):
            if A[r][col] % 7 != 0:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], 5, 7)  # inverse mod 7
        A[rank] = [(x * inv) % 7 for x in A[rank]]
        for r in range(m):
            if r != rank and A[r][col] % 7 != 0:
                fac = A[r][col] % 7
                A[r] = [(A[r][c] - fac * A[rank][c]) % 7 for c in range(d)]
        rank += 1
        if rank == m:
            break
    return rank


def fourier_diagnostics(d, idx):
    N = 7 ** d
    M = len(idx)
    f = np.zeros(N, dtype=np.float64)
    f[idx] = 1.0
    F = np.fft.fftn(f.reshape((7,) * d))
    absF = np.abs(F).ravel()
    # mode digits
    kflat = np.arange(N, dtype=np.int64)
    digs = np.zeros((N, d), dtype=np.int8)
    tmp = kflat.copy()
    for j in range(d):
        digs[:, j] = tmp % 7
        tmp //= 7
    P = absF ** 2
    totP = P.sum()
    delta = M / N
    Fnz = absF.copy()
    Fnz[0] = 0.0
    imax = int(np.argmax(Fnz))
    maxabs = float(Fnz[imax])
    max_digits = [int(x) for x in digs[imax]]
    L4raw = float((absF ** 4).sum())
    normL4 = L4raw / (N ** 4)
    dc = M / N
    L4_ratio = L4raw / (M ** 4)
    parsel_err = float(abs(totP - N * M) / (N * M))
    # effective support = (sum |fhat|^2)^2 / sum |fhat|^4
    effsupport = float((totP ** 2) / L4raw)
    # B0 boxes
    in_pm2 = np.ones(N, dtype=bool)
    in_pm1 = np.ones(N, dtype=bool)
    for j in range(d):
        dj = digs[:, j].astype(np.int16)
        in_pm2 &= (dj <= 2) | (dj >= 5)
        in_pm1 &= (dj == 0) | (dj == 1) | (dj == 6)
    B0_pm2_mass = float(P[in_pm2].sum() / totP)
    B0_pm1_mass = float(P[in_pm1].sum() / totP)
    # weight classes
    hw = (digs != 0).sum(axis=1)
    hamming_mass = [float(P[hw == b].sum() / totP) for b in range(d + 1)]
    pm3 = ((digs == 3) | (digs == 4)).sum(axis=1)
    pm3_mass = [float(P[pm3 == b].sum() / totP) for b in range(d + 1)]
    # heavy-mode thresholds (ratio to DC=M), k != 0
    heavy = {}
    for t in (0.5, 0.25, 0.1, 0.05):
        sel = (Fnz / M) > t
        rows = digs[sel]
        heavy[f"|F(k)|/M>{t}"] = {
            "count": int(sel.sum()),
            "F7_rank": gf7_rank(rows, d) if len(rows) else 0,
            "parseval_mass_fraction": float(P[sel].sum() / totP),
        }
    # relative-to-peak thresholds (guaranteed nonempty for a peak)
    rel = {}
    for t in (0.5, 0.25, 0.1):
        sel = Fnz > t * maxabs
        rows = digs[sel]
        rel[f"|F(k)|>{t}*max_nonDC"] = {
            "count": int(sel.sum()),
            "F7_rank": gf7_rank(rows, d) if len(rows) else 0,
            "parseval_mass_fraction": float(P[sel].sum() / totP),
        }
    # top modes list
    order = np.argsort(-Fnz)[:10]
    top = [
        {"k": [int(x) for x in digs[int(o)]], "absF": float(Fnz[int(o)]), "absF_over_M": float(Fnz[int(o)] / M)}
        for o in order
        if Fnz[int(o)] > 0
    ]
    return {
        "d": d,
        "N": N,
        "M": M,
        "density": delta,
        "rate": float(M ** (1.0 / d)),
        "log7_M": float(np.log(M) / np.log(7)),
        "fourier_convention": "F(k)=sum_{v in I} exp(-2*pi*i*k.v/7); fhat=F/7^d; DC F(0)=M, fhat(0)=M/7^d",
        "DC_F0": M,
        "DC_fhat0": dc,
        "max_nonDC_absF": maxabs,
        "max_nonDC_absF_over_M": float(maxabs / M),
        "argmax_mode_k_least_significant_first": max_digits,
        "L4_raw_sum_absF4": L4raw,
        "normalized_L4_sum_abs_fhat4": float(normL4),
        "L4_ratio_to_DC4": float(L4_ratio),
        "parseval_sum_absF2": float(totP),
        "parseval_expected_NM": float(N * M),
        "parseval_relative_error": parsel_err,
        "effective_support": effsupport,
        "effective_support_fraction": float(effsupport / N),
        "B0_pm2_box_mass_including_DC": B0_pm2_mass,
        "B0_pm2_box_mass_nonDC": float(B0_pm2_mass - delta),
        "B0_pm1_box_mass_including_DC": B0_pm1_mass,
        "B0_pm1_box_mass_nonDC": float(B0_pm1_mass - delta),
        "mass_by_hamming_weight_b0_to_d": hamming_mass,
        "mass_by_pm3_coordinate_count_b0_to_d": pm3_mass,
        "heavy_modes_ratio_to_M": heavy,
        "heavy_modes_relative_to_peak": rel,
        "top_modes": top,
    }


def main():
    t_all = time.time()
    WITNESS_DIR.mkdir(exist_ok=True)
    result = {
        "agent": "p4-w12",
        "pod": "pod4_witness",
        "status": "computer-assisted (exact arithmetic); Fourier diagnostics numerical (double-precision FFT)",
        "construction": {str(k): v for k, v in CONSTRUCTION.items()},
        "witnesses": {},
        "record_baselines": {},
    }
    for d in (4, 5, 6, 7):
        t0 = time.time()
        coords_big = coord_arrays(d)
        gr = Grower(d, coords_big)
        cfg = CONSTRUCTION[d]
        rng_walk = np.random.default_rng(cfg["walk_seed"])
        rng_greedy = np.random.default_rng(cfg["greedy_seed"])
        ch = greedy_fast(d, rng_greedy, coords_big)
        M_greedy = int(len(ch))
        ch2 = grow_one_to_two(d, ch, gr, rng_walk, max_passes=30, verbose=False)
        M_grow = int(len(ch2))
        ch3, grown, plateau = plateau_grow(d, ch2, gr, rng_walk, cfg["plateau_iters"])
        M_final = int(len(ch3))
        # write exact witness coordinates
        coords = indices_to_coords(ch3, d)
        fname = f"flat_d{d}_M{M_final}.txt"
        fpath = WITNESS_DIR / fname
        with open(fpath, "w") as f:
            f.write(f"# p4-w12 flat-spectrum independent set in C7^{d}\n")
            f.write(f"# d={d} M={M_final} construction=greedy+1to2+plateau_1tok iters={cfg['plateau_iters']}\n")
            f.write("# coordinates in Z_7^d, least-significant base-7 digit first; whitespace separated\n")
            for row in coords:
                f.write(" ".join(str(int(x)) for x in row) + "\n")
        # read back and verify exact independence
        parsed, parse_stats = parse_coordinate_file(fpath, d)
        exact = verify_exact_bitmask(parsed, d)
        exact_pass = (
            parse_stats["parsed_rows"] == M_final
            and parse_stats["out_of_range_or_malformed"] == 0
            and parse_stats["duplicate_rows"] == 0
            and exact["ordered_conflicting_pairs"] == 0
        )
        diag = fourier_diagnostics(d, ch3)
        diag["construction_steps"] = {
            "M_initial_random_greedy": M_greedy,
            "M_after_grow_one_to_two": M_grow,
            "plateau_iterations": cfg["plateau_iters"],
            "plateau_growth_events": int(grown),
            "plateau_equal_size_swaps": int(plateau),
            "M_final": M_final,
        }
        result["witnesses"][f"d{d}"] = {
            "path": f"witnesses/{fname}",
            "sha256": sha256_file(fpath),
            "parse": parse_stats,
            "exact_independence": exact,
            "exact_pass": bool(exact_pass),
            "fourier": diag,
            "runtime_seconds": float(time.time() - t0),
        }
        print(
            f"[p4-w12] d={d} M={M_final} pass={exact_pass} ratio={diag['max_nonDC_absF_over_M']:.4f} rate={diag['rate']:.4f}",
            file=sys.stderr,
            flush=True,
        )
        assert exact_pass, f"witness failed exact check at d={d}"
    # record baselines for honest comparison (read-only staged files)
    for fn, d in RECORD_FILES:
        path = DATA_DIR / fn
        coords, parse_stats = parse_coordinate_file(path, d)
        idx = coords_to_indices(coords, d)
        exact = verify_exact_bitmask(coords, d)
        diag = fourier_diagnostics(d, idx)
        result["record_baselines"][fn] = {
            "d": d,
            "sha256": sha256_file(path),
            "parse": parse_stats,
            "exact_independence": exact,
            "exact_pass": bool(exact["ordered_conflicting_pairs"] == 0 and parse_stats["duplicate_rows"] == 0),
            "fourier": diag,
        }
    result["total_runtime_seconds"] = float(time.time() - t_all)
    print(json.dumps(result, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
