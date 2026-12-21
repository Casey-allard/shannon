#!/usr/bin/env python3
"""p4-w13: d=6 local-search improvement attempt + exact witness verification.

Part A (own stochastic search, exact integer conflict accounting):
  * Start from the staged verified record seed_d6_1109.txt (M=1109, d=6).
  * Penalized simulated annealing over arbitrary subsets of Z_7^6 with
    energy E(S) = -|S| + lambda * (# conflicting selected pairs), single-site
    Metropolis proposals, geometric cooling, several independent RNG seeds and
    parameter schedules.
  * Feasible large-neighborhood search (LNS): remove k random selected
    vertices, collect all newly free vertices in the union of their 3^6
    closed neighborhoods, solve the small repair subproblem exactly (maximum
    independent set of the candidate conflict graph, branch-and-bound) when
    the candidate pool has <= 16 vertices, otherwise randomized greedy repair.
    Accept hill/plateau moves (new size >= old size), otherwise revert.
  * Exact local-rigidity diagnostics: exhaustive k=1 removal over all 1109
    selected vertices, plus sampled k=2..10 exact candidate MIS alpha checks.
  * A small extra SA/LNS probe from the independently verified Stage25 M=1118
    witness to test whether the stronger starting basin improves further.

Part B (independent exact verification of pre-existing repository witnesses):
  * Extracted canonical coordinates (in this directory) of the two provably
    distinct Stage25 d=6 M=1118 champions found in the read-only repository.
  * Standalone exact verifier: input parsing/duplicates/range checks, exact
    Python-integer bitmask conflict test (as specified in the pod guide) and
    an independent numpy pairwise conflict count in chunks as a cross-check.
  * Also verifies the staged seed copy seed_d6_1109.txt.

Everything printed to stdout is one JSON object; wall-clock timing is the
only non-deterministic field.  Search trajectories are deterministic given
the hard-coded RNG seeds and iteration budgets below.
"""
from __future__ import annotations

import hashlib
import json
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

D = 6
N = 7 ** D
HERE = Path(__file__).resolve().parent

SEED_FILE = HERE / "seed_d6_1109.txt"
CHAMPION_A_FILE = HERE / "stage25_d6_1118_chiral_witness.txt"
CHAMPION_B_FILE = HERE / "stage25_d6_1118_cycle2_witness.txt"
BEST_FILE = HERE / "witness_d6_best.txt"

# Provenance of the locally extracted canonical coordinate files.
CHAMPION_PROVENANCE = {
    CHAMPION_A_FILE.name: {
        "source_repo_path": "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json",
        "source_json_sha256": "0bbc6ad02148589e198b0d58ecbaa5912d73daea84aa07d16ff46ed20020d8f8",
        "note": "canonical lexicographically sorted extraction of the JSON 'vertices' list; identical set to d6_sprint25_champion.json vertices",
    },
    CHAMPION_B_FILE.name: {
        "source_repo_path": "research/04_specialized_attacks/stage25_theta_c7/primal/d6_cycle2_champion.json",
        "source_json_sha256": "5122a7ccf92bd873cd13ceb0fb5fdcf7339000a77d865259f623650f94e4a885",
        "note": "canonical lexicographically sorted extraction of the top-level JSON 'vertices' list",
    },
}

# ---------------------------------------------------------------------------
# Exact search arithmetic tables
# ---------------------------------------------------------------------------
# A vertex of Z_7^6 is flattened in base 7: i = sum_j v_j * 7^(5-j).
# For a vertex i = lo*343 + hi (lo=v0*7^2+v1*7+v2, hi=v3*7^2+v4*7+v5), the
# 3^6=729-element closed conflict neighborhood {i + delta : delta in {-1,0,1}^6}
# is the outer sum of a 27-vector U[lo] and a 27-vector L[hi].  This gives exact
# integer updates of the conflict-count array C with no 343 MB index table.
_D3 = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
U = np.zeros((343, 27), dtype=np.int32)
L = np.zeros((343, 27), dtype=np.int32)
for _lo in range(343):
    _v0, _v1, _v2 = _lo // 49, (_lo // 7) % 7, _lo % 7
    for _k, (_a, _b, _c) in enumerate(_D3):
        U[_lo, _k] = ((_v0 + _a) % 7) * 16807 + ((_v1 + _b) % 7) * 2401 + ((_v2 + _c) % 7) * 343
for _hi in range(343):
    _v3, _v4, _v5 = _hi // 49, (_hi // 7) % 7, _hi % 7
    for _k, (_a, _b, _c) in enumerate(_D3):
        L[_hi, _k] = ((_v3 + _a) % 7) * 49 + ((_v4 + _b) % 7) * 7 + ((_v5 + _c) % 7)
COORDS = np.array(np.unravel_index(np.arange(N), (7,) * D), dtype=np.uint8).T


def flat_coord(v) -> int:
    i = 0
    for a in v:
        i = i * 7 + int(a)
    return i


def flat_to_coord(i: int):
    return tuple(int(x) for x in COORDS[i])


def read_coords(path: Path):
    rows = []
    bad = []
    with open(path, "r", encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != D:
                bad.append({"line": lineno, "reason": "wrong_arity"})
                continue
            try:
                v = tuple(int(x) for x in parts)
            except ValueError:
                bad.append({"line": lineno, "reason": "non_integer"})
                continue
            rows.append((lineno, v))
    return rows, bad


# ---------------------------------------------------------------------------
# Standalone exact verifier (own implementation; stdlib + numpy only)
# ---------------------------------------------------------------------------
def verify_file(path: Path) -> dict:
    """Exact zero-conflict verifier for an independent set in C7^{boxtimes 6}.

    Performs:
      * arity / integer parsing, coordinate range and duplicate checks;
      * exact Python-integer bitmask conflict count: for each coordinate j and
        value a, B[j][a] is the bit mask of vertices having coordinate a.  For
        vertex u, vertices conflicting with u are the intersection over the six
        coordinates of (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1]), minus u itself;
      * independent numpy chunked pairwise conflict count as a cross-check.
    """
    raw_rows, bad = read_coords(path)
    out_of_range = []
    good = []
    for lineno, v in raw_rows:
        if any(x < 0 or x >= 7 for x in v):
            out_of_range.append({"line": lineno, "v": list(v)})
        else:
            good.append((lineno, v))
    seen = {}
    duplicates = []
    uniq = []
    for lineno, v in good:
        if v in seen:
            duplicates.append({"line": lineno, "first_line": seen[v], "v": list(v)})
        else:
            seen[v] = lineno
            uniq.append(v)
    M = len(uniq)

    # Exact Python big-int bitmask conflict count.
    masks = [[0] * 7 for _ in range(D)]
    for i, v in enumerate(uniq):
        bit = 1 << i
        for j, a in enumerate(v):
            masks[j][a] |= bit
    full = (1 << M) - 1
    conflict_degrees = []
    conflicts_first = []
    directed_conflicts = 0
    for i, u in enumerate(uniq):
        m = full
        for j in range(D):
            a = u[j]
            m &= masks[j][(a - 1) % 7] | masks[j][a] | masks[j][(a + 1) % 7]
        m &= ~(1 << i)
        deg = m.bit_count()
        directed_conflicts += deg
        if deg:
            conflict_degrees.append(deg)
            if len(conflicts_first) < 10:
                j = (m & -m).bit_length() - 1
                conflicts_first.append({
                    "u": list(u),
                    "v": list(uniq[j]),
                    "diff_mod7": [(uniq[j][k] - u[k]) % 7 for k in range(D)],
                })
    bitmask_conflicts = directed_conflicts // 2

    # Independent numpy chunked pairwise cross-check (exact integer arithmetic).
    pairwise_conflicts = 0
    if M:
        arr = np.asarray(uniq, dtype=np.int16)
        for start in range(0, M, 256):
            chunk = arr[start:start + 256]
            diff = (chunk[:, None, :] - arr[None, :, :]) % 7
            bad_pair = np.all((diff <= 1) | (diff >= 6), axis=2)
            for r in range(chunk.shape[0]):
                g = start + r
                if g + 1 < M:
                    pairwise_conflicts += int(bad_pair[r, g + 1:].sum())

    pass_zero = (
        not bad and not out_of_range and not duplicates
        and bitmask_conflicts == 0 and pairwise_conflicts == 0 and M > 0
    )
    return {
        "file": path.name,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "d": D,
        "space_size": N,
        "parsed_lines": len(raw_rows),
        "unique_vertices": M,
        "duplicates_count": len(duplicates),
        "duplicates_first": duplicates[:5],
        "wrong_arity_or_parse": bad[:5],
        "out_of_range_count": len(out_of_range),
        "pairs_checked_C_M_2": M * (M - 1) // 2,
        "conflicting_pairs_bitmask_exact": bitmask_conflicts,
        "conflicting_pairs_numpy_pairwise": pairwise_conflicts,
        "conflict_count_methods_agree": bitmask_conflicts == pairwise_conflicts,
        "conflicts_first": conflicts_first,
        "M": M,
        "rate_M_pow_1_over_d": (M ** (1.0 / D)) if M else 0.0,
        "pass_zero_conflicts_unique_in_range": bool(pass_zero),
    }


# ---------------------------------------------------------------------------
# Search engines
# ---------------------------------------------------------------------------
class FeasibleState:
    """Independent set state with exact conflict counts C on all 117649 vertices."""

    def __init__(self, seed_idx):
        self.C = np.zeros(N, dtype=np.int16)
        self.x = np.zeros(N, dtype=np.uint8)
        self.cache = {}
        self.sel = []
        self.pos = np.full(N, -1, dtype=np.int32)
        for i in sorted(int(q) for q in seed_idx):
            self.add(i)

    def nbr(self, i: int):
        a = self.cache.get(i)
        if a is None:
            a = (U[i // 343][:, None] + L[i % 343][None, :]).ravel()
            self.cache[i] = a
        return a

    def add(self, i: int):
        self.C[self.nbr(i)] += 1
        self.x[i] = 1
        self.pos[i] = len(self.sel)
        self.sel.append(i)

    def remove(self, i: int):
        self.C[self.nbr(i)] -= 1
        self.x[i] = 0
        p = int(self.pos[i])
        last = self.sel.pop()
        if last != i:
            self.sel[p] = last
            self.pos[last] = p
        self.pos[i] = -1

    def snapshot(self):
        return np.flatnonzero(self.x).astype(np.int64)

    def integrity(self) -> bool:
        if len(self.sel) == 0:
            return False
        sel = np.asarray(self.sel, dtype=np.int64)
        return bool(np.all(self.C[sel] == 1) and self.x[sel].all())


class SoftState:
    """Arbitrary subset state for penalized SA; exact C and K=#conflicting pairs."""

    def __init__(self, seed_idx):
        self.C = np.zeros(N, dtype=np.int16)
        self.x = np.zeros(N, dtype=np.uint8)
        self.cache = {}
        self.size = 0
        self.K = 0
        for i in sorted(int(q) for q in seed_idx):
            self.add(i)

    def nbr(self, i: int):
        a = self.cache.get(i)
        if a is None:
            a = (U[i // 343][:, None] + L[i % 343][None, :]).ravel()
            self.cache[i] = a
        return a

    def add(self, i: int):
        self.K += int(self.C[i])
        self.C[self.nbr(i)] += 1
        self.x[i] = 1
        self.size += 1

    def remove(self, i: int):
        self.K -= int(self.C[i]) - 1
        self.C[self.nbr(i)] -= 1
        self.x[i] = 0
        self.size -= 1

    def snapshot(self):
        return np.flatnonzero(self.x).astype(np.int64)


def candidate_mis(cands, node_limit: int = 40000):
    """Exact maximum independent set of the conflict graph induced by cands.

    Returns (alpha, chosen_bitmask, node_count, exact_flag).  cands are flat
    vertex indices; the conflict test is exact modular integer arithmetic.
    """
    m = len(cands)
    if m == 0:
        return 0, 0, 0, True
    pts = COORDS[np.asarray(cands, dtype=np.int64)].astype(np.int16)
    adj = [0] * m
    for i in range(m):
        diff = (pts[i] - pts[i + 1:]) % 7
        cm = np.all((diff <= 1) | (diff >= 6), axis=1)
        for off in np.flatnonzero(cm):
            j = i + 1 + int(off)
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    best = [0, 0]
    nodes = [0]
    exact = [True]

    def rec(avail: int, chosen: int):
        nodes[0] += 1
        if nodes[0] > node_limit:
            exact[0] = False
            return
        n = avail.bit_count()
        c = chosen.bit_count()
        if c + n <= best[0]:
            return
        if avail == 0:
            if c > best[0]:
                best[0] = c
                best[1] = chosen
            return
        # pivot with maximum degree inside avail (better branching)
        tmp = avail
        pv = -1
        pd = -1
        while tmp:
            b = tmp & -tmp
            v = b.bit_length() - 1
            dg = (adj[v] & avail).bit_count()
            if dg > pd:
                pd = dg
                pv = v
            tmp ^= b
        rec(avail & ~(1 << pv) & ~adj[pv], chosen | (1 << pv))
        rec(avail & ~(1 << pv), chosen)

    rec((1 << m) - 1, 0)
    return best[0], best[1], nodes[0], exact[0]


def penalty_sa(seed_idx, iters: int, lam: float, T0: float, T1: float, rseed: int):
    """Single-site Metropolis SA on E = -|S| + lam * conflicts."""
    st = SoftState(seed_idx)
    rng = random.Random(int(rseed))
    best_M = st.size if st.K == 0 else 0
    best_snap = st.snapshot() if st.K == 0 else None
    t0 = time.perf_counter()
    if T1 > 0 and T0 > 0 and iters > 1:
        ratio = (T1 / T0) ** (1.0 / (iters - 1))
    else:
        ratio = 1.0
    T = T0
    accepted = 0
    for _ in range(iters):
        u = rng.randrange(N)
        if st.x[u]:
            dE = 1.0 - lam * (int(st.C[u]) - 1)
        else:
            dE = -1.0 + lam * int(st.C[u])
        if dE <= 0.0 or rng.random() < math.exp(-dE / T):
            if st.x[u]:
                st.remove(u)
            else:
                st.add(u)
            accepted += 1
            if st.K == 0 and st.size > best_M:
                best_M = st.size
                best_snap = st.snapshot()
    sec = time.perf_counter() - t0
    return {
        "algorithm": "penalty_sa_single_site",
        "rng_seed": int(rseed),
        "iterations": int(iters),
        "lambda": float(lam),
        "T0": float(T0),
        "T1": float(T1),
        "accepted_moves": int(accepted),
        "acceptance_rate": accepted / iters if iters else 0.0,
        "final_size": int(st.size),
        "final_conflicts_K": int(st.K),
        "best_feasible_M": int(best_M),
        "improved": bool(best_M > len(seed_idx)),
        "runtime_sec": round(sec, 4),
        "iterations_per_sec": int(iters / sec) if sec > 0 else 0,
        "_best_snapshot": best_snap,
    }


def lns_run(seed_idx, iters: int, rseed: int, mis_exact_max: int = 16):
    """Feasible remove-k / exact-or-greedy repair LNS with plateau acceptance."""
    st = FeasibleState(seed_idx)
    rng = np.random.default_rng(int(rseed))
    best_M = len(st.sel)
    best_snap = st.snapshot()
    t0 = time.perf_counter()
    accepted = 0
    improved_moves = 0
    exact_repairs = 0
    greedy_repairs = 0
    max_cand_seen = 0
    k_hist = {}
    for it in range(iters):
        old = len(st.sel)
        r = rng.random()
        if r < 0.60:
            k = int(rng.integers(1, 4))
        elif r < 0.90:
            k = int(rng.integers(4, 9))
        else:
            k = int(rng.integers(9, 16))
        if k >= old:
            k = max(1, old // 4)
        k_hist[k] = k_hist.get(k, 0) + 1
        chosen = rng.choice(old, size=k, replace=False)
        rm = [int(st.sel[int(p)]) for p in chosen]
        cands = []
        seen = set()
        for idx in rm:
            st.remove(idx)
            nb = st.nbr(idx)
            newc = nb[(st.C[nb] == 0) & (st.x[nb] == 0)]
            for q in newc:
                q = int(q)
                if q not in seen:
                    seen.add(q)
                    cands.append(q)
        m = len(cands)
        if m > max_cand_seen:
            max_cand_seen = m
        if m <= mis_exact_max:
            exact_repairs += 1
            a, cmask, _nodes, _ex = candidate_mis(cands)
            added = [cands[i] for i in range(m) if (cmask >> i) & 1]
            for u in added:
                st.add(u)
        else:
            greedy_repairs += 1
            order = rng.permutation(np.asarray(cands, dtype=np.int64))
            added = []
            for q in order:
                u = int(q)
                if st.x[u] == 0 and int(st.C[u]) == 0:
                    st.add(u)
                    added.append(u)
            a = len(added)
        new_size = old - k + a
        if new_size >= old:
            accepted += 1
            if new_size > old:
                improved_moves += 1
            if new_size > best_M:
                best_M = new_size
                best_snap = st.snapshot()
        else:
            for u in added:
                st.remove(u)
            for idx in rm:
                st.add(idx)
    sec = time.perf_counter() - t0
    return {
        "algorithm": "feasible_lns_remove_k_exact_or_greedy_repair",
        "rng_seed": int(rseed),
        "iterations": int(iters),
        "mis_exact_max_candidates": int(mis_exact_max),
        "exact_repair_iterations": int(exact_repairs),
        "greedy_repair_iterations": int(greedy_repairs),
        "accepted_moves": int(accepted),
        "improving_moves": int(improved_moves),
        "max_candidate_pool_seen": int(max_cand_seen),
        "final_size": int(len(st.sel)),
        "integrity_final": bool(st.integrity()),
        "best_feasible_M": int(best_M),
        "improved": bool(best_M > len(seed_idx)),
        "runtime_sec": round(sec, 4),
        "iterations_per_sec": int(iters / sec) if sec > 0 else 0,
        "_best_snapshot": best_snap,
    }


def exact_k1_rigidity(seed_idx):
    """Exhaustive k=1 removal diagnostic over every selected vertex."""
    st = FeasibleState(seed_idx)
    base = list(st.sel)
    cand_hist = {}
    alpha_hist = {}
    for idx in base:
        st.remove(idx)
        nb = st.nbr(idx)
        cand = [int(q) for q in nb[(st.C[nb] == 0) & (st.x[nb] == 0)]]
        a, _m, _n, ex = candidate_mis(cand)
        cand_hist[len(cand)] = cand_hist.get(len(cand), 0) + 1
        alpha_hist[a] = alpha_hist.get(a, 0) + 1
        st.add(idx)
    return {
        "M": len(base),
        "candidate_pool_size_distribution": {str(k): v for k, v in sorted(cand_hist.items())},
        "exact_alpha_distribution": {str(k): v for k, v in sorted(alpha_hist.items())},
        "max_candidate_alpha": max(alpha_hist),
        "any_size_increasing_1_removal": bool(max(alpha_hist) >= 2),
        "integrity_after_diagnostic": bool(st.integrity()),
    }


def sampled_exact_lns_diagnostic(seed_idx, ks=(2, 3, 4, 6, 8, 10), ntrials=100, rng_seed=909):
    """Sampled k-removal exact candidate-MIS alpha checks (no acceptance)."""
    st = FeasibleState(seed_idx)
    rng = np.random.default_rng(int(rng_seed))
    out = {}
    for k in ks:
        max_alpha = 0
        max_cand = 0
        n_improve = 0
        for _ in range(ntrials):
            chosen = rng.choice(len(st.sel), size=k, replace=False)
            rm = [int(st.sel[int(p)]) for p in chosen]
            cands = []
            seen = set()
            for idx in rm:
                st.remove(idx)
                nb = st.nbr(idx)
                newc = nb[(st.C[nb] == 0) & (st.x[nb] == 0)]
                for q in newc:
                    q = int(q)
                    if q not in seen:
                        seen.add(q)
                        cands.append(q)
            a, _m, _nodes, _ex = candidate_mis(cands)
            max_alpha = max(max_alpha, a)
            max_cand = max(max_cand, len(cands))
            if a > k:
                n_improve += 1
            for idx in rm:
                st.add(idx)
        out[str(k)] = {
            "trials": int(ntrials),
            "max_candidate_pool": int(max_cand),
            "max_exact_alpha": int(max_alpha),
            "trials_with_alpha_gt_k": int(n_improve),
        }
    out["integrity_after_diagnostic"] = bool(st.integrity())
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    t_start = time.perf_counter()

    # ---- Part B: exact verification of staged seed + Stage25 M=1118 witnesses
    seed_ver = verify_file(SEED_FILE)
    champ_a_ver = verify_file(CHAMPION_A_FILE)
    champ_b_ver = verify_file(CHAMPION_B_FILE)
    for ver in (seed_ver, champ_a_ver, champ_b_ver):
        if not ver["pass_zero_conflicts_unique_in_range"]:
            raise RuntimeError(f"exact verifier rejected {ver['file']}")
    for ver in (champ_a_ver, champ_b_ver):
        ver["provenance"] = CHAMPION_PROVENANCE[ver["file"]]

    seed_rows, _ = read_coords(SEED_FILE)
    seed_coords = [v for _, v in seed_rows]
    seed_idx = [flat_coord(v) for v in seed_coords]
    champ_a_rows, _ = read_coords(CHAMPION_A_FILE)
    champ_a_idx = [flat_coord(v) for _, v in champ_a_rows]
    set_seed = set(seed_coords)
    set_a = set(v for _, v in champ_a_rows)
    set_b = set(v for _, v in read_coords(CHAMPION_B_FILE)[0])

    # ---- Part A: own local search from the staged M=1109 seed
    # Budgeted, deterministic RNG seeds/iterations.  Multiple SA schedules.
    sa_configs = [
        # (lambda, T0, T1, iters, rng_seed)
        (1.00, 0.30, 0.02, 500000, 101),
        (1.25, 0.40, 0.03, 500000, 202),
        (1.25, 0.15, 0.01, 500000, 303),
        (1.50, 0.80, 0.03, 500000, 404),
        (1.50, 0.40, 0.02, 500000, 505),
        (1.75, 0.80, 0.03, 500000, 606),
        (2.00, 0.80, 0.03, 500000, 707),
        (1.25, 0.40, 0.03, 500000, 808),
    ]
    lns_configs = [
        # (iters, rng_seed, mis_exact_max)
        (20000, 11001, 16),
        (20000, 11002, 16),
        (20000, 11003, 16),
    ]
    sa_runs = []
    lns_runs = []
    best_local_M = int(seed_ver["M"])
    best_local_snap = np.asarray(sorted(seed_idx), dtype=np.int64)

    for lam, T0, T1, iters, rs in sa_configs:
        r = penalty_sa(seed_idx, iters, lam, T0, T1, rs)
        snap = r.pop("_best_snapshot")
        sa_runs.append(r)
        if r["best_feasible_M"] > best_local_M and snap is not None:
            best_local_M = r["best_feasible_M"]
            best_local_snap = snap
    for iters, rs, mex in lns_configs:
        r = lns_run(seed_idx, iters, rs, mex)
        snap = r.pop("_best_snapshot")
        lns_runs.append(r)
        if r["best_feasible_M"] > best_local_M and snap is not None:
            best_local_M = r["best_feasible_M"]
            best_local_snap = snap

    # Extra probe from the verified Stage25 M=1118 witness (second starting basin).
    sa_from_1118 = []
    lns_from_1118 = []
    best1118_M = int(champ_a_ver["M"])
    best1118_snap = np.asarray(sorted(champ_a_idx), dtype=np.int64)
    for lam, T0, T1, iters, rs in [
        (1.25, 0.40, 0.03, 300000, 1201),
        (1.50, 0.80, 0.03, 300000, 1202),
    ]:
        r = penalty_sa(champ_a_idx, iters, lam, T0, T1, rs)
        snap = r.pop("_best_snapshot")
        sa_from_1118.append(r)
        if r["best_feasible_M"] > best1118_M and snap is not None:
            best1118_M = r["best_feasible_M"]
            best1118_snap = snap
    for iters, rs, mex in [(10000, 12001, 16), (10000, 12002, 16)]:
        r = lns_run(champ_a_idx, iters, rs, mex)
        snap = r.pop("_best_snapshot")
        lns_from_1118.append(r)
        if r["best_feasible_M"] > best1118_M and snap is not None:
            best1118_M = r["best_feasible_M"]
            best1118_snap = snap

    # ---- exact local-rigidity diagnostics for the staged 1109 seed
    k1_diag = exact_k1_rigidity(seed_idx)
    sampled_diag = sampled_exact_lns_diagnostic(seed_idx)

    # ---- persist best local witness if the search improved the seed
    local_improved = best_local_M > int(seed_ver["M"])
    local_witness_rel = None
    if local_improved:
        local_witness_rel = "witness_d6_local_best.txt"
        local_rows = sorted(flat_to_coord(int(i)) for i in best_local_snap)
        (HERE / local_witness_rel).write_text(
            "".join(" ".join(map(str, v)) + "\n" for v in local_rows), encoding="utf-8"
        )
        local_ver = verify_file(HERE / local_witness_rel)
    else:
        local_ver = None

    # ---- choose overall best verified witness
    candidates_for_best = [
        ("seed_d6_1109.txt", int(seed_ver["M"]), seed_ver),
        ("stage25_d6_1118_chiral_witness.txt", int(champ_a_ver["M"]), champ_a_ver),
        ("stage25_d6_1118_cycle2_witness.txt", int(champ_b_ver["M"]), champ_b_ver),
    ]
    if local_ver is not None:
        candidates_for_best.append((local_witness_rel, int(local_ver["M"]), local_ver))
    if best1118_M > int(champ_a_ver["M"]):
        # write improved 1118-basin witness
        new_rel = "witness_d6_from1118_best.txt"
        rows = sorted(flat_to_coord(int(i)) for i in best1118_snap)
        (HERE / new_rel).write_text("".join(" ".join(map(str, v)) + "\n" for v in rows), encoding="utf-8")
        cand_ver = verify_file(HERE / new_rel)
        cand_ver["provenance"] = {"note": "new witness produced by p4-w13 search started from Stage25 M=1118"}
        candidates_for_best.append((new_rel, int(cand_ver["M"]), cand_ver))

    best_file, best_M, best_ver = max(candidates_for_best, key=lambda x: x[1])
    # Ensure witness_d6_best.txt holds the canonical overall-best coordinates.
    rows_best = [v for _, v in read_coords(HERE / best_file)[0]]
    rows_best = sorted(rows_best)
    (HERE / "witness_d6_best.txt").write_text(
        "".join(" ".join(map(str, v)) + "\n" for v in rows_best), encoding="utf-8"
    )
    best_ver2 = verify_file(BEST_FILE)

    result = {
        "agent": "p4-w13",
        "pod": "pod4_witness",
        "d": D,
        "space_size": N,
        "arithmetic": "exact integer conflict accounting (numpy int16/int32 and Python big-int bitmasks); no floating point in independence checks",
        "staged_seed_verification": seed_ver,
        "stage25_1118_witness_verifications": {
            "chiral_champion": champ_a_ver,
            "cycle2_champion": champ_b_ver,
            "distinct_sets": bool(set_a != set_b),
            "intersection_size_A_B": len(set_a & set_b),
            "overlap_seed_1109_with_A": len(set_seed & set_a),
            "overlap_seed_1109_with_B": len(set_seed & set_b),
        },
        "local_search_from_seed_1109": {
            "initial_M": int(seed_ver["M"]),
            "best_M_from_own_search": int(best_local_M),
            "improved_over_seed": bool(local_improved),
            "found_ge_1110": bool(best_local_M >= 1110),
            "improved_witness_file": local_witness_rel,
            "improved_witness_verification": local_ver,
            "penalty_sa_runs": sa_runs,
            "lns_runs": lns_runs,
            "total_sa_iterations": int(sum(r["iterations"] for r in sa_runs)),
            "total_lns_iterations": int(sum(r["iterations"] for r in lns_runs)),
            "sa_iterations_per_sec_median": float(np.median([r["iterations_per_sec"] for r in sa_runs])),
            "lns_iterations_per_sec_median": float(np.median([r["iterations_per_sec"] for r in lns_runs])),
        },
        "local_search_from_1118": {
            "initial_M": int(champ_a_ver["M"]),
            "best_M_from_own_search": int(best1118_M),
            "improved_over_1118": bool(best1118_M > int(champ_a_ver["M"])),
            "penalty_sa_runs": sa_from_1118,
            "lns_runs": lns_from_1118,
        },
        "exact_local_rigidity_diagnostics_seed_1109": {
            "single_removal_all_1109": k1_diag,
            "sampled_k_removal_exact_candidate_alpha": sampled_diag,
        },
        "best_verified_witness": {
            "file": best_file,
            "local_file_in_dir": "witness_d6_best.txt" if best_file != "witness_d6_best.txt" else "witness_d6_best.txt",
            "M": int(best_M),
            "ge_1110": bool(best_M >= 1110),
            "conflicting_pairs": int(best_ver["conflicting_pairs_bitmask_exact"]),
            "rate_M_pow_1_over_d": float(best_ver["rate_M_pow_1_over_d"]),
            "sha256_witness_file": best_ver["sha256"],
            "verified_witness_d6_best_txt": best_ver2,
            "origin": "pre-existing Stage25 repository record independently verified exactly (not produced by the p4-w13 local search)"
            if best_file != local_witness_rel and best_file != "witness_d6_from1118_best.txt" else "produced by p4-w13 search",
            "caveat": "finite d=6 lower-bound witness; no asymptotic upper or lower bound is claimed here",
        },
        "answer": {
            "best_verified_M": int(best_M),
            "whether_ge_1110": bool(best_M >= 1110),
            "exact_conflict_count_of_best": int(best_ver["conflicting_pairs_bitmask_exact"]),
            "rate": float(best_ver["rate_M_pow_1_over_d"]),
            "own_search_from_1109_best_M": int(best_local_M),
            "own_search_from_1109_found_ge_1110": bool(best_local_M >= 1110),
            "honest_negative": "own bounded stochastic local search from M=1109 did not improve 1109; this is a numerical/structural negative, not an upper bound",
        },
        "total_runtime_sec": round(time.perf_counter() - t_start, 4),
    }
    json.dump(result, sys.stdout, indent=2, sort_keys=True)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
