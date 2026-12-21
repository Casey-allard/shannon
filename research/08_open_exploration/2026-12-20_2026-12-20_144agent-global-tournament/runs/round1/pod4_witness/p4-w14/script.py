#!/usr/bin/env python3
"""p4-w14: bounded deterministic local search at d=7 in C7^{boxtimes 7}.

Algorithm
---------
Exact sparse conflict bookkeeping on V=7^7=823,543 vertices.  The closed
conflict neighborhood of a vertex has 3^7=2,187 vertices.  Neighborhood
indices are obtained from one of 3^7 precomputed tensor-sum offset templates
(interior / cyclic-boundary coordinate pattern), so add/remove bookkeeping is
vectorized NumPy.

The stochastic local search starts from the verified d=7 records M=3686 and
M=3670 and runs a fixed, seeded number of iterations of:
  1. neutral 1->1 drift: replace an occupied vertex by a block-count-1 vertex
     in its conflict neighborhood (all such replacements are tested for a
     non-conflicting pair = immediate 1->2 gain);
  2. forced-insertion / ruin-and-recreate LNS: pick a low-block unoccupied
     vertex x, ruin all its blockers B (|B| = block[x]), compute the exact free
     candidate set after the ruin, and run randomized greedy maximum
     independent-set refills; a refill of size > |B| is an improvement.
  3. equal-size cavity alternatives are accepted as neutral LNS kicks.

All arithmetic in the final verification is exact integer bit-mask
arithmetic.  A negative search is numerical evidence only; it is not an upper
bound and is never promoted to one.
"""
import hashlib
import json
import math
import os
import random
import time

import numpy as np

DIM = 7
V = 7 ** 7
STR = [7 ** (6 - j) for j in range(7)]
POW3 = [3 ** j for j in range(7)]

SEED = 20261220
MAIN_NEUTRAL_STEPS = 150000
MAIN_CAVITY_INTERVAL = 75
MAIN_CAVITY_TRIALS = 12
MAIN_POOL_REFRESH = 4000
SECONDARY_NEUTRAL_STEPS = 40000
SECONDARY_CAVITY_INTERVAL = 100
SECONDARY_CAVITY_TRIALS = 10
SECONDARY_POOL_REFRESH = 4000
BMAX = 4


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_coords(path, d=DIM):
    coords = []
    malformed = 0
    with open(path) as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != d:
                malformed += 1
                continue
            try:
                coords.append(tuple(int(x) for x in parts))
            except ValueError:
                malformed += 1
    return coords, malformed


def verify_exact(path, d=DIM):
    """Standalone exact witness check: every unordered pair via big-int masks."""
    coords, malformed = load_coords(path, d)
    n_parsed = len(coords)
    unique = sorted(set(coords))
    n_unique = len(unique)
    duplicates = n_parsed - n_unique
    out_of_range = sum(1 for row in coords for x in row if x < 0 or x >= 7)
    m = n_unique
    masks = [[0] * 7 for _ in range(d)]
    for idx, row in enumerate(unique):
        bit = 1 << idx
        for j, val in enumerate(row):
            if 0 <= val < 7:
                masks[j][val] |= bit
    all_bits = (1 << m) - 1
    directed = 0
    for idx, row in enumerate(unique):
        mask = all_bits
        for j, val in enumerate(row):
            if 0 <= val < 7:
                mask &= (
                    masks[j][(val - 1) % 7]
                    | masks[j][val]
                    | masks[j][(val + 1) % 7]
                )
            else:
                mask = 0
        mask &= ~(1 << idx)
        directed += mask.bit_count()
    unordered_unique_conflicts = directed // 2
    duplicate_conflicts = 0
    if duplicates:
        counts = {}
        for row in coords:
            counts[row] = counts.get(row, 0) + 1
        duplicate_conflicts = sum(c * (c - 1) // 2 for c in counts.values())
    conflict_pairs = unordered_unique_conflicts + duplicate_conflicts
    passed = bool(
        malformed == 0
        and n_parsed > 0
        and duplicates == 0
        and out_of_range == 0
        and conflict_pairs == 0
    )
    return {
        "file": os.path.basename(path),
        "sha256": sha256_file(path),
        "dimension": d,
        "parsed_lines": n_parsed,
        "unique_count": n_unique,
        "M": n_unique,
        "duplicates": duplicates,
        "out_of_range_values": out_of_range,
        "malformed_lines": malformed,
        "conflicting_pairs": conflict_pairs,
        "conflict_count": conflict_pairs,
        "rate_M_pow_1_over_d": math.exp(math.log(n_unique) / d) if n_unique else 0.0,
        "pass_zero_conflict": passed,
    }


def lin_of_coords(coords):
    out = np.empty(len(coords), dtype=np.int32)
    for i, row in enumerate(coords):
        x = 0
        for val in row:
            x = x * 7 + int(val)
        out[i] = x
    return out


def build_tables():
    # D[linear_id, j] is coordinate j (big-endian base 7).
    dtab = np.indices((7,) * 7).reshape(7, -1).T.astype(np.uint8)
    pat = np.zeros(V, dtype=np.int16)
    for j in range(7):
        pat += (
            (dtab[:, j] == 0).astype(np.int16)
            + 2 * (dtab[:, j] == 6).astype(np.int16)
        ) * POW3[j]
    templ = np.empty((3 ** 7, 2187), dtype=np.int32)
    for code in range(3 ** 7):
        g = np.zeros(1, dtype=np.int32)
        for j in range(7):
            st = STR[j]
            cj = (code // POW3[j]) % 3
            if cj == 0:
                ds = (-st, 0, st)
            elif cj == 1:
                ds = (6 * st, 0, st)
            else:
                ds = (-st, 0, -6 * st)
            g = (g[:, None] + np.array(ds, dtype=np.int32)).reshape(-1)
        templ[code] = g
    return dtab, pat, templ


def conv3(a):
    """Exact coverage count by 3-wide cyclic separable convolution."""
    a = a.reshape((7,) * 7).astype(np.int16)
    for ax in range(7):
        a = a + np.roll(a, 1, axis=ax) + np.roll(a, -1, axis=ax)
    return a.reshape(-1).astype(np.int16)


def pair_nonconflicting(ids, dtab):
    arr = np.asarray(ids, dtype=np.int32)
    if len(arr) < 2:
        return None
    coords = dtab[arr].astype(np.int16)
    for i in range(len(arr)):
        diff = (coords[i + 1 :] - coords[i]) % 7
        ok = ~np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
        nz = np.flatnonzero(ok)
        if len(nz):
            return int(arr[i]), int(arr[i + 1 + int(nz[0])])
    return None


def greedy_select(F, dtab, rng, trials):
    """Randomized maximal independent-set refills on a free candidate set."""
    n = int(len(F))
    if n == 0:
        return []
    coords = dtab[F].astype(np.int16)
    best = []
    for _ in range(trials):
        order = list(range(n))
        rng.shuffle(order)
        alive = np.ones(n, dtype=bool)
        sel = []
        for i in order:
            if alive[i]:
                sel.append(i)
                diff = (coords - coords[i]) % 7
                conf = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
                alive &= ~conf
        if len(sel) > len(best):
            best = sel
            if len(best) == n:
                break
    return [int(F[i]) for i in best]


def run_search(name, coords_in, dtab, pat, templ, neutral_steps,
               cavity_interval, cavity_trials, pool_refresh, rng_seed):
    t0 = time.time()
    M0 = len(coords_in)
    S = [int(x) for x in lin_of_coords(coords_in)]
    occ = np.zeros(V, dtype=np.uint8)
    occ[np.asarray(S, dtype=np.int32)] = 1
    block = conv3(occ.copy())

    def nbr(v):
        return int(v) + templ[int(pat[int(v)])]

    def rebuild_S():
        return [int(x) for x in np.flatnonzero(occ)]

    def update_replacement(R, A):
        nonlocal S, block
        for r in R:
            block[nbr(r)] -= 1
            occ[int(r)] = 0
        for a in A:
            block[nbr(a)] += 1
            occ[int(a)] = 1
        Rset = {int(r) for r in R}
        S = [z for z in S if z not in Rset]
        S.extend(int(a) for a in A)

    rng = random.Random(rng_seed)
    neutral_attempts = 0
    neutral_swaps = 0
    one_removal_checks = 0
    one_removal_gain = 0
    cavity_trials_done = 0
    cavity_improvements = 0
    cavity_neutral_kicks = 0
    best_delta = 0  # max(|refill|-|removed|) seen, 0 means no positive delta
    best_M = M0
    best_coords = list(coords_in)
    improvements = []
    pool = np.flatnonzero((block >= 2) & (block <= BMAX))

    for step in range(neutral_steps):
        # ---- neutral 1->1 drift and exact immediate 1->2 check ----
        i = rng.randrange(len(S))
        s = S[i]
        ns = nbr(s)
        xs = ns[block[ns] == 1]
        if len(xs) > 1:
            one_removal_checks += 1
            pr = pair_nonconflicting(xs, dtab)
            if pr is not None:
                a, b = pr
                # Remove s, add the non-conflicting pair: exact +1 gain.
                update_replacement([s], [a, b])
                Mnew = len(S)
                one_removal_gain += 1
                improvements.append({
                    "step": step, "type": "one_removal_pair",
                    "old_M": Mnew - 1, "new_M": Mnew, "removed": [s],
                    "added": [a, b],
                })
                if Mnew > best_M:
                    best_M = Mnew
                    best_coords = [tuple(int(x) for x in dtab[z]) for z in S]
                pool = np.flatnonzero((block >= 2) & (block <= BMAX))
                continue
        alts = xs[xs != s]
        if len(alts):
            x = int(alts[rng.randrange(len(alts))])
            # Valid maximal independent-set 1->1 swap.
            block[ns] -= 1
            nx = nbr(x)
            block[nx] += 1
            occ[s] = 0
            occ[x] = 1
            S[i] = x
            neutral_swaps += 1
        neutral_attempts += 1

        # ---- forced-insertion / ruin-and-recreate LNS ----
        if step % cavity_interval == 0:
            if step % pool_refresh == 0:
                pool = np.flatnonzero((block >= 2) & (block <= BMAX))
            for _retry in range(3):
                if len(pool) == 0:
                    break
                x = int(pool[rng.randrange(len(pool))])
                b = int(block[x])
                if occ[x] or b < 2 or b > BMAX:
                    continue
                nx = nbr(x)
                R = [int(z) for z in nx[occ[nx] != 0]]
                if len(R) != b:
                    # Should be impossible by invariant; skip defensively.
                    continue
                # Exact free candidates after removing R, from block differences.
                alln = np.concatenate([nbr(r) for r in R])
                uniq, mult = np.unique(alln, return_counts=True)
                F = uniq[block[uniq] == mult]
                chosen = greedy_select(F, dtab, rng, cavity_trials)
                cavity_trials_done += 1
                delta = len(chosen) - b
                if delta > best_delta:
                    best_delta = delta
                # Detect whether the refill differs from original R.
                same = set(chosen) == set(R)
                if delta > 0:
                    old_M = len(S)
                    update_replacement(R, chosen)
                    Mnew = len(S)
                    cavity_improvements += 1
                    improvements.append({
                        "step": step, "type": "forced_insertion_cavity",
                        "old_M": old_M, "new_M": Mnew,
                        "removed_count": b, "added_count": len(chosen),
                        "removed": R, "added": chosen,
                    })
                    if Mnew > best_M:
                        best_M = Mnew
                        best_coords = [
                            tuple(int(z) for z in dtab[q]) for q in S
                        ]
                    pool = np.flatnonzero((block >= 2) & (block <= BMAX))
                    break
                elif delta == 0 and not same and rng.random() < 0.25:
                    # Neutral LNS kick: replace cavity by an equal-size alternative.
                    update_replacement(R, chosen)
                    cavity_neutral_kicks += 1
                    break
                # Otherwise leave state unchanged.

    # Exact sanity: current S is independent and block bookkeeping agrees.
    current_conflicts = 0
    cur_coords = [tuple(int(z) for z in dtab[q]) for q in S]
    # Use local exact pair check only on current state via tensor block: each
    # occupied vertex must have block==1 and there must be len(S)==sum(occ).
    invariant_ok = bool(
        len(S) == int(occ.sum())
        and len(set(S)) == len(S)
        and np.all(block[np.asarray(S, dtype=np.int32)] == 1)
        and int(block.min()) >= 1
    )
    return {
        "name": name,
        "starting_M": M0,
        "ending_M": len(S),
        "best_M": best_M,
        "best_coords": best_coords,
        "neutral_steps": neutral_steps,
        "neutral_attempts": neutral_attempts,
        "neutral_swaps": neutral_swaps,
        "one_removal_checks": one_removal_checks,
        "one_removal_gains": one_removal_gain,
        "cavity_trials": cavity_trials_done,
        "cavity_improvements": cavity_improvements,
        "cavity_neutral_kicks": cavity_neutral_kicks,
        "max_refill_minus_removed": best_delta,
        "improvements": improvements,
        "final_state_invariant_ok": invariant_ok,
        "runtime_seconds": time.time() - t0,
    }


def write_witness(path, coords, M):
    with open(path, "w") as f:
        f.write(
            "# p4-w14 best verified d=7 C7^{boxtimes 7} independent set; "
            f"M={M}; generated deterministically by script.py\n"
        )
        for row in coords:
            f.write(" ".join(str(int(x)) for x in row) + "\n")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    os.chdir(here)
    overall_t0 = time.time()

    primary_path = "seed_d7_3686.txt"
    secondary_path = "d7_WIT_STRIKE3_3670_coords.txt"
    for p in (primary_path, secondary_path):
        if not os.path.exists(p):
            # Fallback to the staged read-only directory if local copy absent.
            p2 = os.path.join("..", "data", p)
            if os.path.exists(p2):
                import shutil
                shutil.copyfile(p2, p)
            else:
                raise FileNotFoundError(p)

    verify_inputs = [verify_exact(primary_path), verify_exact(secondary_path)]
    primary_coords = load_coords(primary_path)[0]
    secondary_coords = load_coords(secondary_path)[0]

    dtab, pat, templ = build_tables()

    runs = []
    runs.append(run_search(
        "primary_3686", primary_coords, dtab, pat, templ,
        MAIN_NEUTRAL_STEPS, MAIN_CAVITY_INTERVAL, MAIN_CAVITY_TRIALS,
        MAIN_POOL_REFRESH, SEED,
    ))
    runs.append(run_search(
        "secondary_3670", secondary_coords, dtab, pat, templ,
        SECONDARY_NEUTRAL_STEPS, SECONDARY_CAVITY_INTERVAL,
        SECONDARY_CAVITY_TRIALS, SECONDARY_POOL_REFRESH, SEED + 1000003,
    ))

    # Pick global best across runs and the starting records.
    best_M = max([r["M"] for r in verify_inputs] + [r["best_M"] for r in runs])
    if runs[0]["best_M"] >= runs[1]["best_M"]:
        best_coords = runs[0]["best_coords"]
    else:
        best_coords = runs[1]["best_coords"]
    if best_M <= 3686:
        # No improvement: preserve the verified seed 3686 verbatim in coordinates.
        best_M = 3686
        best_coords = primary_coords
    if best_M <= 3670 and runs[1]["best_M"] > best_M:
        best_coords = runs[1]["best_coords"]

    witness_path = f"best_witness_d7_{best_M}.txt"
    # Remove stale best_witness_d7_*.txt files? Do not delete unrelated files.
    write_witness(witness_path, best_coords, best_M)
    best_verify = verify_exact(witness_path)

    for r in runs:
        r.pop("best_coords", None)

    result = {
        "agent": "p4-w14",
        "pod": "pod4_witness",
        "subteam": "d7_local_search_improvement",
        "dimension": 7,
        "environment": {
            "python": os.sys.version.split()[0],
            "numpy": np.__version__,
            "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", ""),
            "py_dont_write_bytecode": os.environ.get("PYTHONDONTWRITEBYTECODE", ""),
        },
        "deterministic_seed": SEED,
        "exact_verification_inputs": verify_inputs,
        "search": {
            "algorithm": (
                "bounded deterministic seeded neutral 1->1 drift + exact "
                "forced-insertion cavity ruin-and-recreate LNS with randomized "
                "greedy MIS refills; sparse block-count bookkeeping"
            ),
            "parameters": {
                "MAIN_NEUTRAL_STEPS": MAIN_NEUTRAL_STEPS,
                "MAIN_CAVITY_INTERVAL": MAIN_CAVITY_INTERVAL,
                "MAIN_CAVITY_TRIALS": MAIN_CAVITY_TRIALS,
                "SECONDARY_NEUTRAL_STEPS": SECONDARY_NEUTRAL_STEPS,
                "SECONDARY_CAVITY_INTERVAL": SECONDARY_CAVITY_INTERVAL,
                "SECONDARY_CAVITY_TRIALS": SECONDARY_CAVITY_TRIALS,
                "BMAX": BMAX,
            },
            "runs": runs,
            "total_neutral_steps": sum(r["neutral_steps"] for r in runs),
            "total_cavity_trials": sum(r["cavity_trials"] for r in runs),
            "improvement_found": bool(
                any(r["best_M"] > r["starting_M"] for r in runs)
            ),
            "best_verified_M": best_M,
            "best_witness_file": witness_path,
        },
        "best_witness_verification": best_verify,
        "best_verified_M": best_M,
        "exact_conflict_count": best_verify["conflict_count"],
        "rate_M_pow_1_over_7": best_verify["rate_M_pow_1_over_d"],
        "status": (
            "computer-assisted (exact arithmetic)"
            if best_M > 3686
            else "numerical"
        ),
        "claim_scope": (
            "Finite d=7 witness search and exact zero-conflict verification; "
            "negative search is numerical evidence only and is not an upper bound."
        ),
        "total_runtime_seconds": time.time() - overall_t0,
    }

    out_path = os.path.join(here, "output.json")
    with open(out_path, "w") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
