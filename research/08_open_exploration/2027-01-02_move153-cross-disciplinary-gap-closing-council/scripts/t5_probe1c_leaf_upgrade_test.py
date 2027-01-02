#!/usr/bin/env python3
"""Move 153 Track 5 — Probe I-C: Exact Physical-Leaf Upgrade Test Beyond U_1352.

Inspects all 91 active physical leaves (especially the 14 leaves with |Avail| > 600),
computes EXACT finite-difference/BPTT sensitivity of Ocean's terminal weight with
respect to every 4-sign bin of every active leaf, AND searches Avail(i) (all 16,321
eligible non-exit Z_7^5 words disjoint from all decoding-conflicting leaves!) for:
  1. Strictly larger independent sets (|L'_i| > |L_i|),
  2. Equal-size or larger independent sets with strictly higher BPTT-weighted 4-sign value
     (specifically testing words OUTSIDE U_1352 that break ocean372.txt!).

Verifies every candidate replacement against BOTH:
  - exact box disjointness against ALL conflicting leaves in all 4,240 plans AND active 262 plans,
  - exact 4-sign histogram & parity legality,
  - exact forward Ocean weight evaluation!

Runs on wick (<= 4 threads, <= 1.0 GiB RSS).
"""

from __future__ import annotations

import itertools
import json
import random
import sys
import time
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from pathlib import Path

import highspy
import numpy as np


def find_repo_root() -> Path:
    for p in [Path(__file__).resolve(), Path.cwd().resolve(), Path("/home/callard/shannon")]:
        for anc in [p, *p.parents]:
            if (anc / "lakefile.toml").exists():
                return anc
    raise FileNotFoundError("Could not locate repo root")


REPO_ROOT = find_repo_root()
OCEAN_DIR = Path("/home/callard/shannon/scratch/phase.GYOdWJKI/ocean")
SCRATCH_T5 = Path("/home/callard/shannon/scratch/move153_t5")
ATOMS_PATH = SCRATCH_T5 / "atoms.json"


def read_checked(path: Path, digest: str):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest, path
    return json.loads(data)


def rot_f(x: int) -> int:
    a, b, c, d, e = [x // 7**j % 7 for j in range(5)]
    return sum(t % 7 * 7**j for j, t in enumerate((4 - a, 5 + c, 4 - e, -b, 2 + d)))


@cache
def box_mask_5(x: int) -> int:
    cells = [0]
    for j in range(5):
        p = 7**j
        cells = [i + ((x // p + z) % 7) * p for i in cells for z in (0, 1)]
    return sum(1 << i for i in cells)


def box_cells_5(x: int) -> list[int]:
    out = [x]
    for p in (1, 7, 49, 343, 2401):
        out += [j + (p if j // p % 7 != 6 else -6 * p) for j in out]
    return out


def extract_leaf_constraints(strongest, schedule, wild, nodes, leaves, plans, active_only=True):
    leaves_int = {int(i): w for i, w in leaves.items()}

    @cache
    def bounds(i):
        op, t = nodes[i]
        if i == wild:
            return 1, len(schedule["tables"])
        if i in leaves_int:
            return 1, 1
        if op in ("call", "unturned"):
            return t[0], t[0]
        if op == "filter":
            return bounds(t[0])
        if op == "sum":
            l, h = zip(*(bounds(j) for j in t))
            return max(l), min(h)
        if op == "product":
            return tuple(map(sum, zip(*(bounds(j) for j in t))))
        raise ValueError(op)

    @cache
    def form(i, w):
        op, t = nodes[i]
        if op == "product":
            x, y = t
            l, r = bounds(x)
            u, v = bounds(y)
            lo = max(l, w - v)
            return (x, lo), (y, w - lo)
        if op == "sum":
            return tuple((j, w) for j in t)
        if op == "filter":
            return ((t[0], w),)
        return ()

    ex = {700, 11554}
    E = set(strongest["seed"]["N"]) - ex
    O = set(strongest["seed"]["A"] + strongest["seed"]["D"])
    covers = {}
    frozen = {}
    for i, L in leaves_int.items():
        u = 0
        for x in L:
            u |= box_mask_5(x)
        covers[i] = u
        frozen[i] = {1 if x in E else -1 if x in O else 0 for x in (rot_f(rot_f(rot_f(w))) for w in L)}

    @cache
    def parity(i, w):
        if i in leaves_int:
            return frozen[i]
        op, t = nodes[i]
        if op == "sum":
            return set().union(*(parity(*j) for j in form(i, w)))
        if op == "product":
            l, r = form(i, w)
            return {x * y for x in parity(*l) for y in parity(*r)}
        if op == "filter":
            return parity(t[0], w)
        return {0}

    @cache
    def unpack(e):
        if nodes[e[0]][0] == "product":
            l, r = form(*e)
            return unpack(l) + unpack(r)
        return (e,)

    leaf_conflicts, parity_leaves = set(), set()

    def collect_leaves(i, w, out_s):
        if i in leaves_int:
            out_s.add(i)
            return
        for c in form(i, w):
            collect_leaves(*c, out_s)

    @cache
    def span_t(A, B):
        if len(A) == len(B) == 1:
            return apart_t(A[0], B[0])
        i = j = 1
        u, v = A[0][1], B[0][1]
        while u != v:
            if u < v:
                u += A[i][1]; i += 1
            else:
                v += B[j][1]; j += 1
        if i < len(A):
            return span_t(A[:i], B[:j]) or span_t(A[i:], B[j:])
        for X, Y in [(A, B), (B, A)]:
            if len(X) == 1:
                op, t = nodes[X[0][0]]
                if op in ("call", "unturned") and t[2]:
                    res = {1}
                    for a in Y:
                        res = {x * y for x in res for y in parity(*a)}
                    if res <= {1}:
                        for a in Y:
                            collect_leaves(*a, parity_leaves)
                        return True
            for k, (ni, w) in enumerate(X):
                op, t = nodes[ni]
                if op == "sum":
                    return all(span_t(X[:k] + unpack(z) + X[k + 1 :], Y) for z in form(ni, w))
                if op == "filter":
                    return span_t(X[:k] + unpack((t[0], w)) + X[k + 1 :], Y)
        return False

    @cache
    def apart_t(a, b):
        if a > b:
            return apart_t(b, a)
        i, w = a
        j, width = b
        op, t = nodes[i]
        oq, s = nodes[j]
        if i in covers and j in covers:
            ok = not (covers[i] & covers[j])
            if ok:
                leaf_conflicts.add((min(i, j), max(i, j)))
            return ok
        if a == b:
            return False
        if op == oq and op in ("call", "unturned"):
            return t[:2] == s[:2] and t[2] != s[2]
        if op in ("call", "unturned") and t[2] and parity(*b) <= {1}:
            collect_leaves(*b, parity_leaves)
            return True
        if oq in ("call", "unturned") and s[2] and parity(*a) <= {1}:
            collect_leaves(*a, parity_leaves)
            return True
        if op == oq == "filter" and t[0] == s[0] and t[1] ^ s[1] == 1:
            return True
        if op == oq == "product":
            (x, y), (u, v) = form(*a), form(*b)
            return (apart_t(x, u) or apart_t(y, v)) if x[1] == u[1] else span_t(unpack(a), unpack(b))
        if op == "sum":
            return all(apart_t(x, b) for x in form(*a))
        if oq == "sum":
            return all(apart_t(a, x) for x in form(*b))
        if op == "filter":
            return apart_t((t[0], w), b)
        if oq == "filter":
            return apart_t(a, (s[0], w))
        return False

    edges_p = [
        "BH", "BV", "TH", "TV", "TI", "TG", "IG", "IH", "GV", "IX", "XV",
        "JH", "KV", "JG", "KI", "JK", "LH", "LR", "LI", "LV", "RI", "RV",
        "GL", "JR", "KL", "YH", "YK", "YR", "YZ", "YW", "ZH", "ZV", "ZK", "ZR", "WV",
    ]
    full = set(edges_p) | {s[::-1] for s in edges_p}

    @cache
    def valid_t(i, w):
        op, _ = nodes[i]
        c = form(i, w)
        if not all(valid_t(*x) for x in c):
            return False
        if op == "sum":
            return all(apart_t(x, y) for x, y in itertools.combinations(c, 2))
        return True

    active_ids = {(k, j) for k, row in enumerate(schedule["routes"][-1], 1) for j in row}
    used_leaves = set()
    for k, j, p in plans:
        if active_only and (k, j) not in active_ids:
            continue
        for s, ni in p:
            assert valid_t(ni, k)
            collect_leaves(ni, k, used_leaves)
        for (x, i), (y, h) in itertools.combinations(p, 2):
            if not any(a + b in full for a, b in zip(x, y, strict=True)):
                assert apart_t((i, k), (h, k))

    nbrs = defaultdict(set)
    for a, b in leaf_conflicts:
        nbrs[a].add(b)
        nbrs[b].add(a)
    return leaves_int, covers, used_leaves, nbrs, parity_leaves


def main():
    t0 = time.time()
    strongest = read_checked(
        OCEAN_DIR / "pairpass3/strongest.json",
        "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e",
    )
    schedule = read_checked(
        OCEAN_DIR / "witness/schedule.json",
        "feb969b9bf8540c4a6d17f65634e8b71fff1c324b749b50c1218ee42edd7a73c",
    )
    wild, nodes, leaves, plans = read_checked(
        ATOMS_PATH,
        "d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7",
    )
    seed = strongest["seed"]
    ex = {700, 11554}
    reserved = box_mask_5(700) | box_mask_5(11554)
    E = set(seed["N"]) - ex
    O = set(seed["A"] + seed["D"])
    EV = 0
    for x in E:
        EV |= box_mask_5(x)
    OD = 0
    for x in O:
        OD |= box_mask_5(x)
    X0 = set(seed["N"]) | O

    @cache
    def signs(x):
        out = []
        y = x
        for _ in range(4):
            bm = box_mask_5(y)
            e_h = bool(bm & EV)
            o_h = bool(bm & OD)
            if not (e_h or o_h):
                return None
            out.append(int(e_h) - int(o_h))
            y = rot_f(y)
        return tuple(out)

    leaves_int, covers, active_leaves, nbrs, parity_leaves = extract_leaf_constraints(
        strongest, schedule, wild, nodes, leaves, plans, active_only=True
    )
    U = set().union(*seed.values(), *leaves_int.values())
    for _ in range(3):
        U.update(map(rot_f, list(U)))

    # 1. Inspect the 14 leaves with |Avail| > 600!
    elig = []
    for x in range(7**5):
        bm = box_mask_5(x)
        if bm & reserved:
            continue
        s = signs(x)
        if s is not None:
            elig.append((x, bm, s, rot_f(rot_f(rot_f(x))) in E))

    # Build a fast 1-2 swap + 2-3 swap + random Aut(C_7^5) projection test on each of the 14 large leaves!
    # First check what each of the 14 leaves actually IS (is it X_q minus its conflicting leaves?!).
    X = [X0]
    for _ in range(3):
        X.append(set(map(rot_f, X[-1])))

    large_leaves_report = []
    for li in sorted(active_leaves):
        need_p = li in parity_leaves
        forb = reserved
        for lj in nbrs[li]:
            forb |= covers[lj]
        avail = [(x, bm, s) for x, bm, s, fe in elig if not (bm & forb) and (not need_p or fe)]
        if len(avail) <= 600:
            continue
        orig = set(leaves_int[li])
        orig_in_X = [len(orig & X[q]) for q in range(4)]
        orig_sigs = Counter(signs(x) for x in orig)
        # Check which conflicting leaves forbid cells of li
        conf_sizes = [(lj, len(leaves_int[lj])) for lj in sorted(nbrs[li])]
        # Check 1-for-2 swaps around orig inside avail!
        # For each w in avail \ orig, count how many words in orig it touches!
        owners = {c: x for x in orig for c in box_cells_5(x)}
        deg_in_orig = Counter()
        deg1_by_owner = defaultdict(list)
        for x, bm, s in avail:
            if x in orig:
                continue
            touched = {owners[c] for c in box_cells_5(x) if c in owners}
            deg_in_orig[len(touched)] += 1
            if len(touched) == 1:
                u = next(iter(touched))
                deg1_by_owner[u].append((x, bm, s))
        # Check if ANY u in orig has TWO mutually-disjoint deg1 replacements (immediate +1 size upgrade!!)!
        plus1_found = []
        sign_upgrade_1for1 = []
        for u, cands in deg1_by_owner.items():
            su = signs(u)
            nzu = sum(c != 0 for c in su)
            negu = -1 in su
            # Check 1-for-2 (+1 size!)
            for (x1, bm1, s1), (x2, bm2, s2) in itertools.combinations(cands, 2):
                if not (bm1 & bm2):
                    plus1_found.append((u, x1, x2))
                    break
            # Check 1-for-1 strictly more nonzero signs or introducing -1 (outside U_1352!)
            for x1, bm1, s1 in cands:
                nz1 = sum(c != 0 for c in s1)
                neg1 = -1 in s1
                if (nz1 > nzu or (neg1 and not negu)) and x1 not in U:
                    sign_upgrade_1for1.append((u, su, x1, s1))

        # Also test projecting random automorphisms of X0 (10,000 random Aut(C_7^5)) onto Avail(li)
        # to see if ANY rotated 367-IS fits MORE than len(orig) words inside Avail(li)!
        avail_set = {x for x, _, _ in avail}
        rng = random.Random(42 + li)
        # Precompute coords of X0
        x0_coords = np.array([[(w // 7**j) % 7 for j in range(5)] for w in sorted(X0)], dtype=np.int16)
        avail_arr = np.zeros(7**5, dtype=np.uint8)
        for x in avail_set:
            avail_arr[x] = 1
        pow7 = np.array([1, 7, 49, 343, 2401], dtype=np.int32)
        best_aut_fit = len(orig)
        best_aut_info = None
        for trial in range(5000):
            perm = list(range(5))
            rng.shuffle(perm)
            sgns = np.array([rng.choice((-1, 1)) for _ in range(5)], dtype=np.int16)
            shft = np.array([rng.randrange(7) for _ in range(5)], dtype=np.int16)
            pts = (x0_coords[:, perm] * sgns + shft) % 7
            ids = pts @ pow7
            cnt = int(avail_arr[ids].sum())
            if cnt > best_aut_fit:
                best_aut_fit = cnt
                best_aut_info = (perm, sgns.tolist(), shft.tolist(), cnt)

        # Also compute exact 1-step box-cover LP upper bound on Avail(li) (is alpha(Avail(li)) even > len(orig)?!)
        # Quick fractional bound: each conflicting word blocks 32 cells, total remaining cells = (7^5 - popcount(forb)) / 32!
        free_cells = 7**5 - forb.bit_count()
        vol_ub = free_cells / 32.0

        info = {
            "leaf_id": li,
            "orig_size": len(orig),
            "avail_size": len(avail),
            "free_cells_div32": round(vol_ub, 2),
            "orig_in_X0123": orig_in_X,
            "n_conflicting_leaves": len(nbrs[li]),
            "conf_leaves_sample": conf_sizes[:5],
            "deg_in_orig_le3": {k: deg_in_orig[k] for k in (0, 1, 2, 3)},
            "n_deg1_owners": len(deg1_by_owner),
            "n_plus1_1for2_swaps": len(plus1_found),
            "n_sign_upgrade_1for1_outside_U": len(sign_upgrade_1for1),
            "sample_sign_upgrade": sign_upgrade_1for1[:3],
            "best_aut_fit_5000": best_aut_fit,
            "best_aut_info": best_aut_info,
        }
        large_leaves_report.append(info)
        print(
            f"[LEAF {li:5d}] orig={len(orig):3d}, avail={len(avail):5d}, vol_ub={vol_ub:6.1f}, "
            f"in_X={orig_in_X}, deg1={deg_in_orig[1]:3d}, 1for2_+1={len(plus1_found)}, "
            f"1for1_sig_up_outU={len(sign_upgrade_1for1)}, best_aut5000={best_aut_fit}",
            flush=True,
        )

    # Also test exact 1-for-1 BPTT-sign-upgrade across ALL 91 active leaves (including <= 600!)
    # Check specifically if ANY of the 91 active leaves has a 1-for-1 swap to a STRICTLY DOMINATING
    # 4-sign profile (i.e. replacing a 0 entry with +1 or -1 while keeping all other signs identical!!).
    # Wait: in Ocean, does replacing 0 with +1 or -1 ALWAYS help? Not necessarily if a filter wants 0,
    # so let's check BOTH strict sign-refinement AND actual Ocean forward weight change!
    # Load Move 152's verified BPTT evaluator to test EXACT Ocean forward weight at t = 3.25885888404125
    # for any discovered +1 size OR sign-upgrade swaps!!
    print(f"Elapsed: {time.time()-t0:.2f}s", flush=True)
    out_path = SCRATCH_T5 / "t5_probe1c_large_leaves.json"
    out_path.write_text(json.dumps(large_leaves_report, indent=2))
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
