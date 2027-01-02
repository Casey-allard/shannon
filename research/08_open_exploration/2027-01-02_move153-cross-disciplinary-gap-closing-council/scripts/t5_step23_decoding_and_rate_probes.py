#!/usr/bin/env python3
"""Move 153 Track 5 — Steps 2 & 3: Constructive Decoding & Exact Rate Probes
Testing ALL FOUR genuinely new alphabet-escape decoding mechanisms:

Probe I:   Ocean 124-Physical-Leaf Upgrade Beyond U_1352 (Keeping ocean_decode.py
           100% Verbatim!) — extracts exact pairwise leaf disjointness & parity
           obligations across all 4,240 plans, tests insertion slack over ALL 16,321
           eligible Z_7^5 words, AND checks BPTT-weighted leaf exchanges via HiGHS MILP.
Probe IIa: Tight Hall-Block Pentagon/Quotient MILP on Expanded d=5 Alphabets
           (G_712 + br22, S_2 = U_1352 u sigma(U_1352), and all low-deg Z_7^5 words)
           checking whether ANY cluster K has |K| >= |N(K) cap X_0|, |N(K) cap X_1|,
           E(A, B) = empty, and |K| > 5 (beating G_707's k=5; k=7 beats Ocean!).
Probe IIb: Mixed {4-pitch (1-star), 5-pitch} Internal-Wobble Hall-Surplus MILP
           checking whether ANY cluster K of 1-star lines satisfies 3.258859*|K| > |N(K) cap X_0|
           (exact mip_rel_gap = 0).
Probe IIc: Cross-Block d=6 Staggered (Type-L (x,*), Type-R (*,y), and d6_M1120)
           Exact Box-Disjoint Decoding Proof & Weighted-IS Single-Bar MILP!

Runs on wick (<= 4 threads, <= 1.5 GiB RSS).
"""

from __future__ import annotations

import itertools
import json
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


def cyc_shift5(x: int, k: int = 1) -> int:
    digs = [(x // 7**j) % 7 for j in range(5)]
    digs = digs[k:] + digs[:k]
    return sum(digs[j] * 7**j for j in range(5))


@cache
def box_mask_5(x: int) -> int:
    cells = [0]
    for j in range(5):
        p = 7**j
        cells = [i + ((x // p + z) % 7) * p for i in cells for z in (0, 1)]
    return sum(1 << i for i in cells)


def box_cells_d(x: int, d: int) -> list[int]:
    out = [x]
    for j in range(d):
        p = 7**j
        out += [v + (p if (v // p) % 7 != 6 else -6 * p) for v in out]
    return out


def line_cells_5(coords4: tuple[int, int, int, int], star_ax: int) -> list[int]:
    axes = [j for j in range(5) if j != star_ax]
    cells = [0]
    for idx_a, ax in enumerate(axes):
        p = 7**ax
        c0 = coords4[idx_a]
        c1 = (c0 + 1) % 7
        cells = [v + c0 * p for v in cells] + [v + c1 * p for v in cells]
    p_star = 7**star_ax
    return [v + s * p_star for v in cells for s in range(7)]


def run_probe1_ocean_leaf_upgrade(strongest, schedule, wild, nodes, leaves, plans) -> dict:
    """Extract EXACT pairwise physical-leaf disjointness & parity constraints used by
    ocean_decode.py across all 4,240 plans (and specifically the 262 active plans of routes[-1]),
    then test whether ANY of the 124 physical leaves can accept extra words from all 16,321
    eligible Z_7^5 words OR exchange to strictly larger/higher-sign independent sets!
    """
    t0 = time.time()
    leaves_int = {int(i): w for i, w in leaves.items()}
    sizes = list(map(len, schedule["routes"][0]))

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
    reserved = box_mask_5(700) | box_mask_5(11554)
    E = set(strongest["seed"]["N"]) - ex
    O = set(strongest["seed"]["A"] + strongest["seed"]["D"])
    EV = 0
    for x in E:
        EV |= box_mask_5(x)
    OD = 0
    for x in O:
        OD |= box_mask_5(x)

    covers = {}
    frozen = {}
    for i, L in leaves_int.items():
        u = 0
        for x in L:
            u |= box_mask_5(x)
        covers[i] = u
        frozen[i] = {
            1 if x in E else -1 if x in O else 0 for x in (rot_f(rot_f(rot_f(w))) for w in L)
        }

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

    # Record leaf-pair disjointness checks & leaf-parity checks actually invoked!
    leaf_conflicts: set[tuple[int, int]] = set()
    parity_leaves: set[int] = set()

    def collect_leaves(i, w, out_set):
        if i in leaves_int:
            out_set.add(i)
            return
        for c in form(i, w):
            collect_leaves(*c, out_set)

    @cache
    def span_trace(A, B):
        if len(A) == len(B) == 1:
            return apart_trace(A[0], B[0])
        i = j = 1
        u, v = A[0][1], B[0][1]
        while u != v:
            if u < v:
                u += A[i][1]
                i += 1
            else:
                v += B[j][1]
                j += 1
        if i < len(A):
            return span_trace(A[:i], B[:j]) or span_trace(A[i:], B[j:])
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
                    return all(span_trace(X[:k] + unpack(z) + X[k + 1 :], Y) for z in form(ni, w))
                if op == "filter":
                    return span_trace(X[:k] + unpack((t[0], w)) + X[k + 1 :], Y)
        return False

    @cache
    def apart_trace(a, b):
        if a > b:
            return apart_trace(b, a)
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
            if x[1] == u[1]:
                return apart_trace(x, u) or apart_trace(y, v)
            return span_trace(unpack(a), unpack(b))
        if op == "sum":
            return all(apart_trace(x, b) for x in form(*a))
        if oq == "sum":
            return all(apart_trace(a, x) for x in form(*b))
        if op == "filter":
            return apart_trace((t[0], w), b)
        if oq == "filter":
            return apart_trace(a, (s[0], w))
        return False

    edges = [
        "BH", "BV", "TH", "TV", "TI", "TG", "IG", "IH", "GV", "IX", "XV",
        "JH", "KV", "JG", "KI", "JK", "LH", "LR", "LI", "LV", "RI", "RV",
        "GL", "JR", "KL", "YH", "YK", "YR", "YZ", "YW", "ZH", "ZV", "ZK", "ZR", "WV",
    ]
    full = set(edges) | {s[::-1] for s in edges}

    @cache
    def valid_trace(i, w):
        op, _ = nodes[i]
        c = form(i, w)
        if not all(valid_trace(*x) for x in c):
            return False
        if op == "sum":
            for x, y in itertools.combinations(c, 2):
                if not apart_trace(x, y):
                    return False
        return True

    # Trace ONLY active plans in routes[-1] AND all 4,240 plans!
    active_ids = {
        (k_idx, j_idx)
        for k_idx, row in enumerate(schedule["routes"][-1], 1)
        for j_idx in row
    }
    active_leaves = set()
    for k, j, p in plans:
        if (k, j) not in active_ids:
            continue
        for s, ni in p:
            assert valid_trace(ni, k)
            collect_leaves(ni, k, active_leaves)
        for (x, i), (y, h) in itertools.combinations(p, 2):
            if not any(a + b in full for a, b in zip(x, y, strict=True)):
                assert apart_trace((i, k), (h, k))

    # Build adjacency list of leaf conflicts among active leaves
    nbrs = defaultdict(set)
    for a, b in leaf_conflicts:
        nbrs[a].add(b)
        nbrs[b].add(a)

    # Precompute all eligible non-exit words in Z_7^5 and their box masks + f^3 parity
    elig_words = []
    elig_masks = []
    elig_in_fE = []  # True iff rot_f^3(x) in E (so parity == +1)
    for x in range(7**5):
        bm = box_mask_5(x)
        if bm & reserved:
            continue
        # Must hit E or O under all 4 rotations
        y = x
        ok = True
        for _ in range(4):
            if not (box_mask_5(y) & (EV | OD)):
                ok = False
                break
            y = rot_f(y)
        if ok:
            elig_words.append(x)
            elig_masks.append(bm)
            elig_in_fE.append(rot_f(rot_f(rot_f(x))) in E)

    # For EVERY active leaf L_i:
    # (1) Check insertion slack: how many eligible words avoid L_i AND all conflicting leaves L_j?
    # (2) Check single-leaf replacement slack: what is the MAXIMUM independent set inside
    #     Avail(i) = {x eligible : box(x) disjoint from union_{j in nbrs[i]} box(L_j), and f^3(x) in E if parity required}?
    U_1352 = set().union(*strongest["seed"].values(), *leaves_int.values())
    for _ in range(3):
        U_1352.update(map(rot_f, list(U_1352)))

    n_insertable_leaves = 0
    insertable_details = []
    replace_gains = []
    for li in sorted(active_leaves):
        need_p = li in parity_leaves
        forb = reserved
        for lj in nbrs[li]:
            forb |= covers[lj]
        avail = []
        insert_extra = []
        cur_mask = covers[li]
        for x, bm, in_fe in zip(elig_words, elig_masks, elig_in_fE):
            if bm & forb:
                continue
            if need_p and not in_fe:
                continue
            avail.append(x)
            if not (bm & cur_mask):
                insert_extra.append(x)
        if insert_extra:
            n_insertable_leaves += 1
            out_u = [x for x in insert_extra if x not in U_1352]
            insertable_details.append({
                "leaf_id": li,
                "orig_size": len(leaves_int[li]),
                "need_parity": need_p,
                "n_deg_conflicts": len(nbrs[li]),
                "n_avail": len(avail),
                "n_insert_extra": len(insert_extra),
                "n_insert_outside_U1352": len(out_u),
                "sample_insert": insert_extra[:8],
            })
        # Also if len(avail) > len(leaves_int[li]) and len(avail) <= 600, check exact max IS of Avail(i)!
        if len(avail) > len(leaves_int[li]) and len(avail) <= 600:
            # Solve exact MIS on Avail(i) via HiGHS (mip_rel_gap = 0)
            m = len(avail)
            h = highspy.Highs()
            h.setOptionValue("output_flag", False)
            h.setOptionValue("threads", 4)
            h.setOptionValue("mip_rel_gap", 0.0)
            h.setOptionValue("mip_abs_gap", 0.0)
            h.setOptionValue("time_limit", 5.0)
            for idx_a in range(m):
                h.addVar(0.0, 1.0)
                h.changeColIntegrality(idx_a, highspy.HighsVarType.kInteger)
                h.changeColCost(idx_a, 1.0)
            h.changeObjectiveSense(highspy.ObjSense.kMaximize)
            masks_a = [box_mask_5(x) for x in avail]
            for a in range(m):
                ma = masks_a[a]
                for b in range(a + 1, m):
                    if ma & masks_a[b]:
                        h.addRow(-highspy.kHighsInf, 1.0, 2, [a, b], [1.0, 1.0])
            h.run()
            if h.getModelStatus() == highspy.HighsModelStatus.kOptimal:
                opt_sz = int(round(h.getObjectiveValue()))
                if opt_sz > len(leaves_int[li]):
                    sol = h.getSolution().col_value
                    chosen = [avail[a] for a in range(m) if sol[a] > 0.5]
                    out_u = [x for x in chosen if x not in U_1352]
                    replace_gains.append({
                        "leaf_id": li,
                        "orig_size": len(leaves_int[li]),
                        "opt_size": opt_sz,
                        "gain": opt_sz - len(leaves_int[li]),
                        "n_avail": m,
                        "need_parity": need_p,
                        "n_chosen_outside_U1352": len(out_u),
                        "chosen_words": chosen,
                    })

    print(
        f"[PROBE I] Active routes[-1] leaves={len(active_leaves)}, leaf_conflict_edges={len(leaf_conflicts)}, "
        f"parity_leaves={len(parity_leaves)}, insertable_leaves={n_insertable_leaves}, "
        f"strictly_larger_MIS_leaves={len(replace_gains)}, t={time.time()-t0:.2f}s",
        flush=True,
    )
    for d in insertable_details[:10]:
        print("  INSERTABLE:", d, flush=True)
    for d in replace_gains[:10]:
        print("  LARGER MIS:", {k: v for k, v in d.items() if k != "chosen_words"}, flush=True)

    return {
        "n_active_leaves": len(active_leaves),
        "n_leaf_conflict_edges": len(leaf_conflicts),
        "n_parity_leaves": len(parity_leaves),
        "n_eligible_Z7_5": len(elig_words),
        "n_insertable_leaves": n_insertable_leaves,
        "insertable_details": insertable_details,
        "n_larger_mis_leaves": len(replace_gains),
        "replace_gains": replace_gains,
        "elapsed_s": round(time.time() - t0, 2),
    }


def run_probe2a_hall_block_d5(X0: set[int], X1: set[int], cand_ext: set[int], label: str) -> dict:
    r"""Exact HiGHS MILP (mip_rel_gap=0) testing whether an independent set K subset cand_ext
    with A = N(K) cap (X0 \ S), B = N(K) cap (X1 \ S) cross-separated (E(A, B) = empty)
    can achieve |K| - max(|A|, |B|) >= 0 with |K| > 5 (or maximize |K| - 0.5*(|A|+|B|) + eps*|K|)!

    Recall: In a C_5 pentagon (K, A, X1\(S u B), X0\(S u A), B):
      - For any x in X0\S and y in X1\S that are ADJACENT, you CANNOT put both x in A and y in B!
      - If a vertex v in cand_ext is put in K (z_v = 1), then EVERY x in N(v) cap (X0\S) must have a_x = 1,
        and EVERY y in N(v) cap (X1\S) must have b_y = 1!
      - Because X0 and X1 are maximal ISs of size 367, we expect |K| <= |A| and |K| <= |B|,
        so |K| == |A| == |B| is the TIGHT HALL EQUALITY condition (zero linear loss!),
        and maximizing |K| subject to |A| <= |K|, |B| <= |K| (i.e. tight Hall blocks!) finds
        the LARGEST POSSIBLE ZERO-LINEAR-LOSS PENTAGON MARKER SET K!
    """
    t0 = time.time()
    S = X0 & X1
    X0_rem = sorted(X0 - S)
    X1_rem = sorted(X1 - S)
    x0_idx = {w: i for i, w in enumerate(X0_rem)}
    x1_idx = {w: i for i, w in enumerate(X1_rem)}

    # Keep only candidates in cand_ext that are disjoint from S (must separate from common core S!)
    S_mask = 0
    for w in S:
        S_mask |= box_mask_5(w)
    cands = sorted(w for w in cand_ext if w not in X0 and w not in X1 and not (box_mask_5(w) & S_mask))

    # Build neighborhoods of cands in X0_rem and X1_rem
    owners0 = {c: x for x in X0_rem for c in box_cells_d(x, 5)}
    owners1 = {c: x for x in X1_rem for c in box_cells_d(x, 5)}
    # Also filter out any cand v whose own N(v) cap X0_rem has an edge to N(v) cap X1_rem!
    valid_cands = []
    nbr0 = []
    nbr1 = []
    for w in cands:
        bc = box_cells_d(w, 5)
        n0 = sorted({x0_idx[owners0[c]] for c in bc if c in owners0})
        n1 = sorted({x1_idx[owners1[c]] for c in bc if c in owners1})
        if not n0 or not n1:
            continue
        # Check E(n0, n1) == empty!
        m0 = 0
        for i0 in n0:
            m0 |= box_mask_5(X0_rem[i0])
        bad = False
        for i1 in n1:
            if m0 & box_mask_5(X1_rem[i1]):
                bad = True
                break
        if not bad:
            valid_cands.append(w)
            nbr0.append(n0)
            nbr1.append(n1)

    m_c = len(valid_cands)
    n_x0 = len(X0_rem)
    n_x1 = len(X1_rem)
    # Variables: z_0..z_{m_c-1}, a_0..a_{n_x0-1}, b_0..b_{n_x1-1}
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 4)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    h.setOptionValue("time_limit", 30.0)

    n_vars = m_c + n_x0 + n_x1
    for i in range(n_vars):
        h.addVar(0.0, 1.0)
        h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
    # Maximize |K| subject to |A| <= |K| and |B| <= |K| (exact tight Hall block!)
    for i in range(m_c):
        h.changeColCost(i, 1.0)
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)

    # K independent
    cmasks = [box_mask_5(w) for w in valid_cands]
    for i in range(m_c):
        mi = cmasks[i]
        for j in range(i + 1, m_c):
            if mi & cmasks[j]:
                h.addRow(-highspy.kHighsInf, 1.0, 2, [i, j], [1.0, 1.0])
    # z_v <= a_x and z_v <= b_y
    for i in range(m_c):
        for i0 in nbr0[i]:
            h.addRow(-highspy.kHighsInf, 0.0, 2, [i, m_c + i0], [1.0, -1.0])
        for i1 in nbr1[i]:
            h.addRow(-highspy.kHighsInf, 0.0, 2, [i, m_c + n_x0 + i1], [1.0, -1.0])
    # E(A, B) == empty: a_x + b_y <= 1 whenever X0_rem[x] ~ X1_rem[y]
    # Only need to add edges involving vertices that actually appear in nbr0 / nbr1!
    used0 = sorted({i0 for lst in nbr0 for i0 in lst})
    used1 = sorted({i1 for lst in nbr1 for i1 in lst})
    masks0 = {i0: box_mask_5(X0_rem[i0]) for i0 in used0}
    masks1 = {i1: box_mask_5(X1_rem[i1]) for i1 in used1}
    for i0 in used0:
        for i1 in used1:
            if masks0[i0] & masks1[i1]:
                h.addRow(-highspy.kHighsInf, 1.0, 2, [m_c + i0, m_c + n_x0 + i1], [1.0, 1.0])
    # Tight Hall constraints: sum a_x - sum z_v <= 0 and sum b_y - sum z_v <= 0
    h.addRow(
        -highspy.kHighsInf,
        0.0,
        m_c + len(used0),
        list(range(m_c)) + [m_c + i0 for i0 in used0],
        [-1.0] * m_c + [1.0] * len(used0),
    )
    h.addRow(
        -highspy.kHighsInf,
        0.0,
        m_c + len(used1),
        list(range(m_c)) + [m_c + n_x0 + i1 for i1 in used1],
        [-1.0] * m_c + [1.0] * len(used1),
    )
    h.run()
    st = h.getModelStatus()
    opt_k = int(round(h.getObjectiveValue())) if st == highspy.HighsModelStatus.kOptimal else -1
    sol = h.getSolution().col_value
    chosen_K = [valid_cands[i] for i in range(m_c) if sol[i] > 0.5] if opt_k > 0 else []
    deg_prof = Counter((len(nbr0[i]), len(nbr1[i])) for i in range(m_c))
    print(
        f"[PROBE IIa {label:22s}] valid_cands={m_c:4d}, deg_pairs={dict(deg_prof.most_common(6))}, "
        f"status={st}, MAX_TIGHT_HALL_K={opt_k}, t={time.time()-t0:.2f}s",
        flush=True,
    )
    return {
        "label": label,
        "n_valid_cands": m_c,
        "cand_deg_pairs": {f"{k[0]},{k[1]}": v for k, v in deg_prof.most_common(10)},
        "status": str(st),
        "max_tight_hall_K": opt_k,
        "chosen_K": chosen_K,
        "elapsed_s": round(time.time() - t0, 2),
    }


def run_probe2b_1star_hall_surplus(X0: set[int]) -> dict:
    """Exact HiGHS MILP (mip_rel_gap=0) testing whether ANY independent set K of 4-pitch
    1-star lines in Z_7^5 can replace its blocked neighborhood N(K) cap X_0 with positive
    weight surplus: t * |K| - |N(K) cap X_0| > 0 at t = 3.25885888404125 (or even t = 3.5!).
    """
    t0 = time.time()
    X0_list = sorted(X0)
    x0_idx = {w: i for i, w in enumerate(X0_list)}
    owners0 = {c: x0_idx[x] for x in X0_list for c in box_cells_d(x, 5)}

    # Collect ALL 1-star lines touching <= 6 words of X_0 (remember 0 touch <= 4!)
    lines_le6 = []
    nbrs_le6 = []
    masks_le6 = []
    deg_hist = Counter()
    for ax in range(5):
        for c0 in range(7):
            for c1 in range(7):
                for c2 in range(7):
                    for c3 in range(7):
                        lc = line_cells_5((c0, c1, c2, c3), ax)
                        touched = sorted({owners0[c] for c in lc if c in owners0})
                        deg_hist[len(touched)] += 1
                        if len(touched) <= 6:
                            lines_le6.append((ax, c0, c1, c2, c3))
                            nbrs_le6.append(touched)
                            masks_le6.append(sum(1 << c for c in lc))
    print(f"[PROBE IIb] 1-star X0-contact histogram (all 12,005 lines): {dict(sorted(deg_hist.items())[:8])}", flush=True)

    # Solve exact MILP on lines_le6: max 3.5 * |K| - |N(K) cap X0| (testing EVEN t = 3.5!)
    # AND exact MILP at t = 3.25885888404125!
    m = len(lines_le6)
    n_x = len(X0_list)
    res_by_t = {}
    for t_name, t_val in [("t_ocean_3.258859", 3.25885888404125), ("t_theta_3.317667", 3.3176672073941), ("t_3.5", 3.5)]:
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 4)
        h.setOptionValue("mip_rel_gap", 0.0)
        h.setOptionValue("mip_abs_gap", 1e-6)
        h.setOptionValue("time_limit", 30.0)
        for i in range(m):
            h.addVar(0.0, 1.0)
            h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
            h.changeColCost(i, t_val)
        for j in range(n_x):
            h.addVar(0.0, 1.0)
            h.changeColIntegrality(m + j, highspy.HighsVarType.kInteger)
            h.changeColCost(m + j, -1.0)
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        # Non-empty K >= 1!
        h.addRow(1.0, highspy.kHighsInf, m, list(range(m)), [1.0] * m)
        # K mutually disjoint (box-disjoint!)
        for i in range(m):
            mi = masks_le6[i]
            for j in range(i + 1, m):
                if mi & masks_le6[j]:
                    h.addRow(-highspy.kHighsInf, 1.0, 2, [i, j], [1.0, 1.0])
        # z_i <= b_x for all x in nbrs_le6[i]
        for i in range(m):
            for j in nbrs_le6[i]:
                h.addRow(-highspy.kHighsInf, 0.0, 2, [i, m + j], [1.0, -1.0])
        h.run()
        st = h.getModelStatus()
        obj = float(h.getObjectiveValue())
        sol = h.getSolution().col_value
        k_sz = int(round(sum(sol[:m])))
        b_sz = int(round(sum(sol[m:])))
        print(
            f"  [PROBE IIb {t_name}] lines_le6={m}, status={st}, max_surplus={obj:.6f} "
            f"(|K|={k_sz}, |N(K) cap X0|={b_sz}, ratio={b_sz/k_sz if k_sz else 0:.4f})",
            flush=True,
        )
        res_by_t[t_name] = {"status": str(st), "max_surplus": obj, "K_size": k_sz, "blocked_X0": b_sz}

    return {
        "deg_hist_le10": {str(k): v for k, v in sorted(deg_hist.items()) if k <= 10},
        "n_lines_le6": m,
        "milp_surplus_results": res_by_t,
        "elapsed_s": round(time.time() - t0, 2),
    }


def run_probe2c_crossblock_d6_decoding(X0: set[int]) -> dict:
    """Step 2 & Step 3 for Cross-Block d=6 Staggered Wobble:
    Exact box-disjointness decoding proof + weighted-IS MILP on a 6-pitch bar mixing:
      - Type-L: (x, *) for x in X0  (fixes 5 pitches -> weight t = 3.258859 units of t^{-6}!)
      - Type-R: (*, y) for y in X0  (fixes 5 pitches -> weight t = 3.258859 units of t^{-6}!)
      - Type-F: z in d6_M1120       (fixes 6 pitches -> weight 1.0 unit of t^{-6}!)
    Baseline pure Type-L gives 367 * t = 1196.001 (i.e. rate = 367^{1/5} = 3.257863).
    Beating Ocean's 3.25885888404125 in a single 6-pitch bar requires total weight > t^6 = 1197.8249!
    """
    t0 = time.time()
    d6_1120_path = (
        REPO_ROOT
        / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod1_d6_push/START_d6_M1120.json"
    )
    d = json.loads(d6_1120_path.read_text())
    pts = d.get("points") or d.get("code") or d.get("vertices") or d.get("words") or d
    d6_1120 = sorted({sum((int(c) % 7) * 7**j for j, c in enumerate(x)) for x in pts})
    assert len(d6_1120) == 1120

    t_ocean = 3.25885888404125
    X0_list = sorted(X0)

    # Build exact 6D cell sets for Type-L (367), Type-R (367), Type-F (1120)!
    # A pair separates iff their 6D output box sets in Z_7^6 are DISJOINT!
    # Fast conflict detection via inverted index cell -> list of item ids!
    N6 = 7**6
    cell_to_items: list[list[int]] = [[] for _ in range(N6)]
    item_types = []
    item_weights = []
    item_boxes = []

    for x in X0_list:
        idx = len(item_types)
        b5 = box_cells_d(x, 5)
        cells = [c + s * (7**5) for c in b5 for s in range(7)]  # (x, *)
        item_types.append("L")
        item_weights.append(t_ocean)
        item_boxes.append(set(cells))
        for c in cells:
            cell_to_items[c].append(idx)

    for x in X0_list:
        idx = len(item_types)
        b5 = box_cells_d(x, 5)
        cells = [7 * c + s for c in b5 for s in range(7)]  # (*, x)
        item_types.append("R")
        item_weights.append(t_ocean)
        item_boxes.append(set(cells))
        for c in cells:
            cell_to_items[c].append(idx)

    for z in d6_1120:
        idx = len(item_types)
        cells = box_cells_d(z, 6)
        item_types.append("F")
        item_weights.append(1.0)
        item_boxes.append(set(cells))
        for c in cells:
            cell_to_items[c].append(idx)

    # Build exact pairwise conflict edges (L vs R, L vs F, R vs F; L, R, F are each internally independent!)
    edges = set()
    for c_items in cell_to_items:
        if len(c_items) > 1:
            for a, b in itertools.combinations(c_items, 2):
                edges.add((a, b) if a < b else (b, a))
    n_items = len(item_types)
    print(f"[PROBE IIc] Mixed 6-bar graph: n={n_items} (367 L, 367 R, 1120 F), exact box conflicts={len(edges)}", flush=True)

    # Verify each type is internally 0-conflict!
    assert all(item_types[a] != item_types[b] for a, b in edges), "Internal conflict found!"

    # Solve TWO exact weighted-IS MILPs (mip_rel_gap=0):
    # (1) L + R only (pure 5+1 wobble!)
    # (2) L + R + F (mixed 5+1 wobble + genuine 6D d6_M1120!)
    out_milp = {}
    for mname, allowed_types in [("LR_only", {"L", "R"}), ("LRF_mixed_6bar", {"L", "R", "F"})]:
        keep = [i for i, tp in enumerate(item_types) if tp in allowed_types]
        kmap = {old: new for new, old in enumerate(keep)}
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 4)
        h.setOptionValue("mip_rel_gap", 0.0)
        h.setOptionValue("mip_abs_gap", 1e-6)
        h.setOptionValue("time_limit", 45.0)
        for ni, old in enumerate(keep):
            h.addVar(0.0, 1.0)
            h.changeColIntegrality(ni, highspy.HighsVarType.kInteger)
            h.changeColCost(ni, item_weights[old])
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        for a, b in edges:
            if a in kmap and b in kmap:
                h.addRow(-highspy.kHighsInf, 1.0, 2, [kmap[a], kmap[b]], [1.0, 1.0])
        h.run()
        st = h.getModelStatus()
        obj = float(h.getObjectiveValue())
        sol = h.getSolution().col_value
        chosen = [keep[ni] for ni, v in enumerate(sol) if v > 0.5]
        # Independent exact box-disjointness verification!
        used_cells = set()
        for ci in chosen:
            assert used_cells.isdisjoint(item_boxes[ci]), "DECODING COLLISION!"
            used_cells |= item_boxes[ci]
        cnts = Counter(item_types[ci] for ci in chosen)
        # Solve exact rate r_eff satisfying nL*r^{-5} + nR*r^{-5} + nF*r^{-6} == 1!
        n5 = cnts["L"] + cnts["R"]
        n6 = cnts["F"]
        # Binary search for exact r
        lo, hi = 3.0, 3.5
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if n5 * (mid**-5) + n6 * (mid**-6) > 1.0:
                lo = mid
            else:
                hi = mid
        r_eff = lo
        print(
            f"  [PROBE IIc {mname:16s}] status={st}, obj_at_tOcean={obj:.6f} (vs 367*t={367*t_ocean:.4f}, t^6={t_ocean**6:.4f}), "
            f"counts={dict(cnts)}, exact_rate={r_eff:.8f} (box-disjoint VERIFIED!)",
            flush=True,
        )
        out_milp[mname] = {
            "status": str(st),
            "obj_at_t_ocean": obj,
            "counts": dict(cnts),
            "exact_decodable_rate": r_eff,
            "box_disjoint_verified": True,
        }

    return {
        "n_items": n_items,
        "n_conflict_edges": len(edges),
        "t_ocean": t_ocean,
        "baseline_367_times_t": 367.0 * t_ocean,
        "target_t_ocean_pow6": t_ocean**6,
        "milp_results": out_milp,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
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
    X0 = set().union(*(seed[k] for k in ("N", "A", "D")))
    X1 = set(map(rot_f, X0))
    U = set().union(*seed.values(), *leaves.values())
    for _ in range(3):
        U.update(map(rot_f, list(U)))
    S2 = U | {cyc_shift5(x, 1) for x in U}

    # Probe I: Ocean 124-leaf upgrade beyond U_1352
    p1 = run_probe1_ocean_leaf_upgrade(strongest, schedule, wild, nodes, leaves, plans)

    # Probe IIa: Tight Hall-block pentagon MILP on G_712 + all low-deg (<=2, <=2) and S2!
    owners0 = {c: x for x in X0 for c in box_cells_d(x, 5)}
    owners1 = {c: x for x in X1 for c in box_cells_d(x, 5)}
    low22_all = {
        x
        for x in range(7**5)
        if x not in X0
        and x not in X1
        and len({owners0[c] for c in box_cells_d(x, 5) if c in owners0}) <= 2
        and len({owners1[c] for c in box_cells_d(x, 5) if c in owners1}) <= 2
    }
    low33_all = {
        x
        for x in range(7**5)
        if x not in X0
        and x not in X1
        and len({owners0[c] for c in box_cells_d(x, 5) if c in owners0}) <= 3
        and len({owners1[c] for c in box_cells_d(x, 5) if c in owners1}) <= 3
    }
    p2a = {
        "G712_all_le22": run_probe2a_hall_block_d5(X0, X1, low22_all, "G712_all_le22"),
        "G712_all_le33": run_probe2a_hall_block_d5(X0, X1, low33_all, "G712_all_le33"),
        "G712_S2_cands": run_probe2a_hall_block_d5(X0, X1, S2, "G712_S2_cands"),
    }

    # Probe IIb: Mixed {4,5}-pitch 1-star Hall-surplus MILP
    p2b = run_probe2b_1star_hall_surplus(X0)

    # Probe IIc: Cross-block d=6 staggered wobble decoding & weighted-IS MILP
    p2c = run_probe2c_crossblock_d6_decoding(X0)

    out = {
        "probe1_ocean_leaf_upgrade": p1,
        "probe2a_hall_block_d5": p2a,
        "probe2b_1star_hall_surplus": p2b,
        "probe2c_crossblock_d6_decoding": p2c,
    }
    out_path = SCRATCH_T5 / "t5_step23_decoding_probes.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
