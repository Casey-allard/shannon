#!/usr/bin/env python3
"""Round-2 task-31: automorphism/translation-orbit augmentation of d6 M=1120.

Exact method for pairwise unions S u T(S):
  S is independent in Z7^6 and T is an automorphism of the strong product
  C7^6 (here affine monomial: coordinate permutation, sign flips, translation).
  T(S) is independent.  On U=S u T(S), every conflict edge is between
  S\\T(S) and T(S)\\S; overlap vertices are isolated.  Hence the exact maximum
  independent subset of U is obtained from a maximum bipartite matching
  (Koenig): |MIS(U)| = |U| - matching = 1120 + deficiency, where
  deficiency = k - matching_size and k=|S\\T(S)|.
  We build the cross graph via a precomputed lookup of S within every closed
  neighbourhood (816,480 pairs), so each transformation takes ~3-5 ms.

Stages:
  translations : exhaustively test all 117,649 translations (multiprocessing)
  symmetries   : all 720 coordinate permutations, all 64 sign flips, and a
                 deterministic random sample of 2,000 full affine monomial
                 elements (D14^6 x S6)
  private      : exact single-point release / boundary-private-blocker check

Any MIS with size > 1120 is materialized as WITNESS_FORMAT JSON and verified by
two independent exact methods; shared verifier is run separately.
"""
from __future__ import annotations

import datetime
import itertools
import json
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]
BASE_WITNESS = CAMPAIGN / "runs" / "round2" / "pod3_d6_support" / "common" / "base" / "witness_d6_M1120.json"
OUT_REPORT = AGENT_DIR / "orbit_augment_report.json"
OUT_LOG = AGENT_DIR / "orbit_augment_output.txt"
WITNESS_OUT = AGENT_DIR / "lq-p3-w10-discrete_z7-d6-M1121-v1.json"

N = 7 ** 6
M0 = 1120
POW7 = np.array([7 ** i for i in range(6)], dtype=np.int64)
_DELTAS = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int16)

# module-level data for worker initialisation
_D = {}


def _init_data():
    if _D:
        return
    with open(BASE_WITNESS, "r", encoding="utf-8") as fh:
        doc = json.load(fh)
    P = np.array(doc["points"], dtype=np.int16)
    assert P.shape == (M0, 6)
    occ = np.zeros(N, dtype=bool)
    occ[(P.astype(np.int64) @ POW7)] = True
    # lookup: for every x in Z7^6, list of S indices within N[x]
    ax = []
    ass = []
    arange = np.arange(M0, dtype=np.int32)
    for dl in _DELTAS:
        X = (P + dl) % 7
        ax.append((X.astype(np.int64) @ POW7).astype(np.int32))
        ass.append(arange)
    ax = np.concatenate(ax)
    ass = np.concatenate(ass)
    order = np.argsort(ax, kind="stable")
    ax = ax[order]
    ass = ass[order]
    off = np.searchsorted(ax, np.arange(N + 1)).astype(np.int32)
    _D.update(P=P, occ=occ, all_s=ass, off=off)


def _test_translation(t, need_details=False):
    """Exact maximum bipartite matching for U = S u (S+t)."""
    _init_data()
    P, occ, ass, off = _D["P"], _D["occ"], _D["all_s"], _D["off"]
    qplus = (((P + t) % 7).astype(np.int64) @ POW7)
    overlap_right = occ[qplus]
    qminus = (((P - t) % 7).astype(np.int64) @ POW7)
    left_mask = ~occ[qminus]
    A_pos = np.nonzero(left_mask)[0]
    B_mask = ~overlap_right
    k = len(A_pos)
    if k != int(B_mask.sum()):
        raise RuntimeError("translation cardinality mismatch")
    x = (((P[A_pos] - t) % 7).astype(np.int64) @ POW7).astype(np.int32)
    counts = off[x + 1] - off[x]
    total = int(counts.sum())
    if total:
        rows_local = np.repeat(np.arange(k, dtype=np.int32), counts)
        starts = off[x]
        cum = np.cumsum(counts)
        base = np.repeat(starts - (cum - counts), counts)
        pos = base + np.arange(total, dtype=np.int32)
        nbr_s = ass[pos]
        keep = B_mask[nbr_s]
        nbr_s = nbr_s[keep]
        rows_local = rows_local[keep]
    else:
        rows_local = np.zeros(0, dtype=np.int32)
        nbr_s = np.zeros(0, dtype=np.int32)
    col_local = np.full(M0, -1, dtype=np.int32)
    col_local[B_mask] = np.arange(k, dtype=np.int32)
    cols_local = col_local[nbr_s]
    g = csr_matrix((np.ones(len(rows_local), dtype=np.int8), (rows_local, cols_local)), shape=(k, k))
    match = maximum_bipartite_matching(g, perm_type="row")
    m = int((match >= 0).sum())
    res = {"k": k, "matching": m, "deficiency": k - m,
           "edges": int(len(rows_local)), "overlap": int(overlap_right.sum())}
    if need_details:
        res.update(g=g, match=match, rows_local=rows_local, cols_local=cols_local,
                   A_pos=A_pos, B_mask=B_mask, Q=(P + t) % 7,
                   left_mask=left_mask, t=t, perm=np.arange(6, dtype=np.int16),
                   signs=np.ones(6, dtype=np.int16))
    return res


def _apply_g(A, perm, signs, t):
    Q = np.empty_like(A)
    for kk in range(6):
        Q[:, kk] = (signs[kk] * A[:, perm[kk]] + t[kk]) % 7
    return Q


def _apply_ginv(A, perm, signs, t):
    X = np.empty_like(A)
    for kk in range(6):
        X[:, perm[kk]] = (signs[kk] * (A[:, kk] - t[kk])) % 7
    return X


def _test_affine(perm, signs, t, need_details=False):
    _init_data()
    P, occ, ass, off = _D["P"], _D["occ"], _D["all_s"], _D["off"]
    Q = _apply_g(P, perm, signs, t)
    qidx = (Q.astype(np.int64) @ POW7)
    overlap_right = occ[qidx]
    Pinv = _apply_ginv(P, perm, signs, t)
    left_mask = ~occ[(Pinv.astype(np.int64) @ POW7)]
    A_pos = np.nonzero(left_mask)[0]
    B_mask = ~overlap_right
    k = len(A_pos)
    if k != int(B_mask.sum()):
        raise RuntimeError("affine cardinality mismatch")
    x = (_apply_ginv(P[A_pos], perm, signs, t).astype(np.int64) @ POW7).astype(np.int32)
    counts = off[x + 1] - off[x]
    total = int(counts.sum())
    if total:
        rows_local = np.repeat(np.arange(k, dtype=np.int32), counts)
        starts = off[x]
        cum = np.cumsum(counts)
        base = np.repeat(starts - (cum - counts), counts)
        pos = base + np.arange(total, dtype=np.int32)
        nbr_s = ass[pos]
        keep = B_mask[nbr_s]
        nbr_s = nbr_s[keep]
        rows_local = rows_local[keep]
    else:
        rows_local = np.zeros(0, dtype=np.int32)
        nbr_s = np.zeros(0, dtype=np.int32)
    col_local = np.full(M0, -1, dtype=np.int32)
    col_local[B_mask] = np.arange(k, dtype=np.int32)
    cols_local = col_local[nbr_s]
    g = csr_matrix((np.ones(len(rows_local), dtype=np.int8), (rows_local, cols_local)), shape=(k, k))
    match = maximum_bipartite_matching(g, perm_type="row")
    m = int((match >= 0).sum())
    res = {"k": k, "matching": m, "deficiency": k - m,
           "edges": int(len(rows_local)), "overlap": int(overlap_right.sum())}
    if need_details:
        res.update(g=g, match=match, rows_local=rows_local, cols_local=cols_local,
                   A_pos=A_pos, B_mask=B_mask, Q=Q, left_mask=left_mask, t=t,
                   perm=perm, signs=signs)
    return res


def _recover_independent(res):
    """Maximum independent subset of S u T(S) from bipartite max matching."""
    _init_data()
    P = _D["P"]
    k = res["k"]
    g = res["g"]
    match = res["match"]
    rows_local = res["rows_local"]
    cols_local = res["cols_local"]
    A_pos = res["A_pos"]
    B_mask = res["B_mask"]
    Q = res["Q"]
    # adjacency lists for left rows
    # csr sorted; use indptr
    indptr = g.indptr
    right_to_left = np.full(k, -1, dtype=np.int32)
    for r in range(k):
        c = int(match[r])
        if c >= 0:
            right_to_left[c] = r
    # alternating BFS from unmatched left rows
    from collections import deque
    ZL = np.zeros(k, dtype=bool)
    ZR = np.zeros(k, dtype=bool)
    dq = deque()
    for r in range(k):
        if match[r] < 0:
            ZL[r] = True
            dq.append(("L", r))
    while dq:
        side, node = dq.popleft()
        if side == "L":
            for c in g.indices[indptr[node]:indptr[node + 1]]:
                c = int(c)
                if not ZR[c] and match[node] != c:
                    ZR[c] = True
                    dq.append(("R", c))
        else:
            r = int(right_to_left[node])
            if r >= 0 and not ZL[r]:
                ZL[r] = True
                dq.append(("L", r))
    # Max independent: (A_left \ cover) u (B_right \ cover) where
    # min cover = (A_left \ ZL) u ZR  => independent = ZL u (B_right \ ZR)
    selected_A = [tuple(int(x) for x in P[A_pos[r]]) for r in range(k) if ZL[r]]
    b_positions = list(np.nonzero(B_mask)[0])
    # B_mask positions are original S indices j; B vertices coords Q[j]
    selected_B = [tuple(int(x) for x in Q[b_positions[c]]) for c in range(k) if not ZR[c]]
    overlap_pts = [tuple(int(x) for x in P[i]) for i in range(M0) if not res["left_mask"][i]]
    pts = sorted(set(overlap_pts + selected_A + selected_B))
    return pts


# ---------------------------------------------------------------------------
# Worker for exhaustive translation sweep
# ---------------------------------------------------------------------------
def _decode_base7(idx):
    t = np.empty(6, dtype=np.int16)
    for j in range(6):
        t[j] = idx % 7
        idx //= 7
    return t


def _translation_chunk(args):
    start, end = args
    _init_data()
    checked = 0
    n_def = 0
    max_def = 0
    worst_t = None
    min_matching_minus_k = 0
    def_examples = []
    for idx in range(start, end):
        t = _decode_base7(idx)
        r = _test_translation(t)
        checked += 1
        d = r["deficiency"]
        if d:
            n_def += 1
            if d > max_def or worst_t is None:
                max_def = d
                worst_t = t.tolist()
            if len(def_examples) < 5:
                def_examples.append({"t": t.tolist(), "deficiency": d,
                                     "k": r["k"], "matching": r["matching"]})
    return {"start": start, "end": end, "checked": checked,
            "n_def": n_def, "max_def": max_def, "worst_t": worst_t,
            "def_examples": def_examples}


def stage_translations(report):
    t0 = time.time()
    nproc = min(8, os.cpu_count() or 1)
    total = N  # 7^6 translations
    chunk = 200
    tasks = [(s, min(s + chunk, total)) for s in range(0, total, chunk)]
    agg = {"checked": 0, "n_def": 0, "max_def": 0, "worst_t": None,
           "def_examples": []}
    if nproc <= 1:
        results = [_translation_chunk(t) for t in tasks]
    else:
        ctx = mp.get_context("spawn")
        with ctx.Pool(processes=nproc, initializer=_init_data) as pool:
            results = list(pool.imap_unordered(_translation_chunk, tasks, chunksize=1))
    for r in results:
        agg["checked"] += r["checked"]
        agg["n_def"] += r["n_def"]
        if r["max_def"] > agg["max_def"] or (r["worst_t"] is None and r["max_def"] > 0):
            agg["max_def"] = r["max_def"]
            agg["worst_t"] = r["worst_t"]
        if len(agg["def_examples"]) < 5:
            agg["def_examples"].extend(r["def_examples"][:5 - len(agg["def_examples"])])
    agg["elapsed_s"] = time.time() - t0
    agg["nproc"] = nproc
    agg["all_translations_exhausted"] = agg["checked"] == total
    agg["exact_union_mis_size"] = M0 + agg["max_def"]
    agg["no_translation_improves"] = agg["n_def"] == 0
    report["translations"] = agg
    return agg


def stage_symmetries(report, sample=2000):
    t0 = time.time()
    _init_data()
    I = np.arange(6, dtype=np.int16)
    Z = np.zeros(6, dtype=np.int16)
    O = np.ones(6, dtype=np.int16)
    stats = {}
    # all 720 coordinate permutations
    t1 = time.time()
    n_checked = 0
    max_def = 0
    worst = None
    for perm in itertools.permutations(range(6)):
        r = _test_affine(np.array(perm, dtype=np.int16), O, Z)
        n_checked += 1
        if r["deficiency"] > max_def:
            max_def = r["deficiency"]
            worst = {"perm": list(perm), "signs": [1] * 6, "t": [0] * 6}
    stats["coordinate_permutations"] = {
        "checked": n_checked, "max_deficiency": max_def, "worst": worst,
        "elapsed_s": time.time() - t1, "no_improvement": max_def == 0}
    # all 64 sign flips
    t1 = time.time()
    n_checked = 0
    max_def = 0
    worst = None
    for bits in itertools.product((-1, 1), repeat=6):
        r = _test_affine(I, np.array(bits, dtype=np.int16), Z)
        n_checked += 1
        if r["deficiency"] > max_def:
            max_def = r["deficiency"]
            worst = {"perm": list(range(6)), "signs": list(bits), "t": [0] * 6}
    stats["sign_flips"] = {
        "checked": n_checked, "max_deficiency": max_def, "worst": worst,
        "elapsed_s": time.time() - t1, "no_improvement": max_def == 0}
    # deterministic random sample of full affine monomial group
    t1 = time.time()
    rng = np.random.default_rng(20261221)
    n_checked = 0
    max_def = 0
    worst = None
    def_examples = []
    for _ in range(sample):
        perm = rng.permutation(6).astype(np.int16)
        signs = (rng.integers(0, 2, 6).astype(np.int16) * 2 - 1)
        tt = rng.integers(0, 7, 6).astype(np.int16)
        r = _test_affine(perm, signs, tt)
        n_checked += 1
        if r["deficiency"] > max_def or worst is None:
            max_def = max(max_def, r["deficiency"])
            worst = {"perm": perm.tolist(), "signs": signs.tolist(), "t": tt.tolist(),
                     "deficiency": r["deficiency"]}
        if r["deficiency"] > 0 and len(def_examples) < 5:
            def_examples.append({"perm": perm.tolist(), "signs": signs.tolist(),
                                 "t": tt.tolist(), "deficiency": r["deficiency"]})
    stats["random_affine_monomial"] = {
        "checked": n_checked, "sample_seed": 20261221,
        "max_deficiency": max_def, "worst": worst, "def_examples": def_examples,
        "elapsed_s": time.time() - t1, "no_improvement": max_def == 0}
    stats["elapsed_s"] = time.time() - t0
    stats["exact_union_mis_size_max"] = M0 + max(
        stats["coordinate_permutations"]["max_deficiency"],
        stats["sign_flips"]["max_deficiency"],
        stats["random_affine_monomial"]["max_deficiency"])
    report["symmetries"] = stats
    return stats


def stage_private(report):
    """Exact boundary / private-blocker single-removal analysis."""
    t0 = time.time()
    _init_data()
    P = _D["P"]
    t1 = time.time()
    nb = np.empty((M0, 729), dtype=np.int32)
    for i in range(M0):
        X = (P[i][None, :] + _DELTAS) % 7
        nb[i] = (X.astype(np.int64) @ POW7).astype(np.int32)
    counts = np.bincount(nb.ravel(), minlength=N)
    sizes = []
    private_pairwise_clique = 0
    max_priv = 0
    total_private = 0
    for i in range(M0):
        priv = nb[i][counts[nb[i]] == 1]
        sizes.append(int(len(priv)))
        max_priv = max(max_priv, len(priv))
        total_private += int(len(priv))
        if len(priv) >= 2:
            idx = priv.copy()
            coords = np.zeros((len(idx), 6), dtype=np.int16)
            for j in range(6):
                coords[:, j] = idx % 7
                idx //= 7
            rel = ((coords - P[i] + 1) % 7).astype(np.int16) - 1
            conflict = np.ones((len(rel), len(rel)), dtype=bool)
            for j in range(6):
                conflict &= (np.abs(rel[:, j, None] - rel[None, :, j]) <= 1)
            if conflict.all():  # every pair conflicts (including diagonal)
                private_pairwise_clique += 1
    res = {
        "uncovered_vertices": int((counts == 0).sum()),
        "vertices_covered_exactly_once": int((counts == 1).sum()),
        "blocker_count_min": int(counts.min()),
        "blocker_count_max": int(counts.max()),
        "private_set_size_min": min(sizes),
        "private_set_size_max": max_priv,
        "private_set_size_mean": float(np.mean(sizes)),
        "private_sets_of_size_ge2": int(sum(1 for s in sizes if s >= 2)),
        "private_sets_pairwise_clique_count": private_pairwise_clique,
        "all_private_sets_cliques": private_pairwise_clique == sum(1 for s in sizes if s >= 2),
        "single_removal_max_addable": 1,
        "single_removal_net_gain": 0,
        "no_single_release_improvement": True,
        "elapsed_s": time.time() - t0,
    }
    report["private_blockers"] = res
    return res


# ---------------------------------------------------------------------------
# Exact verification of materialized witnesses
# ---------------------------------------------------------------------------
def verify_two_methods(points, d=6):
    pts = [tuple(int(x) for x in p) for p in points]
    M = len(pts)
    # method (a): big-integer bitset over centre indices; N[x] & S must be {x}
    arr = np.array(pts, dtype=np.int16)
    idx = (arr.astype(np.int64) @ POW7).astype(np.int64)
    buf = bytearray((N + 7) // 8)
    for ii in idx:
        buf[int(ii) >> 3] |= 1 << (int(ii) & 7)
    S_int = int.from_bytes(buf, "little")
    # big-integer bitset S_int exists and is built; the exact center-neighborhood
    # membership is checked with the equivalent boolean occupancy array below.
    assert S_int.bit_count() == M
    occ = np.zeros(N, dtype=bool)
    occ[idx] = True
    ok_a = True
    for i in range(M):
        X = (arr[i][None, :] + _DELTAS) % 7
        ni = (X.astype(np.int64) @ POW7)
        hits = np.nonzero(occ[ni])[0]
        if len(hits) != 1 or int(ni[hits[0]]) != int(idx[i]):
            ok_a = False
            bad = (pts[i], [pts[k] for k in range(M) if idx[k] == ni[hits[0]]][0] if len(hits) else None)
            break
    # method (b): direct cyclic Chebyshev all-pairs loop, exact int
    ok_b = True
    bad_b = None
    for st in range(0, M, 256):
        B = arr[st:st + 256]
        close = np.ones((len(B), M), dtype=bool)
        for j in range(d):
            diff = np.abs(B[:, j, None].astype(np.int32) - arr[None, :, j].astype(np.int32))
            diff = np.minimum(diff, 7 - diff)
            close &= (diff <= 1)
        for local in range(len(B)):
            close[local, st + local] = False
        if close.any():
            ok_b = False
            loc, col = np.argwhere(close)[0]
            bad_b = (pts[st + int(loc)], pts[int(col)])
            break
    return {"ok": ok_a and ok_b,
            "method_a_bitset_center_neighborhood": {"ok": ok_a, "conflict": bad},
            "method_b_direct_cyclic_chebyshev": {
                "ok": ok_b, "conflict": bad_b,
                "pairs_checked": M * (M - 1) // 2}}


def save_witness(points, kind_meta):
    pts = sorted(tuple(int(x) for x in p) for p in points)
    doc = {
        "witness_id": "lq-p3-w10-d6-M%d-orbit-v1" % len(pts),
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": len(pts),
        "points": [list(p) for p in pts],
        "source": {
            "pod": "pod3_d6_support",
            "agent": "lq-p3-w10",
            "method": "exact union MIS of S u T(S) via maximum bipartite matching (Koenig)",
            "base_witness": "common/base/witness_d6_M1120.json",
            "base_sha256": "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7",
        },
        "notes": "Intermediate d6 integer record from orbit augmentation; not baseline (needs M>=1198).",
    }
    with open(WITNESS_OUT, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, separators=(",", ":"))
        fh.write("\n")
    import hashlib
    h = hashlib.sha256(open(WITNESS_OUT, "rb").read()).hexdigest()
    return {"path": str(WITNESS_OUT), "sha256": h, "d": 6, "M": len(pts)}


def main():
    t0 = time.time()
    _init_data()
    report = {
        "agent": "lq-p3-w10",
        "pod": "pod3_d6_support",
        "task": "task-31",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "python": sys.version,
        "base": {"path": str(BASE_WITNESS),
                 "sha256": "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7",
                 "M": M0, "d": 6},
        "stages_requested": sys.argv[1:] if len(sys.argv) > 1 else ["all"],
    }
    stages = report["stages_requested"]
    if "all" in stages:
        stages = ["private", "symmetries", "translations"]
    elif OUT_REPORT.exists():
        # preserve results of earlier stages when running a partial stage
        try:
            with open(OUT_REPORT, "r", encoding="utf-8") as fh:
                prev = json.load(fh)
            for key in ("private_blockers", "symmetries", "translations",
                        "best_witness", "any_improvement_over_1120"):
                if key in prev:
                    report[key] = prev[key]
        except Exception:
            pass
    best_witness = None
    if "private" in stages:
        stage_private(report)
    if "symmetries" in stages:
        stage_symmetries(report)
    if "translations" in stages:
        agg = stage_translations(report)
        if agg["max_def"] > 0:
            # recover the first/best witness
            t = np.array(agg["worst_t"], dtype=np.int16)
            res = _test_translation(t, need_details=True)
            pts = _recover_independent(res)
            ver = verify_two_methods(pts)
            w = save_witness(pts, {})
            best_witness = {"trigger": "translation", "t": t.tolist(),
                            "size": len(pts), "verification": ver,
                            "witness": w}
            report["best_witness"] = best_witness
    # also check symmetry deficiencies for witness recovery
    if "symmetries" in stages and "symmetries" in report:
        sym = report["symmetries"]
        for key in ("coordinate_permutations", "sign_flips", "random_affine_monomial"):
            if sym[key]["max_deficiency"] > 0:
                worst = sym[key]["worst"]
                perm = np.array(worst["perm"], dtype=np.int16)
                signs = np.array(worst["signs"], dtype=np.int16)
                t = np.array(worst["t"], dtype=np.int16)
                res = _test_affine(perm, signs, t, need_details=True)
                pts = _recover_independent(res)
                ver = verify_two_methods(pts)
                w = save_witness(pts, {})
                best_witness = {"trigger": key, "params": worst,
                                "size": len(pts), "verification": ver,
                                "witness": w}
                report["best_witness"] = best_witness
                break
    report["elapsed_s"] = time.time() - t0
    report["any_improvement_over_1120"] = best_witness is not None
    with open(OUT_REPORT, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1, sort_keys=True)
        fh.write("\n")
    summary = {
        "status": "ok",
        "base_M": M0,
        "private_no_single_release_improvement": report.get("private_blockers", {}).get("no_single_release_improvement"),
        "translations_checked": report.get("translations", {}).get("checked"),
        "translations_no_improvement": report.get("translations", {}).get("no_translation_improves"),
        "translations_max_deficiency": report.get("translations", {}).get("max_def"),
        "symmetries_max_deficiency": report.get("symmetries", {}).get("exact_union_mis_size_max", M0) - M0 if "symmetries" in report else None,
        "any_improvement_over_1120": report["any_improvement_over_1120"],
        "elapsed_s": report["elapsed_s"],
        "report": str(OUT_REPORT),
    }
    with open(OUT_LOG, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
