r"""
Move 144 Track 2 — Q2 d = 6 Non-Translation Point-Group Quotients &
1D/2D Abelian Beatty-MIS Search Beyond 1,120.

Strict constraints:
  - Single-threaded local macOS only (HiGHS threads=1, single-threaded C99)
  - PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - C99 binary compiled transiently into repo/scratch/ and deleted before commit.
  - Verifies 0 pairwise conflicts independently on every reported witness.
  - Saves a witness JSON ONLY if best_M > 1,120.
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import time
from itertools import product
from pathlib import Path

import highspy
import numpy as np
from scipy.sparse import coo_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMP_DIR = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP_DIR / "data" / "track2_results.json"
C_SRC = Path(__file__).resolve().parent / "d6_beatty_and_orbit_search.c"
C_BIN = REPO_ROOT / "scratch" / "d6_beatty_orbit"

# Import Move 142 Gap Anatomy analyzer (read-only)
M142_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move142-gap-anatomy-fourier-realspace-g27-and-binary-leakage"
    / "checks"
)
if str(M142_DIR) not in sys.path:
    sys.path.insert(0, str(M142_DIR))
import check_track1_c7_gap_spectral_and_realspace_anatomy as m142_t1  # noqa: E402

OCEAN_RATE = 3.258858884021
OCEAN_POW6 = OCEAN_RATE ** 6


def ensure_c_binary() -> None:
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "clang",
        "-O3",
        "-std=c99",
        "-Wall",
        "-Wextra",
        "-Werror",
        str(C_SRC),
        "-lm",
        "-o",
        str(C_BIN),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")


def run_c(args: list[str], timeout: float = 120.0) -> dict:
    res = subprocess.run(
        [str(C_BIN)] + args,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=True,
    )
    return json.loads(res.stdout.strip())


def is_adj_c7d(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
    if a == b:
        return False
    for x, y in zip(a, b):
        if (x - y) % 7 not in (0, 1, 6):
            return False
    return True


def verify_independent_set(pts: list[tuple[int, ...]], d: int) -> None:
    assert len(set(pts)) == len(pts), "Duplicate vertices!"
    arr = np.array(pts, dtype=np.int16)
    assert arr.shape[1] == d
    assert np.all((arr >= 0) & (arr < 7))
    # Pairwise verification (for M <= 1500, M x M boolean is tiny in chunks)
    m = len(pts)
    for i in range(0, m, 200):
        ei = min(m, i + 200)
        diffs = (arr[i:ei, None, :] - arr[None, :, :]) % 7
        adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
        for r in range(ei - i):
            adj[r, i + r] = False
        assert not np.any(adj), f"Conflict detected in witness at block {i}!"


def idx_to_coords(idx: int, d: int) -> tuple[int, ...]:
    out = [0] * d
    for k in range(d - 1, -1, -1):
        out[k] = idx % 7
        idx //= 7
    return tuple(out)


def coords_to_idx(c: tuple[int, ...]) -> int:
    r = 0
    for v in c:
        r = r * 7 + v
    return r


def generate_group(gens: list, d: int) -> list:
    r"""Close a finite subgroup of Aut(C_7^{\boxtimes d}) given as callables on tuples.

    Represent each element as a canonical tuple (perm, signs, shift):
      x -> tuple((signs[i] * x[perm[i]] + shift[i]) % 7 for i in range(d)).
    """
    ident = (tuple(range(d)), tuple([1] * d), tuple([0] * d))

    def compose(g2, g1):
        p2, s2, t2 = g2
        p1, s1, t1 = g1
        p = tuple(p1[p2[i]] for i in range(d))
        s = tuple(s2[i] * s1[p2[i]] for i in range(d))
        t = tuple((s2[i] * t1[p2[i]] + t2[i]) % 7 for i in range(d))
        return (p, s, t)

    group = {ident}
    queue = [ident]
    while queue:
        cur = queue.pop()
        for g in gens:
            nxt = compose(g, cur)
            if nxt not in group:
                group.add(nxt)
                queue.append(nxt)
                if len(group) > 256:
                    raise RuntimeError("Group unexpectedly large > 256")
    return sorted(group)


def build_orbit_quotient(d: int, gens: list) -> tuple[list[list[int]], list[int], list[list[int]], int]:
    r"""Build exact active independent orbits and orbit conflict graph on C_7^{\boxtimes d}."""
    grp = generate_group(gens, d)
    n_verts = 7 ** d
    coords = np.empty((n_verts, d), dtype=np.int8)
    tmp = np.arange(n_verts, dtype=np.int32)
    for k in range(d - 1, -1, -1):
        coords[:, k] = tmp % 7
        tmp //= 7
    p7 = (7 ** np.arange(d - 1, -1, -1, dtype=np.int32))

    # Precompute permutation/sign/shift action on flat vertex indices
    act = []
    for p, s, t in grp:
        arr = np.zeros(n_verts, dtype=np.int32)
        for i in range(d):
            col = (s[i] * coords[:, p[i]] + t[i]) % 7
            arr += col.astype(np.int32) * p7[i]
        act.append(arr)
    act_mat = np.stack(act, axis=1)  # (N, |G|)

    # Assign raw orbit IDs = minimum index in orbit
    raw_oid = act_mat.min(axis=1)
    # Unique orbit roots
    roots, inv = np.unique(raw_oid, return_inverse=True)

    # Check internal conflict inside each orbit fast using representative vertex 0 vs others
    # (Since G <= Aut(C_7^d), orbit has internal conflict iff representative is adj to some other orbit member!)
    rep_nbrs = act_mat[roots]  # (n_raw, |G|)
    rep_c = coords[roots]      # (n_raw, d)
    orb_c = coords[rep_nbrs]   # (n_raw, |G|, d)
    diffs = (orb_c - rep_c[:, None, :]) % 7
    is_closed = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
    is_same = rep_nbrs == roots[:, None]
    internal_bad = np.any(is_closed & (~is_same), axis=1)

    active_mask = ~internal_bad
    active_raw_ids = np.flatnonzero(active_mask)
    raw_to_act = np.full(len(roots), -1, dtype=np.int32)
    raw_to_act[active_raw_ids] = np.arange(len(active_raw_ids), dtype=np.int32)

    v_to_orb = raw_to_act[inv]
    n_orb = len(active_raw_ids)
    weights = np.bincount(v_to_orb[v_to_orb >= 0], minlength=n_orb).astype(np.int32).tolist()

    # Build orbit lists for active orbits (to lift back to full graph)
    orbits: list[list[int]] = [[] for _ in range(n_orb)]
    for v in range(n_verts):
        oid = int(v_to_orb[v])
        if oid >= 0:
            orbits[oid].append(v)

    # Build exact orbit conflict adjacency: for each active orbit representative u,
    # check its 3^d - 1 neighbors in C_7^d and map via v_to_orb!
    offsets = np.array(list(product((-1, 0, 1), repeat=d)), dtype=np.int8)
    offsets = offsets[np.any(offsets != 0, axis=1)]
    adj_orbs: list[list[int]] = []
    for oid in range(n_orb):
        u = int(roots[active_raw_ids[oid]])
        nb_c = (coords[u][None, :] + offsets) % 7
        nb_flat = nb_c.astype(np.int32) @ p7
        nb_oids = np.unique(v_to_orb[nb_flat])
        nb_oids = nb_oids[(nb_oids >= 0) & (nb_oids != oid)]
        adj_orbs.append(nb_oids.tolist())

    return orbits, weights, adj_orbs, len(grp)


def solve_orbit_highs_clique_exact(
    d: int,
    orbits: list[list[int]],
    weights: list[int],
    time_limit: float = 5.0,
) -> tuple[int, str, list[int]]:
    r"""Exact 2^d-clique weighted-MIS MILP on orbit quotient via HiGHS (threads=1)."""
    n_orb = len(weights)
    n_verts = 7 ** d
    coords = np.empty((n_verts, d), dtype=np.int8)
    tmp = np.arange(n_verts, dtype=np.int32)
    for k in range(d - 1, -1, -1):
        coords[:, k] = tmp % 7
        tmp //= 7
    p7 = (7 ** np.arange(d - 1, -1, -1, dtype=np.int32))
    v_to_orb = np.full(n_verts, -1, dtype=np.int32)
    for oid, members in enumerate(orbits):
        for v in members:
            v_to_orb[v] = oid

    offsets = np.array(list(product((0, 1), repeat=d)), dtype=np.int8)
    rows, cols, vals = [], [], []
    seen_rows = set()
    r_idx = 0
    for v in range(n_verts):
        clq_c = (coords[v][None, :] + offsets) % 7
        clq_flat = clq_c.astype(np.int32) @ p7
        oids = v_to_orb[clq_flat]
        oids = oids[oids >= 0]
        if len(oids) <= 1:
            continue
        uniq, cnts = np.unique(oids, return_counts=True)
        if len(uniq) <= 1:
            continue
        sig = tuple((int(u), int(c)) for u, c in zip(uniq, cnts))
        if sig in seen_rows:
            continue
        seen_rows.add(sig)
        for u, c in sig:
            rows.append(r_idx)
            cols.append(u)
            vals.append(float(c))
        r_idx += 1

    A = coo_matrix((vals, (rows, cols)), shape=(r_idx, n_orb)).tocsr()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", float(time_limit))
    inf = highspy.kHighsInf
    h.addVars(n_orb, np.zeros(n_orb), np.ones(n_orb))
    h.changeColsIntegrality(n_orb, np.arange(n_orb, dtype=np.int32), np.ones(n_orb, dtype=np.int32))
    h.changeColsCost(n_orb, np.arange(n_orb, dtype=np.int32), -np.array(weights, dtype=np.float64))
    h.addRows(
        r_idx,
        np.full(r_idx, -inf),
        np.ones(r_idx),
        A.nnz,
        A.indptr[:-1].astype(np.int32),
        A.indices.astype(np.int32),
        A.data.astype(np.float64),
    )
    h.run()
    status = str(h.getModelStatus()).replace("HighsModelStatus.", "")
    sol = h.getSolution()
    if sol.col_value is None or len(sol.col_value) != n_orb:
        return 0, status, []
    chosen = [i for i, val in enumerate(sol.col_value) if val > 0.5]
    total_w = sum(weights[i] for i in chosen)
    return total_w, status, chosen


def solve_orbit_bls_c(orbits: list[list[int]], weights: list[int], adj_orbs: list[list[int]], time_limit: float, seed: int) -> tuple[int, list[int]]:
    tmp = REPO_ROOT / "scratch" / f"orbits_{seed}.txt"
    with tmp.open("w") as f:
        f.write(f"{len(weights)}\n")
        for w, nb in zip(weights, adj_orbs):
            f.write(f"{w} {len(nb)}\n")
        for nb in adj_orbs:
            if nb:
                f.write(" ".join(map(str, nb)) + "\n")
    try:
        res = run_c(["orbit_bls", str(tmp), f"{time_limit:.2f}", str(seed)], timeout=time_limit + 30.0)
    finally:
        if tmp.exists():
            tmp.unlink()
    return int(res["best_w"]), [int(x) for x in res["chosen"]]


def lift_and_refill(orbits: list[list[int]], chosen_orbs: list[int], d: int) -> list[tuple[int, ...]]:
    verts = []
    for oid in chosen_orbs:
        verts.extend(orbits[oid])
    n_verts = 7 ** d
    blocked = np.zeros(n_verts, dtype=bool)
    in_s = np.zeros(n_verts, dtype=bool)
    offsets = np.array(list(product((-1, 0, 1), repeat=d)), dtype=np.int8)
    p7 = (7 ** np.arange(d - 1, -1, -1, dtype=np.int32))
    for v in verts:
        in_s[v] = True
        c = np.array(idx_to_coords(v, d), dtype=np.int8)
        nb = ((c[None, :] + offsets) % 7).astype(np.int32) @ p7
        blocked[nb] = True
    # Greedy refill in full graph
    free_idx = np.flatnonzero(~blocked)
    for v in free_idx:
        if not blocked[v]:
            in_s[v] = True
            verts.append(int(v))
            c = np.array(idx_to_coords(int(v), d), dtype=np.int8)
            nb = ((c[None, :] + offsets) % 7).astype(np.int32) @ p7
            blocked[nb] = True
    pts = [idx_to_coords(v, d) for v in verts]
    verify_independent_set(pts, d)
    return pts


def run_part_2a() -> tuple[dict, dict]:
    print("=== Part 2A: d = 4 Calibration & d = 6 Non-Translation Point-Group Quotients ===")
    # d = 4 subgroups of B_4
    neg4 = ((0, 1, 2, 3), (-1, -1, -1, -1), (0, 0, 0, 0))
    rot4 = ((1, 2, 3, 0), (1, 1, 1, 1), (0, 0, 0, 0))
    negacyc4 = ((1, 2, 3, 0), (1, 1, 1, -1), (0, 0, 0, 0))
    rev4 = ((3, 2, 1, 0), (1, 1, 1, 1), (0, 0, 0, 0))
    srev4 = ((3, 2, 1, 0), (1, -1, 1, -1), (0, 0, 0, 0))

    d4_groups = [
        ("Z2_neg", [neg4]),
        ("C4_rot", [rot4]),
        ("C8_negacyc", [negacyc4]),
        ("D4_rot_rev", [rot4, rev4]),
        ("C4_x_neg", [rot4, neg4]),
        ("D4_x_neg", [rot4, rev4, neg4]),
        ("Negacyc_rev", [negacyc4, srev4]),
    ]
    d4_out = []
    for name, gens in d4_groups:
        orbs, wts, adj_o, gord = build_orbit_quotient(4, gens)
        w, st, chosen = solve_orbit_highs_clique_exact(4, orbs, wts, time_limit=5.0)
        pts = lift_and_refill(orbs, chosen, 4) if chosen else []
        rec = {
            "group": name,
            "order": gord,
            "active_orbits": len(wts),
            "orbit_alpha": w,
            "refilled_alpha": len(pts),
            "ratio_to_108": round(w / 108.0, 4),
            "status": st,
        }
        d4_out.append(rec)
        print(f"  d=4 {name:14s} |G|={gord:2d} orbs={len(wts):4d} alpha={w:3d} (refill={len(pts):3d}, {rec['ratio_to_108']:.3f}x108) [{st}]")

    # d = 6 non-translation subgroups of B_6 (zero translation periods!)
    neg6 = ((0, 1, 2, 3, 4, 5), (-1, -1, -1, -1, -1, -1), (0, 0, 0, 0, 0, 0))
    rot6 = ((1, 2, 3, 4, 5, 0), (1, 1, 1, 1, 1, 1), (0, 0, 0, 0, 0, 0))
    negacyc6 = ((1, 2, 3, 4, 5, 0), (1, 1, 1, 1, 1, -1), (0, 0, 0, 0, 0, 0))
    negacyc6_aff = ((1, 2, 3, 4, 5, 0), (1, 1, 1, 1, 1, -1), (1, 0, 0, 0, 0, 0))
    rev6 = ((5, 4, 3, 2, 1, 0), (1, 1, 1, 1, 1, 1), (0, 0, 0, 0, 0, 0))
    # B3 pair twist: cyclic perm of 3 pairs + alternating sign on pairs + -I
    pair_rot = ((2, 3, 4, 5, 0, 1), (1, 1, 1, 1, 1, 1), (0, 0, 0, 0, 0, 0))
    pair_swap = ((1, 0, 3, 2, 5, 4), (1, -1, 1, -1, 1, -1), (0, 0, 0, 0, 0, 0))
    # Order-48 subgroup: D_6 + pair-flips generated by (1,1,1,-1,-1,-1) and (-1,1,-1,1,-1,1)?
    # Better: rot6 + rev6 + sign flip on even coords (-1,1,-1,1,-1,1) + -I -> order 48!
    alt_flip = ((0, 1, 2, 3, 4, 5), (-1, 1, -1, 1, -1, 1), (0, 0, 0, 0, 0, 0))

    d6_groups = [
        ("C12_negacyc", [negacyc6]),
        ("C12_negacyc_aff", [negacyc6_aff]),
        ("C6_x_neg", [rot6, neg6]),
        ("D6_x_neg", [rot6, rev6, neg6]),
        ("C12_negacyc_rev", [negacyc6, rev6]),
        ("B3_pair_twist", [pair_rot, pair_swap, neg6]),
        ("D6_alt_flip", [rot6, rev6, alt_flip, neg6]),
    ]
    d6_out = []
    best_pts: list[tuple[int, ...]] = []
    best_label = ""
    for gi, (name, gens) in enumerate(d6_groups):
        orbs, wts, adj_o, gord = build_orbit_quotient(6, gens)
        w_bls, ch_bls = solve_orbit_bls_c(orbs, wts, adj_o, time_limit=3.0, seed=1440 + gi)
        pts = lift_and_refill(orbs, ch_bls, 6) if ch_bls else []
        milp_w, milp_st = None, "skipped(>2500)"
        if len(wts) <= 2500:
            mw, mst, ch_m = solve_orbit_highs_clique_exact(6, orbs, wts, time_limit=8.0)
            milp_w, milp_st = mw, mst
            if mw > w_bls and ch_m:
                pts_m = lift_and_refill(orbs, ch_m, 6)
                if len(pts_m) >= len(pts):
                    pts = pts_m
        rec = {
            "group": name,
            "order": gord,
            "active_orbits": len(wts),
            "bls_orbit_alpha": w_bls,
            "milp_orbit_alpha": milp_w,
            "milp_status": milp_st,
            "refilled_alpha": len(pts),
        }
        d6_out.append(rec)
        print(
            f"  d=6 {name:16s} |G|={gord:2d} orbs={len(wts):5d} "
            f"bls={w_bls:4d} milp={str(milp_w):>5s} [{milp_st}] refill={len(pts):4d}"
        )
        if len(pts) > len(best_pts):
            best_pts = pts
            best_label = name

    return {"d4_calibration": d4_out, "d6_quotients": d6_out}, {"label": best_label, "pts": best_pts}


def solve_sparse_mis_highs(pts_uniq: list[tuple[int, ...]], d: int, time_limit: float = 5.0) -> tuple[list[tuple[int, ...]], str]:
    r"""Exact MIS on a sparse induced subgraph of C_7^{\boxtimes d} via HiGHS (threads=1)."""
    n = len(pts_uniq)
    if n == 0:
        return [], "empty"
    arr = np.array(pts_uniq, dtype=np.int16)
    # Build conflict edges in chunks (never allocate giant float64)
    edges = []
    for i in range(0, n, 200):
        ei = min(n, i + 200)
        diffs = (arr[i:ei, None, :] - arr[None, :, :]) % 7
        adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
        rs, cs = np.nonzero(adj)
        for r, c in zip(rs.tolist(), cs.tolist()):
            u = i + r
            if u < c:
                edges.append((u, c))
    if not edges:
        return pts_uniq, "Optimal(0_edges)"

    # Build greedy clique cover constraints (strictly stronger than plain edge constraints!)
    adj_sets = [set() for _ in range(n)]
    for u, v in edges:
        adj_sets[u].add(v)
        adj_sets[v].add(u)
    covered = set()
    cliques = []
    for u, v in edges:
        if (u, v) in covered:
            continue
        clq = [u, v]
        cand = adj_sets[u] & adj_sets[v]
        for w in sorted(cand):
            if all(w in adj_sets[x] for x in clq):
                clq.append(w)
        for a in range(len(clq)):
            for b in range(a + 1, len(clq)):
                x, y = (clq[a], clq[b]) if clq[a] < clq[b] else (clq[b], clq[a])
                covered.add((x, y))
        cliques.append(clq)

    rows, cols, vals = [], [], []
    for ri, clq in enumerate(cliques):
        for v in clq:
            rows.append(ri)
            cols.append(v)
            vals.append(1.0)
    n_rows = len(cliques)
    A = coo_matrix((vals, (rows, cols)), shape=(n_rows, n)).tocsr()

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", float(time_limit))
    inf = highspy.kHighsInf
    h.addVars(n, np.zeros(n), np.ones(n))
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.ones(n, dtype=np.int32))
    h.changeColsCost(n, np.arange(n, dtype=np.int32), -np.ones(n, dtype=np.float64))
    h.addRows(
        n_rows,
        np.full(n_rows, -inf),
        np.ones(n_rows),
        A.nnz,
        A.indptr[:-1].astype(np.int32),
        A.indices.astype(np.int32),
        A.data.astype(np.float64),
    )
    h.run()
    status = str(h.getModelStatus()).replace("HighsModelStatus.", "")
    sol = h.getSolution()
    if sol.col_value is None or len(sol.col_value) != n:
        return [], status
    chosen = [pts_uniq[i] for i, val in enumerate(sol.col_value) if val > 0.5]
    verify_independent_set(chosen, d)
    return chosen, status


def beatty1d_points(d: int, N: int, w: list[int], phi: list[int] | None = None) -> list[tuple[int, ...]]:
    pts = set()
    ph = phi if phi is not None else [0] * d
    for t in range(N):
        pts.add(tuple((7 * ((t * w[j] + ph[j]) % N)) // N for j in range(d)))
    return sorted(pts)


def beatty2d_points(d: int, N1: int, N2: int, a: list[int], b: list[int], phi: list[float]) -> list[tuple[int, ...]]:
    pts = set()
    for t1 in range(N1):
        for t2 in range(N2):
            tup = []
            for j in range(d):
                r = ((t1 * a[j]) % N1) / N1 + ((t2 * b[j]) % N2) / N2 + phi[j]
                r -= math.floor(r)
                dig = min(6, max(0, int(7.0 * r)))
                tup.append(dig)
            pts.add(tuple(tup))
    return sorted(pts)


def refill_full(pts: list[tuple[int, ...]], d: int) -> list[tuple[int, ...]]:
    n_verts = 7 ** d
    blocked = np.zeros(n_verts, dtype=bool)
    offsets = np.array(list(product((-1, 0, 1), repeat=d)), dtype=np.int8)
    p7 = (7 ** np.arange(d - 1, -1, -1, dtype=np.int32))
    verts = []
    for p in pts:
        v = coords_to_idx(p)
        verts.append(v)
        c = np.array(p, dtype=np.int8)
        nb = ((c[None, :] + offsets) % 7).astype(np.int32) @ p7
        blocked[nb] = True
    free_idx = np.flatnonzero(~blocked)
    for v in free_idx:
        if not blocked[v]:
            verts.append(int(v))
            c = np.array(idx_to_coords(int(v), d), dtype=np.int8)
            nb = ((c[None, :] + offsets) % 7).astype(np.int32) @ p7
            blocked[nb] = True
    out = [idx_to_coords(v, d) for v in verts]
    verify_independent_set(out, d)
    return out


def run_part_2b() -> tuple[dict, dict, dict]:
    print("\n=== Part 2B: 1D & 2D Abelian Beatty-MIS (d = 3,4,5 Calibration -> d = 6 Sweep) ===")
    # 1. Calibrations
    cal3 = run_c(["beatty1d_geom", "3", "33", "40", "5"])
    best3 = cal3["top"][0]
    mis3, st3 = solve_sparse_mis_highs(beatty1d_points(3, best3["N"], best3["w"]), 3, 2.0)
    ref3 = refill_full(mis3, 3)

    pts4_cal = beatty1d_points(4, 108, [1, 3, 10, 30])
    m4_cal, s4_cal = solve_sparse_mis_highs(pts4_cal, 4, 3.0)
    r4_cal = refill_full(m4_cal, 4)
    assert len(r4_cal) >= 100
    cal4 = run_c(["beatty1d_geom", "4", "108", "130", "5"])

    # Also verify Polak-Schrijver d=5 N=382 w=[1,7,49,343,109] (Move 131 zero-shift baseline = 355)
    pts5_ps = beatty1d_points(5, 382, [1, 7, 49, 343, 109])
    m5_ps, s5_ps = solve_sparse_mis_highs(pts5_ps, 5, 3.0)
    r5_ps = refill_full(m5_ps, 5)
    assert len(m5_ps) == 355, f"Expected Move 131 baseline 355, got {len(m5_ps)}"

    cal5_sa = [run_c(["beatty1d_sa", "5", str(N), "15000", str(500 + N)]) for N in (367, 376, 382, 390, 405)]
    best5_alpha = len(r5_ps)
    best5_info = {"kind": "ps382_zero", "N": 382, "uniq": len(pts5_ps), "mis": len(m5_ps), "refill": len(r5_ps), "status": s5_ps}
    for c in cal5_sa:
        pts5 = beatty1d_points(5, c["N"], c["w"], c["phi"])
        m5, s5 = solve_sparse_mis_highs(pts5, 5, 3.0)
        r5 = refill_full(m5, 5)
        if len(r5) > best5_alpha:
            best5_alpha = len(r5)
            best5_info = {"kind": "sa", "N": c["N"], "uniq": c["uniq"], "edges": c["edges"], "mis": len(m5), "refill": len(r5), "status": s5}
    print(f"  Calib d=3: geom N={best3['N']} q={best3['q']} -> mis={len(mis3)} refill={len(ref3)} [{st3}]")
    print(f"  Calib d=4: (108, [1,3,10,30]) uniq={len(pts4_cal)} mis={len(m4_cal)} refill={len(r4_cal)} [{s4_cal}]; geom top N={cal4['top'][0]['N']} edges={cal4['top'][0]['edges']}")
    print(f"  Calib d=5: PS382 zero-shift={len(m5_ps)} (refill={len(r5_ps)}); best overall={best5_info}")

    # 2. Live d = 6 1D Geometric Scan (N in [1150, 1550])
    t0 = time.time()
    geom6 = run_c(["beatty1d_geom", "6", "1150", "1550", "40"], timeout=90.0)
    print(f"  d=6 1D geom scan ({time.time()-t0:.2f}s): screened={geom6['screened']}, exact={geom6['exact_checked']}")
    if geom6["top"]:
        print(f"    top1: N={geom6['top'][0]['N']} q={geom6['top'][0]['q']} uniq={geom6['top'][0]['uniq']} edges={geom6['top'][0]['edges']}")

    # 3. Live d = 6 1D General Non-Geometric + Phase-Shifted Beatty SA
    sa_moduli = [1220, 1250, 1280, 1310, 1340, 1370, 1400, 1440, 1480, 1520]
    sa1d_cands = []
    for N in sa_moduli:
        rec = run_c(["beatty1d_sa", "6", str(N), "8000", str(14400 + N)], timeout=30.0)
        sa1d_cands.append(rec)
    print(f"  d=6 1D SA best edges/uniq: " + str(min(sa1d_cands, key=lambda x: -x["score"])))

    # 4. Live d = 6 2D Non-Cyclic Abelian Beatty SA
    pairs_2d = [
        (10, 131), (11, 121), (12, 113), (13, 103), (15, 89), (17, 79),
        (23, 59), (29, 47), (31, 43), (33, 41), (35, 37), (36, 37),
    ]
    sa2d_cands = []
    for i, (n1, n2) in enumerate(pairs_2d):
        rec = run_c(["beatty2d_sa", "6", str(n1), str(n2), "4000", str(24400 + i)], timeout=30.0)
        sa2d_cands.append(rec)
    print(f"  d=6 2D SA best: " + str(min(sa2d_cands, key=lambda x: -x["score"])))

    # 5. Exact HiGHS MIS (threads=1) on top 10 distinct 1D (geom + SA) and top 10 2D
    seen_1d = set()
    geom_dedup = []
    for g in geom6["top"]:
        key = (g["N"], g["uniq"], g["edges"])
        if key not in seen_1d:
            seen_1d.add(key)
            geom_dedup.append({"kind": "geom", **g, "phi": [0] * 6})
    all_1d = sorted(
        geom_dedup[:6] + [{"kind": "sa1d", **s} for s in sa1d_cands],
        key=lambda x: -x["score"],
    )[:10]
    all_2d = sorted(sa2d_cands, key=lambda x: -x["score"])[:10]

    res_1d = []
    best1d = {"label": "", "pts": []}
    for c in all_1d:
        pts_u = beatty1d_points(6, c["N"], c["w"], c["phi"])
        mis, st = solve_sparse_mis_highs(pts_u, 6, 4.0)
        ref = refill_full(mis, 6) if mis else []
        r = {
            "kind": c["kind"],
            "N": c["N"],
            "uniq": len(pts_u),
            "edges": c["edges"],
            "mis": len(mis),
            "refill": len(ref),
            "status": st,
            "w": c["w"],
        }
        res_1d.append(r)
        print(f"    1D {c['kind']:4s} N={c['N']:4d} uniq={len(pts_u):4d} edges={c['edges']:4d} -> mis={len(mis):4d} refill={len(ref):4d} [{st}]")
        if len(ref) > len(best1d["pts"]):
            best1d = {"label": f"1D_{c['kind']}_N{c['N']}", "pts": ref}

    res_2d = []
    best2d = {"label": "", "pts": []}
    for c in all_2d:
        pts_u = beatty2d_points(6, c["N1"], c["N2"], c["a"], c["b"], c["phi"])
        mis, st = solve_sparse_mis_highs(pts_u, 6, 4.0)
        ref = refill_full(mis, 6) if mis else []
        r = {
            "N1": c["N1"],
            "N2": c["N2"],
            "uniq": len(pts_u),
            "edges": c["edges"],
            "mis": len(mis),
            "refill": len(ref),
            "status": st,
            "a": c["a"],
            "b": c["b"],
        }
        res_2d.append(r)
        print(f"    2D {c['N1']:2d}x{c['N2']:<3d} uniq={len(pts_u):4d} edges={c['edges']:4d} -> mis={len(mis):4d} refill={len(ref):4d} [{st}]")
        if len(ref) > len(best2d["pts"]):
            best2d = {"label": f"2D_{c['N1']}x{c['N2']}", "pts": ref}

    summary = {
        "calibrations": {
            "d3": {"N": best3["N"], "q": best3["q"], "mis": len(mis3), "refill": len(ref3), "status": st3},
            "d4_108_1_3_10_30": {"uniq": len(pts4_cal), "mis": len(m4_cal), "refill": len(r4_cal), "status": s4_cal},
            "d5_ps382_zero": {"uniq": len(pts5_ps), "mis": len(m5_ps), "refill": len(r5_ps), "status": s5_ps},
            "d5_best": best5_info,
        },
        "d6_geom_screened": geom6["screened"],
        "d6_geom_exact_checked": geom6["exact_checked"],
        "d6_1d_mis": res_1d,
        "d6_2d_mis": res_2d,
    }
    return summary, best1d, best2d


def targeted_cavity_milps_d6(pts_in: list[tuple[int, ...]], n_cavities: int = 20, seed: int = 0) -> tuple[list[tuple[int, ...]], int, int]:
    r"""Targeted HiGHS 2^6-clique cavity MILPs on m == 1 fault lines and max_m knots."""
    rng = np.random.default_rng(seed)
    d = 6
    n_verts = 7 ** d
    coords = np.empty((n_verts, d), dtype=np.int8)
    tmp = np.arange(n_verts, dtype=np.int32)
    for k in range(d - 1, -1, -1):
        coords[:, k] = tmp % 7
        tmp //= 7
    p7 = (7 ** np.arange(d - 1, -1, -1, dtype=np.int32))
    box_off = np.array(list(product((-1, 0, 1), repeat=d)), dtype=np.int8)
    box_off = box_off[np.any(box_off != 0, axis=1)]
    clq_off = np.array(list(product((0, 1), repeat=d)), dtype=np.int8)
    del clq_off

    in_set = np.zeros(n_verts, dtype=bool)
    mult = np.zeros(n_verts, dtype=np.int16)
    for p in pts_in:
        v = coords_to_idx(p)
        in_set[v] = True
        nb = ((coords[v][None, :] + box_off) % 7).astype(np.int32) @ p7
        mult[nb] += 1

    imps = 0
    solved = 0
    for ci in range(n_cavities):
        # Alternate m == 1 fault-line clusters and high-multiplicity knots
        if ci % 2 == 0:
            cands = np.flatnonzero((~in_set) & (mult == 1))
        else:
            max_m = int(np.max(mult[~in_set]))
            cands = np.flatnonzero((~in_set) & (mult >= max(8, max_m - 2)))
        if len(cands) == 0:
            cands = np.flatnonzero(in_set)
        center = int(cands[int(rng.integers(0, len(cands)))])
        cc = coords[center]
        # Cavity: radius-2 torus ball of vertices, removing the closest ~18-24 current codewords
        ind_v = np.flatnonzero(in_set)
        diff = np.abs(coords[ind_v].astype(np.int16) - cc.astype(np.int16)[None, :])
        tdist = np.minimum(diff, 7 - diff)
        l1 = tdist.sum(axis=1)
        order = np.argsort(l1 + rng.uniform(0, 0.5, size=len(ind_v)))
        k_rem = min(20, len(ind_v))
        rem_v = ind_v[order[:k_rem]]

        # Temporarily remove rem_v
        in_set[rem_v] = False
        for v in rem_v:
            nb = ((coords[v][None, :] + box_off) % 7).astype(np.int32) @ p7
            mult[nb] -= 1
        free_v = np.flatnonzero((~in_set) & (mult == 0))
        if len(free_v) <= k_rem:
            # Restore immediately
            for v in rem_v:
                in_set[v] = True
                nb = ((coords[v][None, :] + box_off) % 7).astype(np.int32) @ p7
                mult[nb] += 1
            continue

        # Solve exact MIS on free_v via HiGHS with greedy clique cover
        nf = len(free_v)
        # Keep capped to 450 vertices closest to center for fast exact solve
        if nf > 450:
            df = np.abs(coords[free_v].astype(np.int16) - cc.astype(np.int16)[None, :])
            lf = np.minimum(df, 7 - df).sum(axis=1)
            free_v = free_v[np.argsort(lf)[:450]]
            nf = 450
        # Check conflict edges inside free_v
        f_arr = coords[free_v].astype(np.int16)
        edges = []
        adj_sets = [set() for _ in range(nf)]
        for i in range(nf):
            dd = (f_arr[i + 1 :] - f_arr[i][None, :]) % 7
            hit = np.flatnonzero(np.all((dd == 0) | (dd == 1) | (dd == 6), axis=1))
            for h_idx in hit.tolist():
                j = i + 1 + h_idx
                edges.append((i, j))
                adj_sets[i].add(j)
                adj_sets[j].add(i)
        cliques = []
        covered = set()
        for u, v in edges:
            if (u, v) in covered:
                continue
            clq = [u, v]
            cand = adj_sets[u] & adj_sets[v]
            for w in sorted(cand):
                if all(w in adj_sets[x] for x in clq):
                    clq.append(w)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)):
                    x, y = (clq[a], clq[b]) if clq[a] < clq[b] else (clq[b], clq[a])
                    covered.add((x, y))
            cliques.append(clq)
        rows, cols, vals = [], [], []
        for ri, clq in enumerate(cliques):
            for v in clq:
                rows.append(ri); cols.append(v); vals.append(1.0)
        if not cliques:
            sol_v = free_v
            solved += 1
        else:
            A = coo_matrix((vals, (rows, cols)), shape=(len(cliques), nf)).tocsr()
            h = highspy.Highs()
            h.setOptionValue("output_flag", False)
            h.setOptionValue("threads", 1)
            h.setOptionValue("time_limit", 1.5)
            inf = highspy.kHighsInf
            h.addVars(nf, np.zeros(nf), np.ones(nf))
            h.changeColsIntegrality(nf, np.arange(nf, dtype=np.int32), np.ones(nf, dtype=np.int32))
            h.changeColsCost(nf, np.arange(nf, dtype=np.int32), -np.ones(nf, dtype=np.float64))
            h.addRows(len(cliques), np.full(len(cliques), -inf), np.ones(len(cliques)), A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data.astype(np.float64))
            h.run()
            solved += 1
            sol = h.getSolution()
            if sol.col_value is None or len(sol.col_value) != nf:
                sol_v = rem_v
            else:
                sol_v = free_v[np.array(sol.col_value) > 0.5]
        if len(sol_v) > len(rem_v):
            for v in sol_v:
                in_set[v] = True
                nb = ((coords[v][None, :] + box_off) % 7).astype(np.int32) @ p7
                mult[nb] += 1
            imps += len(sol_v) - len(rem_v)
        else:
            for v in rem_v:
                in_set[v] = True
                nb = ((coords[v][None, :] + box_off) % 7).astype(np.int32) @ p7
                mult[nb] += 1

    out_pts = [idx_to_coords(int(v), d) for v in np.flatnonzero(in_set)]
    verify_independent_set(out_pts, d)
    return out_pts, solved, imps


def gap_anatomy_summary(name: str, pts: list[tuple[int, ...]]) -> dict:
    res = m142_t1.analyze_cycle_witness(name, 7, 6, pts)
    arr = np.array(pts, dtype=np.int16)
    spans = []
    for ax in range(6):
        cnts = [int(np.sum(arr[:, ax] == i)) for i in range(7)]
        spans.append(max(cnts) - min(cnts))
    return {
        "name": name,
        "M": res["M"],
        "rate": round(res["rate"], 6),
        "V_6": round(res["V_d"], 6),
        "within_Ic": round(res["realspace"]["within_Ic"], 6),
        "R2_mult": round(res["realspace"]["R2_mult_Ic"], 5),
        "E_I": round(res["realspace"]["E_I"], 5),
        "wt_over_d": round(res["spectral"]["mean_wt_over_d"], 5),
        "ax_spans": spans,
        "max_span": max(spans),
    }


def run_part_2c(best_pg: dict, best_1d: dict, best_2d: dict) -> dict:
    print("\n=== Part 2C: Collective Unfrozen C99 BLS + Targeted Cavity-MILP & Gap Anatomy ===")
    seeds = [best_pg, best_1d, best_2d]
    results = []
    overall_best = {"label": "", "pts": []}

    for si, entry in enumerate(seeds):
        pts = entry["pts"]
        label = entry["label"]
        if not pts:
            continue
        init_m = len(pts)
        # Write init for C99 BLS
        f_in = REPO_ROOT / "scratch" / f"bls_in_{si}.txt"
        f_out = REPO_ROOT / "scratch" / f"bls_out_{si}.txt"
        with f_in.open("w") as f:
            f.write(f"{len(pts)}\n")
            for p in pts:
                f.write(f"{coords_to_idx(p)}\n")
        try:
            bls_t = 20.0 if si == 0 else 12.0
            bls_res = run_c(["full_bls", str(f_in), str(f_out), f"{bls_t:.1f}", str(34400 + si)], timeout=60.0)
            with f_out.open("r") as f:
                lines = [int(line.strip()) for line in f if line.strip()]
            pts_bls = [idx_to_coords(v, 6) for v in lines[1:]]
        finally:
            for p in (f_in, f_out):
                if p.exists():
                    p.unlink()
        verify_independent_set(pts_bls, 6)

        pts_pol, n_cav, n_imp = targeted_cavity_milps_d6(pts_bls, n_cavities=25, seed=44400 + si)
        anat_init = gap_anatomy_summary(f"{label}_init", pts)
        anat_pol = gap_anatomy_summary(f"{label}_pol", pts_pol)
        rec = {
            "label": label,
            "init_M": init_m,
            "bls_M": len(pts_bls),
            "bls_steps": bls_res["steps"],
            "cavity_solved": n_cav,
            "cavity_gain": n_imp,
            "final_M": len(pts_pol),
            "anatomy_init": anat_init,
            "anatomy_final": anat_pol,
        }
        results.append(rec)
        print(
            f"  {label:18s}: {init_m:4d} -> BLS {len(pts_bls):4d} ({bls_res['steps']} steps) "
            f"-> CavMILP {len(pts_pol):4d} (+{n_imp}) | V6={anat_pol['V_6']:.5f}, R2m={anat_pol['R2_mult']:.4f}, "
            f"wt/d={anat_pol['wt_over_d']:.4f}, max_span={anat_pol['max_span']}"
        )
        if len(pts_pol) > len(overall_best["pts"]):
            overall_best = {"label": label, "pts": pts_pol}

    overall_m = len(overall_best["pts"])
    saved_witness = None
    if overall_m > 1120:
        wpath = CAMP_DIR / "data" / f"d6_M{overall_m}_witness.json"
        wpath.write_text(json.dumps({"M": overall_m, "label": overall_best["label"], "pts": overall_best["pts"]}, indent=1) + "\n")
        saved_witness = str(wpath.name)
        print(f"  *** NEW D=6 WITNESS SAVED: {wpath} (M={overall_m}, rate={overall_m**(1/6):.6f}, Ocean^6={OCEAN_POW6:.2f}) ***")
    return {
        "runs": results,
        "overall_best_label": overall_best["label"],
        "overall_best_M": overall_m,
        "overall_best_rate": round(overall_m ** (1.0 / 6.0), 6) if overall_m > 0 else 0.0,
        "beat_1120": overall_m > 1120,
        "beat_ocean_1198": overall_m >= 1198,
        "saved_witness": saved_witness,
    }


def main() -> None:
    t0 = time.time()
    ensure_c_binary()
    p2a, best_pg = run_part_2a()
    p2b, best_1d, best_2d = run_part_2b()
    p2c = run_part_2c(best_pg, best_1d, best_2d)
    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "ocean_pow6": round(OCEAN_POW6, 4),
        "part_2a_point_groups": p2a,
        "part_2b_beatty": p2b,
        "part_2c_collective_polish": p2c,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 2 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
