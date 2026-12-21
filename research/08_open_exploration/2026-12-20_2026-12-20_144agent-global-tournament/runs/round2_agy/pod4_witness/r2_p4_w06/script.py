#!/usr/bin/env python3
"""r2_p4_w06: Systematic optimization of the P_4-tail I' lift on C_7^8.

Reproduces and independently dual-verifies:
1. All C(7,2)=21 coordinate-pair 5D quotients of staged d=7 (3,686) and d=7 (3,670),
   plus single-coordinate 6D quotients of d=7 (3,686).
2. Exact structural comparison between G_8 (d7_3686, tail=(5,6), 8 pieces) and the
   unique 6-piece 5D quotient G_6 (C_5 sqcup K_1) extracted from staged d8_stage21_12143.
3. Exact P_4-tail I' reduction theorem check and exact materialization + dual verification
   (Auditor A: 2^8-clique multiplicity tensor + closed-nhd dilation over all 7^8=5,764,801
   vertices; Auditor B: zero-shared-code blocked pairwise Lee check over all pairs) of:
     - witness_d8_g8_p4tail_12143.txt  (M=12,143, +16 over p4_w15, 421 pts diff from d8_stage21_12143)
     - witness_d8_g8_altopt_12135.txt  (M=12,135, +8 over p4_w15, built from scratch)
     - witness_d8_g8_shift_12127.txt   (M=12,127, unit-shift |S0|=8, |free|=29, |I'|=10)
4. Exact verification of the C_5 boxtimes C_7^3 K=73 catalyst witness (best_c5_c73.txt).
5. Full summary of the C search campaigns targeting M >= 12,144 (none surpassed 12,143).
"""
from __future__ import annotations

import itertools
import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
R1_P4 = REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness"
WORLD_RECORD_D8 = 12143
POW7_8 = 7 ** 8


def load_txt(path: Path) -> np.ndarray:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s and not s.startswith("#"):
            rows.append([int(x) for x in s.split()])
    return np.asarray(rows, dtype=np.int8)


def load_labeled_3d(path: Path) -> dict[str, set[tuple[int, int, int]]]:
    groups: dict[str, set[tuple[int, int, int]]] = {}
    cur = None
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("# "):
            toks = s.split()
            if len(toks) >= 2 and toks[1] in ("S0", "S1", "S2", "Ip", "I33", "R", "B"):
                cur = toks[1]
                groups[cur] = set()
            else:
                cur = None
            continue
        if cur is not None:
            x, y, z = (int(v) for v in s.split())
            groups[cur].add((x, y, z))
    return groups


def exact_audit_pow7_tensor(V: np.ndarray) -> dict:
    """Auditor A: Exact O(d * 7^d) 2^d-clique multiplicity + closed-nhd maximality."""
    t0 = time.perf_counter()
    n, d = V.shape
    assert np.all((V >= 0) & (V < 7))
    N = 7 ** d
    pows = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    ids = V.astype(np.int64) @ pows
    uniq = int(np.unique(ids).size)

    cnt = np.zeros(N, dtype=np.uint16)
    np.add.at(cnt, ids, 1)
    for ax in range(d):
        view = cnt.reshape((7,) * d)
        view = view + np.roll(view, -1, axis=ax)
        cnt = view.reshape(N)
    max_clq = int(cnt.max())
    bad_clq = int(np.sum(cnt > 1))

    occ = np.zeros(N, dtype=bool)
    occ[ids] = True
    cur = occ
    for ax in range(d):
        view = cur.reshape((7,) * d)
        cur = (view | np.roll(view, 1, axis=ax) | np.roll(view, -1, axis=ax)).reshape(N)
    free_cnt = int(N - np.sum(cur))
    return {
        "n": int(n),
        "d": int(d),
        "unique": uniq,
        "duplicates": int(n - uniq),
        "max_2powd_clique_occ": max_clq,
        "bad_2powd_cliques": bad_clq,
        "zero_conflict": (uniq == n and max_clq <= 1),
        "free_vertices_in_Z7d": free_cnt,
        "maximal": (free_cnt == 0),
        "elapsed_s": round(time.perf_counter() - t0, 4),
    }


def exact_audit_pairwise_lee(V: np.ndarray, block: int = 1000) -> dict:
    """Auditor B: Independent zero-shared-code blocked pairwise Lee-distance verifier."""
    t0 = time.perf_counter()
    n, d = V.shape
    conflicts = 0
    duplicates = 0
    for i0 in range(0, n, block):
        A = V[i0 : i0 + block]
        for j0 in range(i0, n, block):
            B = V[j0 : j0 + block]
            if i0 == j0:
                ri, ci = np.triu_indices(len(A), k=1)
                alive = np.ones(ri.size, dtype=bool)
                eq_all = np.ones(ri.size, dtype=bool)
                for k in range(d):
                    df = np.abs(A[ri[alive], k] - B[ci[alive], k])
                    keep = (df <= 1) | (df == 6)
                    idx_a = np.flatnonzero(alive)
                    if eq_all[alive].any():
                        eq_all[idx_a[df != 0]] = False
                    alive[idx_a[~keep]] = False
                    if not alive.any():
                        break
                conflicts += int(alive.sum())
                duplicates += int((alive & eq_all).sum())
            else:
                df0 = np.abs(A[:, None, 0] - B[None, :, 0])
                rs, cs = np.where((df0 <= 1) | (df0 == 6))
                if rs.size == 0:
                    continue
                eq_sub = df0[rs, cs] == 0
                for k in range(1, d):
                    df = np.abs(A[rs, k] - B[cs, k])
                    keep = (df <= 1) | (df == 6)
                    if not keep.all():
                        rs = rs[keep]
                        cs = cs[keep]
                        eq_sub = eq_sub[keep]
                        df = df[keep]
                    if rs.size == 0:
                        break
                    eq_sub &= df == 0
                conflicts += int(rs.size)
                duplicates += int(eq_sub.sum())
    return {
        "n": int(n),
        "pairs_checked": int(n * (n - 1) // 2),
        "duplicate_pairs": duplicates,
        "conflict_edges": conflicts,
        "zero_conflict": (duplicates == 0 and conflicts == 0),
        "elapsed_s": round(time.perf_counter() - t0, 4),
    }


def extract_G8(V7: np.ndarray, tail: tuple[int, int] = (5, 6)) -> tuple[list[np.ndarray], np.ndarray, dict]:
    pref = [i for i in range(7) if i not in tail]
    by_p: dict[tuple[int, ...], list[tuple[int, int]]] = defaultdict(list)
    for row in V7.tolist():
        by_p[tuple(row[i] for i in pref)].append((row[tail[0]], row[tail[1]]))
    sbt: dict[tuple[tuple[int, int], ...], list[tuple[int, ...]]] = defaultdict(list)
    for p, lst in by_p.items():
        sbt[tuple(sorted(lst))].append(p)
    types = sorted(sbt.items(), key=lambda kv: (-len(kv[1]), -len(kv[0])))
    pieces = [np.asarray(sorted(sbt[t]), dtype=np.int8) for t, _ in types]
    w = [int(len(p)) for p in pieces]
    k = len(pieces)
    adj = np.zeros((k, k), dtype=np.int8)
    for i in range(k):
        A = pieces[i]
        for j in range(i, k):
            B = pieces[j]
            df = np.abs(A[:, None, :] - B[None, :, :])
            m = np.all((df <= 1) | (df == 6), axis=2)
            if i == j:
                np.fill_diagonal(m, False)
            adj[i, j] = adj[j, i] = 1 if np.any(m) else 0
    clqs = []
    for mask in range(1, 1 << k):
        vs = [i for i in range(k) if (mask >> i) & 1]
        if all(adj[i, j] for a, i in enumerate(vs) for j in vs[a + 1 :]):
            if not any(all(adj[x, i] for i in vs) for x in range(k) if not ((mask >> x) & 1)):
                clqs.append(vs)
    A_ub = np.array([[1.0 if i in c else 0.0 for i in range(k)] for c in clqs])
    lp = linprog(-np.asarray(w, float), A_ub=A_ub, b_ub=np.ones(len(clqs)), bounds=(0, 1), method="highs")
    best_a = max(
        sum(w[i] for i in range(k) if (mask >> i) & 1)
        for mask in range(1 << k)
        if all(
            adj[i, j] == 0
            for a, i in enumerate([u for u in range(k) if (mask >> u) & 1])
            for j in [u for u in range(k) if (mask >> u) & 1][a + 1 :]
        )
    )
    info = {
        "tail_coords": list(tail),
        "k": k,
        "weights": w,
        "total_5d_vertices": int(sum(w)),
        "adj": adj.tolist(),
        "alpha": int(best_a),
        "alpha_f": round(float(-lp.fun), 4),
    }
    return pieces, adj, info


def closed_N3(U: set[tuple[int, int, int]]) -> set[tuple[int, int, int]]:
    out = set()
    for x, y, z in U:
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    out.add(((x + dx) % 7, (y + dy) % 7, (z + dz) % 7))
    return out


def materialize_p4tail(
    pieces: list[np.ndarray],
    S0: set[tuple[int, int, int]],
    S1: set[tuple[int, int, int]],
    S2: set[tuple[int, int, int]],
    Ip: set[tuple[int, int, int]],
    I33: set[tuple[int, int, int]],
) -> tuple[np.ndarray, dict]:
    N1 = closed_N3(S1)
    N2 = closed_N3(S2)
    assert len(Ip & (N1 & N2)) == 0, "I' intersects N[S1] cap N[S2]"
    layers = [
        sorted(S0),
        sorted(S1),
        sorted(I33),
        sorted(S2),
        sorted(Ip - N2),          # P4(5): avoids S2
        sorted(Ip & (N2 - N1)),   # P5(5): avoids S1
        sorted(Ip - N1),          # P6(3): avoids S1
        sorted(Ip & (N1 - N2)),   # P7(3): avoids S2
    ]
    blocks = []
    for i, sl in enumerate(layers):
        if sl:
            U = np.asarray(sl, dtype=np.int8)
            P = pieces[i]
            blocks.append(np.hstack([np.repeat(U, len(P), axis=0), np.tile(P, (len(U), 1))]))
    W = np.vstack(blocks).astype(np.int8)
    expected = 327 * len(S0) + 315 * len(S1) + 20 * len(S2) + 8 * len(Ip) + 32 * len(I33)
    assert len(W) == expected, f"Expected {expected}, got {len(W)}"
    meta = {
        "S0": len(S0),
        "S1": len(S1),
        "S2": len(S2),
        "Ip": len(Ip),
        "I33": len(I33),
        "diff_Ip_minus_S0": len(Ip) - len(S0),
        "free_vertices_3d": 343 - len(N1 & N2),
        "layer_counts": {f"P{i}(w={len(pieces[i])})": len(layers[i]) for i in range(8)},
        "formula_M": expected,
        "gain_over_33x367": expected - 12111,
        "gain_over_p4w15_12127": expected - 12127,
        "delta_vs_record_12143": expected - WORLD_RECORD_D8,
        "eighth_root": round(float(expected ** (1.0 / 8.0)), 9),
    }
    return W, meta


def write_witness(path: Path, W: np.ndarray) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for row in W.tolist():
            fh.write(" ".join(str(x) for x in row) + "\n")


def verify_c5_c73_file(path: Path) -> dict:
    groups = load_labeled_3d(path)
    layers = [groups[k] for k in ("S0", "S1", "R", "B", "S2")]
    # Standard C_5 order: 0-1-2-3-4-0
    conflicts = 0
    for i in range(5):
        Ai = list(layers[i])
        for j in (i, (i + 1) % 5):
            Bj = list(layers[j])
            for a_idx, u in enumerate(Ai):
                start = a_idx + 1 if i == j else 0
                for v in Bj[start:]:
                    if all(abs(u[c] - v[c]) in (0, 1, 6) for c in range(3)):
                        conflicts += 1
    K = sum(len(s) for s in layers)
    return {
        "file": path.name,
        "sizes_C5": [len(s) for s in layers],
        "K": K,
        "conflicts": conflicts,
        "zero_conflict": (conflicts == 0),
    }


def main() -> None:
    t0 = time.perf_counter()
    d7_3686 = load_txt(REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")
    d7_3670 = load_txt(REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt")
    d8_12143 = load_txt(R1_P4 / "data/d8_stage21_12143.txt")
    d8_w15_12127 = load_txt(R1_P4 / "p4_w15/witness_d8_p4tail_12127.txt")

    # 1. Exhaustive coordinate-pair quotient census on d7_3686 and d7_3670
    def pair_census(V: np.ndarray) -> dict:
        best = []
        for tail in itertools.combinations(range(V.shape[1]), 2):
            pref = [i for i in range(V.shape[1]) if i not in tail]
            by_p = defaultdict(list)
            for r in V.tolist():
                by_p[tuple(r[i] for i in pref)].append(tuple(r[i] for i in tail))
            types = set(tuple(sorted(lst)) for lst in by_p.values())
            best.append((len(types), len(by_p), list(tail)))
        best.sort()
        return {"min_k": best[0][0], "best_tail": best[0][2], "total_5d": best[0][1], "second_best_k": best[1][0]}

    census_3686 = pair_census(d7_3686)
    census_3670 = pair_census(d7_3670)

    # 2. Extract G_8 from d7_3686 and verify P_4-tail preconditions
    P8, adj8, g8_info = extract_G8(d7_3686, (5, 6))
    assert g8_info["weights"] == [327, 315, 32, 20, 5, 5, 3, 3]
    assert adj8[2].sum() == 0
    assert adj8[0, 4:] .sum() == 0
    assert adj8[1, 3] == 0 and adj8[1, 4] == 0 and adj8[1, 7] == 0
    assert adj8[3, 5] == 0 and adj8[3, 6] == 0
    assert adj8[4, 5] == 1 and adj8[4, 6] == 0 and adj8[4, 7] == 0
    assert adj8[5, 6] == 0 and adj8[5, 7] == 1 and adj8[6, 7] == 1

    # 3. Extract G_6 (C_5 sqcup K_1) from staged d8_stage21_12143 and compute overlap matrix vs G_8
    by_t: dict[tuple[int, int, int], list[tuple[int, ...]]] = defaultdict(list)
    for r in d8_12143.tolist():
        by_t[(r[0], r[1], r[2])].append(tuple(r[3:]))
    fibers = sorted(set(tuple(sorted(v)) for v in by_t.values()), key=len, reverse=True)
    fsets = [set(f) for f in fibers]
    elem: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for x in set().union(*fsets):
        elem[tuple(i for i in range(len(fsets)) if x in fsets[i])].append(x)
    Q_items = sorted(elem.items(), key=lambda kv: -len(kv[1]))
    Q_sets = [set(pts) for _, pts in Q_items]
    P_sets = [set(map(tuple, p.tolist())) for p in P8]
    overlap_mat = [[len(pi & qj) for qj in Q_sets] for pi in P_sets]
    u7 = set().union(*P_sets)
    u8 = set().union(*Q_sets)

    # 4. Materialize and dual-verify the 3 exact d=8 G_8 P_4-tail witnesses!
    c5_12143 = load_labeled_3d(HERE / "d8_12143_c5.txt")
    W_12143, meta_12143 = materialize_p4tail(
        P8,
        c5_12143["S0"],
        c5_12143["S1"],
        c5_12143["S2"],
        c5_12143["R"] | c5_12143["B"],
        c5_12143["S0"] | c5_12143["S1"],
    )
    p_12143 = HERE / "witness_d8_g8_p4tail_12143.txt"
    write_witness(p_12143, W_12143)

    alt_12135 = load_labeled_3d(HERE / "best_altopt.txt")
    W_12135, meta_12135 = materialize_p4tail(
        P8,
        alt_12135["S0"],
        alt_12135["S1"],
        alt_12135["S2"],
        alt_12135["Ip"],
        alt_12135["I33"],
    )
    p_12135 = HERE / "witness_d8_g8_altopt_12135.txt"
    write_witness(p_12135, W_12135)

    sh_12127 = load_labeled_3d(HERE / "best_p4tail_raw.txt")
    W_12127, meta_12127 = materialize_p4tail(
        P8,
        sh_12127["S0"],
        sh_12127["S1"],
        sh_12127["S2"],
        sh_12127["Ip"],
        sh_12127["I33"],
    )
    p_12127 = HERE / "witness_d8_g8_shift_12127.txt"
    write_witness(p_12127, W_12127)

    # Reload from disk and dual-verify every saved witness!
    witness_records = {}
    pows8 = np.array([7 ** (7 - k) for k in range(8)], dtype=np.int64)
    ids_ref_12143 = set((d8_12143.astype(np.int64) @ pows8).tolist())
    ids_ref_w15 = set((d8_w15_12127.astype(np.int64) @ pows8).tolist())

    for label, path, meta in [
        ("g8_p4tail_12143", p_12143, meta_12143),
        ("g8_altopt_12135", p_12135, meta_12135),
        ("g8_shift_12127", p_12127, meta_12127),
    ]:
        Wr = load_txt(path)
        audA = exact_audit_pow7_tensor(Wr)
        audB = exact_audit_pairwise_lee(Wr)
        assert audA["zero_conflict"] and audB["zero_conflict"], f"Conflict in {label}!"
        ids_w = set((Wr.astype(np.int64) @ pows8).tolist())
        witness_records[label] = {
            "file": path.name,
            "meta": meta,
            "auditor_A_2pow8_tensor_all_5764801_verts": audA,
            "auditor_B_pairwise_lee_all_pairs": audB,
            "intersection_with_staged_d8_12143": len(ids_w & ids_ref_12143),
            "intersection_with_p4w15_12127": len(ids_w & ids_ref_w15),
        }

    # 5. Verify C_5 boxtimes C_7^3 K=73 witness
    c5_k73_check = verify_c5_c73_file(HERE / "best_c5_c73.txt")
    assert c5_k73_check["zero_conflict"]

    out = {
        "agent": "r2_p4_w06",
        "pod": "pod4_witness",
        "world_record_d8": WORLD_RECORD_D8,
        "exact_p4tail_reduction_theorem": (
            "For G_8 extracted from staged d7_3686 (tail=(5,6), weights [327,315,32,20,5,5,3,3]), "
            "P2(32) is isolated (takes I_33, +1056). For ANY independent sets S0,S1,S2 in C_7^3 "
            "with S0 perp S1, S0 perp S2, the exact max contribution of (S4,S5,S6,S7) is "
            "8 * alpha(C_7^3 \\ (N[S1] cap N[S2])), achieved with equality by the P_4-tail I' lift. "
            "When I_A = S0 u S1 and I_B = S0 u S2 are both I_33, letting K = |S0|+|S1|+|S2|+|I'|, "
            "M = 12111 + 8*(|I'| - |S0|) = 12111 + 8*(K - 66). Reaching M >= 12144 requires "
            "diff = |I'| - |S0| >= 5 (K >= 71, M >= 12151)."
        ),
        "coordinate_pair_quotient_census": {
            "d7_3686": census_3686,
            "d7_3670": census_3670,
        },
        "extracted_G8_d7_3686": g8_info,
        "d8_12143_G6_comparison": {
            "G6_sizes_and_masks": [(len(pts), list(m)) for m, pts in Q_items],
            "union_G8_size": len(u7),
            "union_G6_size": len(u8),
            "union_intersection_size": len(u7 & u8),
            "overlap_matrix_Pi_cap_Qj": overlap_mat,
            "G8_vs_G6_note": (
                "Q0==P0(327), Q2==P2(32), Q4==P4 u P7(8), Q5==P5 u P6(8), Q3(26) subset P1(315); "
                "709/710 5D vertices coincide, differing in exactly 1 vertex of P3."
            ),
        },
        "verified_d8_witnesses": witness_records,
        "c5_times_c7_3_K73_check": c5_k73_check,
        "c_search_campaigns_summary": {
            "p4tail_opt_shifts_and_aut": "15 I_33 iso classes x 342 shifts (reachable S0<=18): best M=12,127 (diff=+2, d=(-1,0,0), |S0|=8, |free|=29, |I'|=10)",
            "p4tail_killer_localized_balls": "25 diverse I_33 seeds x k in {4..14} localized balls/slabs: best scratch M=12,135 (diff=+3) across k=4,5,6,7,9; S2-drop on d8_12143 all <=12,123",
            "p4tail_altopt_3way": "3,000 3-way alternating trials on 40 I_33 seeds: 426 hits of 12,127, 17 hits of 12,135, 0 hits >=12,143 from scratch",
            "c5_p4tail_opt_weighted_SA": "300 restarts x 18,000 steps on C_5 x C_7^3 [327,315,20,8,8]+1056: best M=12,127 (layers 31,2,2,19,14)",
            "c5_c73_opt_homotopy": "Unweighted P=0 hit alpha(C_5 x C_7^3) >= 73 (verified 0 conflicts, best M=11,816 at K=72); P>=1 dropped to K=63..64",
            "catalyst_deep_opt_around_12143": "All 28 S0[i]->S1 (3 hits of 12,143 at k=6, Ip=31), all 28 S0[i]->S2, all 378 pairs S0[i,j]->S1 (5 hits of 12,143 at k=7, Ip=30), exhaustive 528 pairs of 33 size-5 completions of S0=28 (only 1 hit of 12,143): 0 hits >=12,144",
            "p4tail_12151_hunt": "All 28 S0[i] removed (k=6 completion pair sweep): 116 hits of 12,143, 0 hits >=12,144",
            "g5d_opt_G6_5D": "6-layer C_7^5 SA starting at 12,143 (wt=[28,5,5,22,10,33]): free=0, best_1d=0, 30x80,000=2.4M steps -> best M=12,143",
            "g8_5d_opt_G8_5D": "8-layer C_7^5 SA starting at 12,143 (wt=[28,5,33,5,26,6,25,7]): free=0, best_1d=0 (292 zero-cost swaps), 40x80,000=3.2M steps -> best M=12,143",
        },
        "total_runtime_s": round(time.perf_counter() - t0, 3),
    }
    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "OK",
        "g8_p4tail_12143": {
            "M": witness_records["g8_p4tail_12143"]["auditor_A_2pow8_tensor_all_5764801_verts"]["n"],
            "maximal": witness_records["g8_p4tail_12143"]["auditor_A_2pow8_tensor_all_5764801_verts"]["maximal"],
            "zero_conflict_A": witness_records["g8_p4tail_12143"]["auditor_A_2pow8_tensor_all_5764801_verts"]["zero_conflict"],
            "zero_conflict_B": witness_records["g8_p4tail_12143"]["auditor_B_pairwise_lee_all_pairs"]["zero_conflict"],
            "inter_staged_12143": witness_records["g8_p4tail_12143"]["intersection_with_staged_d8_12143"],
            "inter_p4w15_12127": witness_records["g8_p4tail_12143"]["intersection_with_p4w15_12127"],
        },
        "g8_altopt_12135": {
            "M": witness_records["g8_altopt_12135"]["auditor_A_2pow8_tensor_all_5764801_verts"]["n"],
            "maximal": witness_records["g8_altopt_12135"]["auditor_A_2pow8_tensor_all_5764801_verts"]["maximal"],
            "zero_conflict_A": witness_records["g8_altopt_12135"]["auditor_A_2pow8_tensor_all_5764801_verts"]["zero_conflict"],
            "zero_conflict_B": witness_records["g8_altopt_12135"]["auditor_B_pairwise_lee_all_pairs"]["zero_conflict"],
        },
        "g8_shift_12127": {
            "M": witness_records["g8_shift_12127"]["auditor_A_2pow8_tensor_all_5764801_verts"]["n"],
            "maximal": witness_records["g8_shift_12127"]["auditor_A_2pow8_tensor_all_5764801_verts"]["maximal"],
            "zero_conflict_A": witness_records["g8_shift_12127"]["auditor_A_2pow8_tensor_all_5764801_verts"]["zero_conflict"],
            "zero_conflict_B": witness_records["g8_shift_12127"]["auditor_B_pairwise_lee_all_pairs"]["zero_conflict"],
        },
        "c5_k73_zero_conflict": c5_k73_check["zero_conflict"],
        "runtime_s": out["total_runtime_s"],
    }, indent=2))


if __name__ == "__main__":
    main()
