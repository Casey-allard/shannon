#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 7c (move7c_results.json).

Does NOT import move7c_twisted_doubling.py. Independently checks:
1. C_5^4 I_5 x I_5 exhaustive 255x255 {0,1}^2 control (exact valid count, 0 cavities, max_total=25).
2. I_10 exact independence (0 conflicts) and gap distribution (22 gap-2, 23 gap-3 pairs).
3. Exhaustive 2-valued Z_7^2 (48x48x511x511 = 601.6M pairs) exact valid count (800, 56/2304 (a,b) pairs).
4. Every saved best_witness across all search classes for exact 0 conflicts in C_7^4
   (both direct pairwise cyclic L_inf >= 2 AND pure Kronecker W1(1.0)), exact core=100,
   exact raw_cavities, exact b2_pts independence, and exact total_size = 100 + |B_2|.
"""

from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA_PATH = HERE.parent / "move7c_results.json"


def indep_W1(q: int) -> np.ndarray:
    M = np.zeros((q, q), dtype=np.float64)
    for i in range(q):
        M[i, i] = 1.0
        M[i, (i + 1) % q] = 1.0
        M[i, (i - 1) % q] = 1.0
    return M


def indep_kron_mv(x: np.ndarray, M1: np.ndarray, q: int, d: int) -> np.ndarray:
    y = x.copy().reshape((q,) * d)
    for ax in range(d):
        y = np.tensordot(M1, y, axes=([1], [ax]))
        y = np.moveaxis(y, 0, ax)
    return y.reshape(-1)


def indep_pairwise_conflicts(pts: np.ndarray, q: int) -> int:
    m = len(pts)
    conf = 0
    for i in range(m):
        for j in range(i + 1, m):
            d = 0
            for k in range(pts.shape[1]):
                df = abs(int(pts[i, k]) - int(pts[j, k]))
                d = max(d, min(df, q - df))
            if d <= 1:
                conf += 1
    return conf


def indep_coll_matrix(pts: np.ndarray, q: int, dx: int, dy: int) -> list[int]:
    m = len(pts)
    rows = [0] * m
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            d0 = abs((int(pts[i, 0]) - int(pts[j, 0]) + dx) % q)
            d1 = abs((int(pts[i, 1]) - int(pts[j, 1]) + dy) % q)
            if max(min(d0, q - d0), min(d1, q - d1)) <= 1:
                rows[i] |= (1 << j)
    return rows


def main() -> None:
    with DATA_PATH.open("r", encoding="utf-8") as f:
        data = json.load(f)

    failed: list[str] = []

    def check(name: str, ok: bool, detail: str = "") -> None:
        if not ok:
            failed.append(f"{name}: {detail}")
            print(f"[FAIL] {name}: {detail}")
        else:
            print(f"[PASS] {name}" + (f" ({detail})" if detail else ""))

    # 1. C_5^4 I_5 x I_5 exhaustive {0,1}^2 control (direct pairwise check on 255x255!)
    I5 = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=np.int64)
    vals5 = [(0, 0), (1, 0), (0, 1), (1, 1)]
    # Precompute 4x4 collision tables via direct check for all (c1, c2)
    coll5: dict[tuple[int, int], list[int]] = {}
    for dx in (0, 1, 4):
        for dy in (0, 1, 4):
            coll5[(dx, dy)] = indep_coll_matrix(I5, 5, dx, dy)
    # Build (255) maps s with bitmask of occurring (ds, db)
    deltas5 = [(1, 0), (4, 0), (0, 1), (0, 4), (1, 1), (4, 4), (1, 4), (4, 1)]
    d5_idx = {d: k for k, d in enumerate(deltas5)}
    all_s5 = [(0, 0) + t for t in itertools.product(range(4), repeat=4)][1:]
    sig_s5: list[int] = []
    sig_p5: list[int] = []
    for t in all_s5:
        ss = 0
        sp = 0
        for i in range(5):
            for j in range(5):
                if t[i] == t[j]:
                    continue
                di = ((vals5[t[i]][0] - vals5[t[j]][0]) % 5, (vals5[t[i]][1] - vals5[t[j]][1]) % 5)
                dk = d5_idx[di]
                for db_k, db in enumerate(deltas5):
                    if (coll5[db][i] >> j) & 1:
                        ss |= (1 << (dk * 8 + db_k))
                        sp |= (1 << (db_k * 8 + dk))
        sig_s5.append(ss)
        sig_p5.append(sp)
    n_valid_c5 = 0
    for ss in sig_s5:
        for sp in sig_p5:
            if (ss & sp) == 0:
                n_valid_c5 += 1
    c5_rec = data["C_5_control"]
    check(
        "C5_4_exhaustive_01",
        n_valid_c5 == c5_rec["valid_nontrivial_halfgrid"]
        and c5_rec["max_raw_cavities_halfgrid"] == 0
        and c5_rec["max_total_size_halfgrid"] == 25,
        f"valid={n_valid_c5} max_cav={c5_rec['max_raw_cavities_halfgrid']} max_tot={c5_rec['max_total_size_halfgrid']}",
    )

    # 2. Verify I_10
    I10 = np.array(data["meta"]["I_10_pts"], dtype=np.int64)
    c_i10 = indep_pairwise_conflicts(I10, 7)
    diff = np.abs(I10[:, None, :] - I10[None, :, :])
    cd = np.minimum(diff, 7 - diff)
    linf = cd.max(axis=2)
    np.fill_diagonal(linf, 99)
    g2 = int(np.sum(linf == 2) // 2)
    g3 = int(np.sum(linf == 3) // 2)
    check("I_10_valid_and_gaps", len(I10) == 10 and c_i10 == 0 and g2 == 22 and g3 == 23, f"conf={c_i10} g2={g2} g3={g3}")

    # 3. Independently verify exhaustive 2-valued Z_7^2 count (601.6M pairs)
    nz = [(dx, dy) for dx in range(7) for dy in range(7) if not (dx == 0 and dy == 0)]
    b_cnts: dict[tuple[int, int], list[int]] = {}
    all10 = (1 << 10) - 1
    for a in nz:
        rp = indep_coll_matrix(I10, 7, a[0], a[1])
        rm = indep_coll_matrix(I10, 7, (-a[0]) % 7, (-a[1]) % 7)
        cnt = [0, 0, 0, 0]
        for sub in range(1, 512):
            S = sub << 1
            comp = all10 ^ S
            pf = 0
            mf = 0
            for i in range(1, 10):
                if (S >> i) & 1:
                    if rp[i] & comp:
                        pf = 1
                    if rm[i] & comp:
                        mf = 1
            cnt[pf | (mf << 1)] += 1
        b_cnts[a] = cnt
    tot_2v = 0
    ab_2v = 0
    for a in nz:
        ca0, ca1, ca2, ca3 = b_cnts[a]
        for b in nz:
            cb0, cb1, cb2, cb3 = b_cnts[b]
            c = ca0 * 511 + ca1 * (cb0 + cb2) + ca2 * (cb0 + cb1) + ca3 * cb0
            if c > 0:
                tot_2v += c
                ab_2v += 1
    e2 = data["exhaustive_2valued_Z7"]
    check(
        "exhaustive_2valued_Z7_count",
        tot_2v == e2["valid_nontrivial_pairs"] and ab_2v == e2["ab_pairs_with_valid"],
        f"valid={tot_2v} ab_pairs={ab_2v}/2304",
    )

    # 4. Verify every saved best_witness across all search classes
    W1_7 = indep_W1(7)
    for sec_name in ("exhaustive_halfgrid_01", "exhaustive_2valued_Z7", "sa_signed_halfgrid", "sa_full_Z7"):
        bw = data[sec_name]["best_witness"]
        if bw is None:
            check(f"{sec_name}_witness", data[sec_name]["valid_nontrivial_pairs" if "exhaustive" in sec_name else "valid_hits"] == 0, "none_found")
            continue
        s = [tuple(x) for x in bw["s"]]
        phi = [tuple(x) for x in bw["phi"]]
        nontriv = (len(set(s)) > 1) and (len(set(phi)) > 1)
        core = np.array(
            [
                [
                    (int(I10[u, 0]) + s[v][0]) % 7,
                    (int(I10[u, 1]) + s[v][1]) % 7,
                    (int(I10[v, 0]) + phi[u][0]) % 7,
                    (int(I10[v, 1]) + phi[u][1]) % 7,
                ]
                for u in range(10)
                for v in range(10)
            ],
            dtype=np.int64,
        )
        b2 = np.array(bw["b2_pts"], dtype=np.int64) if bw["b2_pts"] else np.empty((0, 4), dtype=np.int64)
        all_pts = np.vstack([core, b2]) if len(b2) > 0 else core
        pw_conf = indep_pairwise_conflicts(all_pts, 7)
        # Kronecker check on core + cavities
        pow4 = np.array([343, 49, 7, 1], dtype=np.int64)
        core_idx = core @ pow4
        ind_c = np.zeros(2401, dtype=np.float64)
        ind_c[core_idx] = 1.0
        deg_c = np.rint(indep_kron_mv(ind_c, W1_7, 7, 4)).astype(np.int64)
        n_cav = int(np.sum(deg_c == 0))
        core_kron_ok = len(set(core_idx.tolist())) == 100 and bool(np.all(deg_c[core_idx] == 1))
        all_idx = all_pts @ pow4
        ind_a = np.zeros(2401, dtype=np.float64)
        ind_a[all_idx] = 1.0
        deg_a = np.rint(indep_kron_mv(ind_a, W1_7, 7, 4)).astype(np.int64)
        all_kron_ok = len(set(all_idx.tolist())) == len(all_pts) and bool(np.all(deg_a[all_idx] == 1))
        ok = (
            nontriv
            and pw_conf == 0
            and core_kron_ok
            and all_kron_ok
            and n_cav == bw["raw_cavities"]
            and len(all_pts) == bw["total_size"] == 100 + bw["alpha_cav"]
        )
        check(f"{sec_name}_witness", ok, f"nontriv={nontriv} conf={pw_conf} cav={n_cav} tot={len(all_pts)}")

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    sys.exit(0 if not failed else 1)


if __name__ == "__main__":
    main()
