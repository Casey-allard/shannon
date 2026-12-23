#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 7b (move7b_results.json).

Does NOT import move7b_jammed_d6.py. Independently reloads all 1,016 orbits,
checks stabilizer histogram, 1-swap / 2-swap / 2->3 counts on orb 467/928/0/503,
verifies exact product-core deg0/deg1/deg2 in C_7^6 via pure Kronecker matvec,
and verifies every saved final d=6 IS for exact 0 conflicts using BOTH pure
Kronecker matvec AND direct pairwise cyclic-distance checking.
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA_PATH = HERE.parent / "move7b_results.json"
REPO_ROOT = HERE.parents[3]
ORBITS_C7_3 = REPO_ROOT / "search/upper/c7_cube_33_orbits.txt"


def indep_W1(s: float) -> np.ndarray:
    M = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        M[i, i] = 1.0
        M[i, (i + 1) % 7] = s
        M[i, (i - 1) % 7] = s
    return M


def indep_kron_matvec(x: np.ndarray, M1: np.ndarray, d: int) -> np.ndarray:
    y = x.copy().reshape((7,) * d)
    for axis in range(d):
        y = np.tensordot(M1, y, axes=([1], [axis]))
        y = np.moveaxis(y, 0, axis)
    return y.reshape(-1)


def indep_decode(indices: list[int], d: int) -> np.ndarray:
    out = np.empty((len(indices), d), dtype=np.int64)
    rem = np.asarray(indices, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        out[:, j] = rem % 7
        rem //= 7
    return out


def indep_pairwise_conflicts(vs: list[int], d: int) -> int:
    """Direct O(|I|^2) cyclic L_inf <= 1 conflict check."""
    if len(set(vs)) != len(vs):
        return -1
    c = indep_decode(vs, d)
    m = len(vs)
    conf = 0
    for i in range(m):
        diff = np.abs(c[i + 1:] - c[i])
        cdist = np.minimum(diff, 7 - diff)
        conf += int(np.sum(np.all(cdist <= 1, axis=1)))
    return conf


def indep_adj3(u: int, v: int) -> bool:
    if u == v:
        return False
    for _ in range(3):
        du = u % 7
        dv = v % 7
        u //= 7
        v //= 7
        df = abs(du - dv)
        if min(df, 7 - df) > 1:
            return False
    return True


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

    # 1. Reload all 1,016 orbits & stabilizer histogram
    targets = {467, 928, 0, 503}
    orbs: dict[int, tuple[int, int, list[int]]] = {}
    stabs: Counter[int] = Counter()
    with ORBITS_C7_3.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid, st, osz = int(parts[0]), int(parts[1]), int(parts[2])
            stabs[st] += 1
            if oid in targets:
                vs = []
                for x in range(7):
                    m = int(parts[3 + x], 16)
                    for i in range(49):
                        if (m >> i) & 1:
                            vs.append(x * 49 + i)
                orbs[oid] = (st, osz, vs)
    stab_hist = {str(k): int(v) for k, v in sorted(stabs.items())}
    check(
        "stab_summary_1016",
        sum(stabs.values()) == 1016 and stab_hist == data["stab_summary_1016"]["stab_hist"],
        f"stab_hist={stab_hist}",
    )

    # 2. Independently audit orb 467, 928, 0, 503 (1-swap, 2-swap, 2->3)
    W1_1 = indep_W1(1.0)
    W1_060 = indep_W1(0.60)
    for oid in (467, 928, 0, 503):
        st, osz, vs = orbs[oid]
        rec = data["i33_audits"][str(oid)]
        ind = np.zeros(343, dtype=np.float64)
        ind[vs] = 1.0
        deg_c = np.rint(indep_kron_matvec(ind, W1_1, 3)).astype(np.int64)
        assert np.all(deg_c[vs] == 1)
        mask = np.ones(343, dtype=bool)
        mask[vs] = False
        out_idx = np.flatnonzero(mask)
        d1 = int(np.sum(deg_c[mask] == 1))
        d2 = int(np.sum(deg_c[mask] == 2))
        h060 = indep_kron_matvec(ind, W1_060, 3)[mask]
        n_lt1 = int(np.sum(h060 < 1.0 - 1e-12))
        mh = float(h060.min())

        # Exact neighbor sets in I (33-bit)
        ext_m = []
        for v in out_idx:
            vi = int(v)
            m = 0
            for idx_u, u in enumerate(vs):
                if indep_adj3(vi, u):
                    m |= (1 << idx_u)
            ext_m.append(m)
        s22 = 0
        nd22 = 0
        p22 = 0
        pnd = 0
        s23 = 0
        for i in range(33):
            bi = 1 << i
            for j in range(i + 1, 33):
                pm = bi | (1 << j)
                cand = [(int(out_idx[k]), ext_m[k]) for k in range(len(out_idx)) if (ext_m[k] & ~pm) == 0]
                pc = 0
                pn = 0
                for a in range(len(cand)):
                    va, ma = cand[a]
                    for b in range(a + 1, len(cand)):
                        vb, mb = cand[b]
                        if not indep_adj3(va, vb):
                            pc += 1
                            if not ((ma == bi and mb == (1 << j)) or (ma == (1 << j) and mb == bi)):
                                pn += 1
                            for c in range(b + 1, len(cand)):
                                vc, _ = cand[c]
                                if not indep_adj3(va, vc) and not indep_adj3(vb, vc):
                                    s23 += 1
                s22 += pc
                nd22 += pn
                if pc > 0:
                    p22 += 1
                if pn > 0:
                    pnd += 1
        ok = (
            st == rec["stab_size"]
            and d1 == rec["deg1"]
            and d2 == rec["deg2"]
            and d1 == rec["swaps_1to1"]
            and n_lt1 == rec["S_lt1_060"]
            and abs(mh - rec["min_h_060"]) < 1e-12
            and s22 == rec["total_strict_2to2"]
            and nd22 == rec["non_decomp_2to2"]
            and p22 == rec["pairs_with_2to2"]
            and pnd == rec["pairs_with_non_decomp_2to2"]
            and s23 == 0 == rec["total_2to3"]
        )
        check(f"orb_{oid}_reconfig", ok, f"stab={st} d1={d1} s22={s22} nd22={nd22} s23={s23}")

    # 3. Verify all 5 d=6 product cores & saved best independent sets
    N6 = 7 ** 6
    expected_d1 = {"467x467": 0, "928x928": 0, "467x928": 0, "0x0": 355, "503x503": 675}
    for label, rec in data["d6_products"].items():
        A = orbs[rec["A"]][2]
        B = orbs[rec["B"]][2]
        AB = [a * 343 + b for a in A for b in B]
        ind_ab = np.zeros(N6, dtype=np.float64)
        ind_ab[AB] = 1.0
        deg_ab = np.rint(indep_kron_matvec(ind_ab, W1_1, 6)).astype(np.int64)
        assert np.all(deg_ab[AB] == 1)
        m_ab = np.ones(N6, dtype=bool)
        m_ab[AB] = False
        d0 = int(np.sum(deg_ab[m_ab] == 0))
        d1 = int(np.sum(deg_ab[m_ab] == 1))
        d2 = int(np.sum(deg_ab[m_ab] == 2))
        ok_core = (
            d0 == 0
            and d1 == expected_d1[label] == rec["core_deg1"]
            and d2 == rec["core_deg2"]
        )
        check(f"core_{label}_jamming", ok_core, f"d0={d0} d1={d1} d2={d2}")

        # Verify saved final best IS by BOTH Kronecker AND direct pairwise check
        bvs = rec["best_overall_vertices"]
        ind_b = np.zeros(N6, dtype=np.float64)
        ind_b[bvs] = 1.0
        deg_b = np.rint(indep_kron_matvec(ind_b, W1_1, 6)).astype(np.int64)
        kron_ok = len(set(bvs)) == len(bvs) and bool(np.all(deg_b[bvs] == 1))
        pw_conf = indep_pairwise_conflicts(bvs, 6)
        mb = np.ones(N6, dtype=bool)
        mb[bvs] = False
        fd1 = int(np.sum(deg_b[mb] == 1))
        fd2 = int(np.sum(deg_b[mb] == 2))
        ok_best = (
            kron_ok
            and pw_conf == 0
            and len(bvs) == rec["best_overall_size"]
            and fd1 == rec["best_overall_final_deg1"]
            and fd2 == rec["best_overall_final_deg2"]
        )
        check(f"best_{label}_is", ok_best, f"size={len(bvs)} conf={pw_conf} fd1={fd1} fd2={fd2}")

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    sys.exit(0 if not failed else 1)


if __name__ == "__main__":
    main()
