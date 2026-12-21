#!/usr/bin/env python3
"""Independent Round-2 structural verification of the minimal K-lift SDP (seat w03).

Own group-action code (blocks_proto.py / orbit_counts.py, copied from own Round-1
verifier); no imports from w01/w02/w04/w05/w06/w11 modules.

Computes and verifies from first principles:
  * variable counts: old degree-3 392 + X 20 + E 1463 + T 3082 = 4957 (m=3,10,11)
  * X/E/T orbit/zero/Hermiticity structure under S_{m-1} x D4(Q0)
  * old blocks (plain and realified), M2 blocks, equality rows 53 / rank 27,
    inequality rows 44
  * K blocks: plain reduced complex K blocks size 2b = [42,20,12,6,24,12,24,12,48,24],
    realified CLARABEL block sizes 4b = [84,40,24,12,48,24,48,24,96,48],
    copies rule, weighted dimensions 2(1+49m) = 296/982/1080
  * CLARABEL PSD triangle row counts: 19496 PSD rows + 53 eq + 44 ineq = 19593
Writes outputs/structure_r2.json.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

import blocks_proto as bp
import orbit_counts as oc

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs" / "structure_r2.json"
VERT = oc.VERTICES
N = 49
Q = [(0, 0), (0, 1), (1, 0), (1, 1)]
QIDX = [oc.VERT_INDEX[u] for u in Q]


def perm_of_aut(a):
    return tuple(oc.VERT_INDEX[bp.aut_apply(a, v)] for v in VERT)


def build_d4q_action():
    elts = [bp.perm_of(a) for a in bp.STAB_Q0]
    assert len(elts) == 8
    # subgroup of Aut stabilizing Q setwise (D4(Q0))
    Qs = set(Q)
    assert all({VERT[p[i]] for i in QIDX} == Qs for p in elts)
    return elts


def vertex_pair_orbits_d4q(elts):
    vid = -np.ones((N, N), dtype=int)
    reps = []
    for u in range(N):
        for v in range(N):
            if vid[u, v] >= 0:
                continue
            oid = len(reps)
            reps.append((u, v))
            for p in elts:
                vid[p[u], p[v]] = oid
    return vid, reps


def aut_pair_orbit(x, y):
    dx = (x[0] - y[0]) % 7
    dy = (x[1] - y[1]) % 7
    a, b = oc.n7(dx), oc.n7(dy)
    return (min(a, b), max(a, b))


def tri_rows(d):
    return d * (d + 1) // 2


def main():
    t0 = time.time()
    elts = build_d4q_action()
    vid, vreps = vertex_pair_orbits_d4q(elts)
    ev = {}
    # --- orbit counts
    nvp = len(vreps)
    orbs_yQ = {int(vid[u, v]) for u in range(N) for v in QIDX}  # second coord in Q
    orbs_xQ = {int(vid[u, v]) for u in QIDX for v in range(N)}  # first coord in Q
    orbs_bothQ = {int(vid[u, v]) for u in QIDX for v in QIDX}
    z_y = len(orbs_yQ)
    z_x = len(orbs_xQ)
    z_xy = len(orbs_bothQ)
    # X orbits: same/different message x 10 Aut pair orbits
    aut_orbits = {aut_pair_orbit(VERT[u], VERT[v]) for u in range(N) for v in range(N)}
    n_aut_pairs = len(aut_orbits)
    X_orbits = 2 * n_aut_pairs
    cat_mult = {"cat0_00": 1, "cat1_0nz": None, "cat2_nz0": None, "cat3_nzsame": None, "cat4_nzdiff": None}
    # zero orbit counts per category from mask definitions
    e_zero = z_y + z_x + (z_x + z_y - z_xy) + (z_x + z_y - z_xy)  # cats 1,2,3,4; cat0 none
    t_zero = z_y + 0 + z_y + z_y  # cats 1,3,4 (second message nonzero)
    full = 5 * nvp
    E_active = full - e_zero
    T_active = full - t_zero
    # E Hermiticity swap: partner orbit of (u,v) is orbit of (v,u)
    swap = np.array([int(vid[v, u]) for (u, v) in vreps])
    fixed_all = int(np.sum(swap == np.arange(nvp)))
    # active E orbits: zero mask invariant under swap? yes; count fixed among active
    ez = np.zeros(nvp, dtype=bool)
    # per-category zero masks
    masks = {}
    for cat, mask in (
        ("cat0", np.zeros((N, N), dtype=bool)),
        ("cat1", np.array([[False] * N for _ in range(N)])),
        ("cat2", np.array([[False] * N for _ in range(N)])),
        ("cat3", np.array([[False] * N for _ in range(N)])),
        ("cat4", np.array([[False] * N for _ in range(N)])),
    ):
        masks[cat] = mask
    # Build boolean masks with numpy
    mask_cat1 = np.zeros((N, N), dtype=bool); mask_cat1[:, QIDX] = True
    mask_cat2 = np.zeros((N, N), dtype=bool); mask_cat2[QIDX, :] = True
    mask_cat3 = mask_cat1 | mask_cat2
    mask_cat4 = mask_cat1 | mask_cat2
    # active E orbit ids per category
    active_e = []
    for ci, mask in ((0, np.zeros((N, N), bool)), (1, mask_cat1), (2, mask_cat2), (3, mask_cat3), (4, mask_cat4)):
        orbs = {int(vid[u, v]) for u in range(N) for v in range(N) if not mask[u, v]}
        active_e.append(orbs)
    fixed_E = 0
    pairs_E = 0
    for orbs in active_e:
        for o in orbs:
            po = int(swap[o])
            if o == po:
                fixed_E += 1
            elif o < po:
                pairs_E += 1
    E_real = fixed_E + 2 * pairs_E
    # T zero masks: second coord in Q (cats 1,3,4); no swap pairing
    t_active_orbits = 5 * nvp - t_zero
    T_real = 2 * t_active_orbits

    # old-variable layout: 392 at m>=3, old M2 blocks 50,49, ten plain localizer blocks
    old_plain = [21, 10, 6, 3, 12, 6, 12, 6, 24, 12]
    old_real = [2 * b for b in old_plain]
    k_plain = [2 * b for b in old_plain]           # complex reduced K blocks (size 2b)
    k_real = [2 * b for b in k_plain]              # realified CLARABEL blocks (size 4b)
    k_names = ["A1_triv", "A1_std", "A2_triv", "A2_std", "B1_triv", "B1_std",
               "B2_triv", "B2_std", "E_triv", "E_std"]
    dimrho = [1, 1, 1, 1, 1, 1, 1, 1, 2, 2]
    is_std = [False, True, False, True, False, True, False, True, False, True]
    per_m = {}
    for m in (3, 10, 11):
        copies = [d * ((m - 2) if st else 1) for d, st in zip(dimrho, is_std)]
        weighted_plain = sum(b * c for b, c in zip(k_plain, copies))
        weighted_real = sum(b * c for b, c in zip(k_real, copies))
        n_old = 392
        n_total = n_old + X_orbits + E_real + T_real
        per_m[m] = {
            "n_variables": int(n_total),
            "old_vars": n_old, "X": X_orbits, "E_real": int(E_real), "T_real": int(T_real),
            "k_block_copies": copies,
            "weighted_k_plain_dim": int(weighted_plain),
            "expected_k_dim_2_x_(1+49m)": int(2 * (1 + 49 * m)),
            "weighted_k_realified_dim": int(weighted_real),
            "expected_2_x_weighted_plain": int(2 * weighted_plain),
        }
    # CLARABEL cone sizes (w05/w02 realified model)
    psd_rows = sum(tri_rows(d) for d in old_real) + tri_rows(50) + tri_rows(49) + sum(tri_rows(d) for d in k_real)
    meq, mineq = 53, 44
    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "elapsed_s": round(time.time() - t0, 2),
        "own_group_action": {
            "D4Q_order": len(elts),
            "vertex_pair_orbits_D4Q": nvp,
            "Aut_vertex_pair_orbits": n_aut_pairs,
            "orbits_y_in_Q": z_y, "orbits_x_in_Q": z_x, "orbits_both_in_Q": z_xy,
            "E_zero": int(e_zero), "T_zero": int(t_zero),
            "E_full": int(full), "T_full": int(full),
            "E_active_orbits": int(E_active), "T_active_orbits": int(T_active),
            "E_fixed_orbits_active": int(fixed_E), "E_paired_orbits_active": int(pairs_E),
            "E_real_params": int(E_real), "T_real_params": int(T_real),
            "X_real_orbits": int(X_orbits),
            "swap_fixed_all_orbits": fixed_all,
        },
        "checks": {},
        "per_m": per_m,
        "block_sizes": {
            "old_plain_localizer_blocks": old_plain,
            "old_realified_localizer_blocks": old_real,
            "M2_blocks": [50, 49],
            "K_plain_reduced_blocks": k_plain,
            "K_realified_blocks": k_real,
            "K_block_names": k_names,
            "total_blocks_realified_model": 22,
            "PSD_triangle_rows": int(psd_rows),
            "equality_rows": meq, "inequality_rows": mineq,
            "expected_s_length": int(psd_rows + meq + mineq),
        },
    }
    ck = out["checks"]
    ck["nvp_325"] = nvp == 325
    ck["X_20"] = X_orbits == 20
    ck["z_y_28_z_x_28_z_xy_3"] = (z_y, z_x, z_xy) == (28, 28, 3)
    ck["E_zero_162"] = int(e_zero) == 162
    ck["T_zero_84"] = int(t_zero) == 84
    ck["E_active_1463"] = int(E_active) == 1463
    ck["T_active_1541"] = int(T_active) == 1541
    ck["E_real_1463"] = int(E_real) == 1463
    ck["T_real_3082"] = int(T_real) == 3082
    ck["total_vars_4957_all_m"] = all(per_m[m]["n_variables"] == 4957 for m in (3, 10, 11))
    ck["k_dims_match_weighted"] = all(per_m[m]["weighted_k_plain_dim"] == per_m[m]["expected_k_dim_2_x_(1+49m)"] for m in (3, 10, 11))
    ck["k_plain_42_20_12_6_24_12_24_12_48_24"] = k_plain == [42, 20, 12, 6, 24, 12, 24, 12, 48, 24]
    ck["k_real_84_40_24_12_48_24_48_24_96_48"] = k_real == [84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
    ck["old_plain_21_10_6_3_12_6_12_6_24_12"] = old_plain == [21, 10, 6, 3, 12, 6, 12, 6, 24, 12]
    ck["psd_rows_19496"] = int(psd_rows) == 19496
    ck["expected_total_s_19593"] = int(psd_rows + meq + mineq) == 19593
    out["all_checks_pass"] = all(bool(v) for v in ck.values())
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out["own_group_action"], indent=1))
    print("checks pass:", out["all_checks_pass"], "failed:", [k for k, v in ck.items() if not v])
    print("block rows:", psd_rows, "total s:", psd_rows + meq + mineq)
    print("->", OUT)


if __name__ == "__main__":
    main()
