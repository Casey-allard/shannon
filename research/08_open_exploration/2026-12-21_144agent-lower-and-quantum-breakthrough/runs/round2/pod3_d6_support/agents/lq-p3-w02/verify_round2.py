#!/usr/bin/env python3
"""Independent verification of Round-2 exact single 2D-slice release outputs.

Checks:
  1. Input d6 M=1120 witness hash/schema/distinctness and exact independence by
     two methods: (a) full big-int closed-neighborhood box bitset (N[x] cap S
     == {x} for every selected x) and (b) full direct cyclic pairwise check.
  2. All 735 slice result rows: exact coverage of 15 pairs x 49 cells, current
     slice size, candidate-allowed count, conflict-edge count recomputed from
     the witness, recorded optimal selection validity/independence/compatibility
     with frozen outside, bit-for-bit solver status agreement, and zero gain.
  3. Kill-record and summary totals consistency.

No new witness >1120 exists (all exact optimum == current), so no new witness
verification is triggered.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import time
from pathlib import Path

import numpy as np

AGENT = "lq-p3-w02"
POD = "pod3_d6_support"
HERE = Path(__file__).resolve().parent
BASE_WITNESS = HERE.parents[1] / "common" / "base" / "witness_d6_M1120.json"
EXPECTED_SHA = "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7"
OFFS4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
ALL_REST = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
FLAT_WEIGHTS = np.array([343, 49, 7, 1], dtype=np.int64)
FLAT6_WEIGHTS = np.array([16807, 2401, 343, 49, 7, 1], dtype=np.int64)
N6 = 7**6


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_digit_boundary_masks():
    nbytes = (N6 + 7) // 8
    zero_bufs = [bytearray(nbytes) for _ in range(6)]
    six_bufs = [bytearray(nbytes) for _ in range(6)]
    for flat in range(N6):
        bi = flat >> 3
        bit = 1 << (flat & 7)
        for i in range(6):
            digit = (flat // int(FLAT6_WEIGHTS[i])) % 7
            if digit == 0:
                zero_bufs[i][bi] |= bit
            elif digit == 6:
                six_bufs[i][bi] |= bit
    return (
        [int.from_bytes(b, "little") for b in zero_bufs],
        [int.from_bytes(b, "little") for b in six_bufs],
    )


DIGIT0_MASKS, DIGIT6_MASKS = build_digit_boundary_masks()
FULL6_MASK = (1 << N6) - 1


def box_bigint_conflict(points, d):
    """Exact full big-int closed-neighborhood box check, d=6.

    S is a Python integer bitset over Z7^6 flattened base-7. For each selected
    point x, build its 3^6-neighborhood mask by cyclic shifts along each of
    the six coordinate axes, then require S & N[x] == {x}.
    """
    if d != 6:
        raise ValueError("box_bigint_conflict implemented for d=6")
    S_buf = bytearray((N6 + 7) // 8)
    point_flats = []
    for p in points:
        f = int(sum(int(p[i]) * int(FLAT6_WEIGHTS[i]) for i in range(6)))
        point_flats.append(f)
        S_buf[f >> 3] |= 1 << (f & 7)
    S = int.from_bytes(S_buf, "little")
    for idx, p in enumerate(points):
        f = point_flats[idx]
        mask = 1 << f
        for i in range(6):
            s = int(FLAT6_WEIGHTS[i])
            zero_src = DIGIT0_MASKS[i]
            six_src = DIGIT6_MASKS[i]
            plus = ((mask & ~six_src) << s) | ((mask & six_src) >> (6 * s))
            minus = ((mask & ~zero_src) >> s) | ((mask & zero_src) << (6 * s))
            mask = (mask | plus | minus) & FULL6_MASK
        inter = S & mask
        if inter != (1 << f):
            others = inter ^ (1 << f)
            if others:
                low = others & -others
                g = low.bit_length() - 1
                return True, [idx, g]
            return True, [idx, None]
    return False, None


def direct_cyclic_full(points, d):
    arr = np.asarray(points, dtype=np.int64)
    M = len(arr)
    pairs = M * (M - 1) // 2
    for i in range(M - 1):
        diff = arr[i + 1 :] - arr[i]
        np.abs(diff, out=diff)
        alt = 7 - diff
        np.minimum(diff, alt, out=diff)
        bad = np.all(diff <= 1, axis=1)
        if bool(bad.any()):
            j = i + 1 + int(np.argmax(bad))
            return True, [i, j], pairs
    return False, None, pairs


def recompute_slice(a, b, va, vb, pts):
    rest = [j for j in range(6) if j not in (a, b)]
    mask = (pts[:, a] == va) & (pts[:, b] == vb)
    cpts = pts[mask]
    out = pts[~mask]
    cur = int(mask.sum())
    da = np.abs(out[:, a] - va)
    da = np.minimum(da, 7 - da)
    db = np.abs(out[:, b] - vb)
    db = np.minimum(db, 7 - db)
    near = out[(da <= 1) & (db <= 1)]
    forbidden = np.zeros(2401, dtype=bool)
    if len(near):
        bases = near[:, rest].astype(np.int64)
        nbr = ((bases[:, None, :] + OFFS4[None, :, :]) % 7).reshape(-1, 4)
        flats = nbr @ FLAT_WEIGHTS
        forbidden[flats] = True
    allowed_flat = np.nonzero(~forbidden)[0].astype(np.int64)
    coords = ALL_REST[allowed_flat]
    n = len(allowed_flat)
    if n:
        diff = np.abs(coords[:, None, :] - coords[None, :, :])
        dc = np.minimum(diff, 7 - diff)
        conf = np.all(dc <= 1, axis=2)
        np.fill_diagonal(conf, False)
        edges = int(conf.sum() // 2)
    else:
        edges = 0
    return rest, cur, cpts, out, n, edges, allowed_flat


def main():
    t0 = time.time()
    stat = BASE_WITNESS.stat()
    sha = sha256_file(BASE_WITNESS)
    if sha != EXPECTED_SHA:
        raise AssertionError(("base sha mismatch", sha))
    with BASE_WITNESS.open("r", encoding="utf-8") as f:
        obj = json.load(f)
    pts = np.array(obj["points"], dtype=np.int64)
    base_check = {
        "path": "../../common/base/witness_d6_M1120.json",
        "sha256": sha,
        "sha256_matches_expected": sha == EXPECTED_SHA,
        "witness_id": obj["witness_id"],
        "kind": obj["kind"],
        "d": obj["d"],
        "claimed_M": obj["claimed_M"],
        "len_points": len(pts),
        "all_distinct": len(set(map(tuple, pts.tolist()))) == len(pts),
        "coords_integer_0_6": bool(np.all((pts >= 0) & (pts <= 6))),
    }
    t1 = time.time()
    box_conf, box_pair = box_bigint_conflict(pts, 6)
    base_check["box_bigint_full"] = {
        "label": "full exact center big-int box bitset check N[x] cap S == {x}",
        "conflict": box_conf,
        "pair": box_pair,
        "elapsed_sec": round(time.time() - t1, 6),
    }
    t2 = time.time()
    pair_conf, pair_pair, pairs = direct_cyclic_full(pts, 6)
    base_check["direct_cyclic_full"] = {
        "label": "full exact direct cyclic pairwise check",
        "conflict": pair_conf,
        "pair": pair_pair,
        "pairs_tested": pairs,
        "elapsed_sec": round(time.time() - t2, 6),
    }
    base_check["both_methods_zero_conflict"] = (not box_conf) and (not pair_conf)
    print(
        f"BASE box_conflict={box_conf} direct_conflict={pair_conf} pairs={pairs}",
        flush=True,
    )

    with (HERE / "slice_release_results.json").open("r", encoding="utf-8") as f:
        res = json.load(f)
    rows = res["results"]
    errors = []
    if len(rows) != 735:
        errors.append(f"row count {len(rows)} != 735")
    seen = set()
    pair_sum = {}
    for row in rows:
        a, b = row["pair"]
        va, vb = row["cell"]
        key = (a, b, va, vb)
        if key in seen:
            errors.append(f"duplicate slice {key}")
        seen.add(key)
        rest, cur, cpts, out, n, edges, allowed_flat = recompute_slice(a, b, va, vb, pts)
        if row["rest_coordinates"] != rest:
            errors.append(f"{key} rest_coordinates mismatch")
        if row["current_slice_size"] != cur:
            errors.append(f"{key} current_slice_size mismatch {row['current_slice_size']} vs {cur}")
        if row["candidate_allowed_count"] != n:
            errors.append(f"{key} candidate_allowed_count mismatch {row['candidate_allowed_count']} vs {n}")
        if row["conflict_edge_count"] != edges:
            errors.append(f"{key} conflict_edge_count mismatch {row['conflict_edge_count']} vs {edges}")
        opt = row["bitset_bnb_opt"]
        if row["highs_milp_status"] != 0:
            errors.append(f"{key} HiGHS status {row['highs_milp_status']}")
        if row["highs_milp_opt"] != opt:
            errors.append(f"{key} HiGHS opt mismatch")
        if row["solvers_agree"] is not True:
            errors.append(f"{key} solvers_agree false")
        if opt != cur or row["gain"] != 0 or row["improved"] is not False:
            errors.append(f"{key} expected opt==cur zero gain, got opt={opt} cur={cur} gain={row['gain']}")
        sel = row["bitset_bnb_selected_rest_coords"]
        if len(sel) != opt or len(sel) != cur:
            errors.append(f"{key} selected count mismatch")
        sel_arr = np.array(sel, dtype=np.int64) if sel else np.zeros((0, 4), dtype=np.int64)
        if len(sel_arr):
            if sel_arr.shape[1] != 4 or np.any((sel_arr < 0) | (sel_arr > 6)):
                errors.append(f"{key} selected coords invalid")
            # selected vertices must be inside recomputed allowed set
            sel_flat = sel_arr @ FLAT_WEIGHTS
            allowed_set = set(int(x) for x in allowed_flat.tolist())
            if any(int(x) not in allowed_set for x in sel_flat):
                errors.append(f"{key} selected point not allowed")
            # selected must be independent in the four rest coordinates
            if len(sel_arr) > 1:
                diff = np.abs(sel_arr[:, None, :] - sel_arr[None, :, :])
                dc = np.minimum(diff, 7 - diff)
                conf = np.all(dc <= 1, axis=2)
                np.fill_diagonal(conf, False)
                if bool(conf.any()):
                    errors.append(f"{key} selected rest coords have conflict")
            # selected full points must be compatible with frozen outside
            repl = np.zeros((len(sel_arr), 6), dtype=np.int64)
            repl[:, a] = va
            repl[:, b] = vb
            for k, axis in enumerate(rest):
                repl[:, axis] = sel_arr[:, k]
            if len(out):
                diff = np.abs(out[:, None, :] - repl[None, :, :])
                dc = np.minimum(diff, 7 - diff)
                conf = np.all(dc <= 1, axis=2)
                if bool(conf.any()):
                    errors.append(f"{key} selected point conflicts with frozen outside")
        pair_sum[(a, b)] = pair_sum.get((a, b), 0) + cur
    expected_keys = {
        (a, b, va, vb)
        for a in range(6)
        for b in range(a + 1, 6)
        for va in range(7)
        for vb in range(7)
    }
    if seen != expected_keys:
        errors.append(f"slice coverage mismatch missing={len(expected_keys-seen)} extra={len(seen-expected_keys)}")
    for p, s in pair_sum.items():
        if s != 1120:
            errors.append(f"pair {p} current total {s} != 1120")
    if res["slice_count"] != 735 or res["total_current_slice_sizes"] != 16800:
        errors.append("summary count/total mismatch")
    if res["total_opt"] != 16800 or res["total_gain_sum"] != 0 or res["max_slice_gain"] != 0:
        errors.append("summary opt/gain mismatch")
    if res["improved_slice_count"] != 0 or res["any_improvement"] is not False:
        errors.append("summary says improvement")
    if res["all_slices_solved_exactly"] is not True or res["all_solvers_agree"] is not True:
        errors.append("summary exact/agree not true")

    with (HERE / "slice_release_kill_record.json").open("r", encoding="utf-8") as f:
        kill = json.load(f)
    kill_ok = (
        kill["slice_count"] == 735
        and kill["all_solvers_agree"] is True
        and kill["improved_slices"] == 0
        and kill["max_gain"] == 0
        and kill["current_M_per_coordinate_pair"] == 1120
        and kill["opt_M_per_coordinate_pair"] == 1120
        and kill["total_current_slice_sizes_over_all_735_slices"] == 16800
        and kill["total_opt_over_all_735_slices"] == 16800
    )
    if not kill_ok:
        errors.append("kill record fields mismatch")

    all_ok = bool(base_check["both_methods_zero_conflict"] and not errors and kill_ok)
    report = {
        "schema": "lq-p3-w02-round2-verification-report-v1",
        "agent": AGENT,
        "pod": POD,
        "all_ok": all_ok,
        "elapsed_sec": round(time.time() - t0, 3),
        "base_witness": base_check,
        "slice_release_audit": {
            "rows_checked": len(rows),
            "pairs": 15,
            "cells_per_pair": 49,
            "coverage_exact": seen == expected_keys,
            "all_opt_equals_current": not any(r["gain"] for r in rows),
            "errors": errors,
            "kill_record_ok": kill_ok,
            "solver_evidence": "Every one of the 735 rows was solved in the main run by both exact Python bitset branch-and-bound and exact HiGHS MILP (status 0); both optima agree in every row; selected optima are re-audited here for validity/compatibility.",
        },
        "witness_search_outcome": {
            "new_witness_gt_1120": False,
            "max_gain": 0,
            "note": "No witness JSON was produced because no single 2D slice has positive gain.",
        },
    }
    with (HERE / "round2_verification_report.json").open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
    print("ROUND2_VERIFY_OK" if all_ok else "ROUND2_VERIFY_FAILED", flush=True)
    if errors:
        print("ERRORS", errors[:20], flush=True)
    print(f"elapsed={time.time()-t0:.2f}s", flush=True)
    if not all_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
