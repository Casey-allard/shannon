#!/usr/bin/env python3
"""
Stage 23 Cycle 1 — Wedge A Standalone Zero-Shared-Code Independent Self-Audit.
Independently verifies EVERY Wedge A witness directly in C_7^{box d} (d=5,6,7)
via exhaustive exact all-pairs adjacency checks, independent group-orbit lifts,
mask membership checks, fiber/doubleton/triple anatomy, campaign JSON audits,
and post-cleanup hygiene checks.
"""
import argparse
import glob
import json
import os
import sys
from collections import Counter
import numpy as np

BASE = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1"
FEEDS = f"{BASE}/feeds"

W55555_MAT = np.array([
    [1, 1, 0, 1, 4],
    [1, 3, 6, 6, 0],
    [3, 6, 6, 0, 1],
    [0, 1, 3, 6, 1],
    [1, 0, 1, 3, 1],
], dtype=np.int64)


def verify_indep_c7_exact(pts: np.ndarray, d: int):
    """Exhaustive O(|S|^2) exact independent-set check in C_7^{box d}."""
    assert pts.ndim == 2 and pts.shape[1] == d, f"Bad shape {pts.shape} for d={d}"
    n = pts.shape[0]
    if n == 0:
        return {"n": 0, "dups": 0, "conflicts": 0, "range_ok": True}
    range_ok = bool(np.all((pts >= 0) & (pts < 7)))
    # Uniqueness via base-7 integer encoding
    p7 = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    codes = pts.astype(np.int64) @ p7
    dups = int(n - len(np.unique(codes)))
    # Exact chunked pairwise adjacency check
    pts_i8 = pts.astype(np.int8)
    conflicts_2x = 0
    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        diff = (pts_i8[i0:i1, None, :] - pts_i8[None, :, :]) % 7
        adj = np.all((diff <= 1) | (diff == 6), axis=-1)
        # Subtract diagonal self-matches
        for r in range(i1 - i0):
            adj[r, i0 + r] = False
        conflicts_2x += int(adj.sum())
    assert conflicts_2x % 2 == 0
    return {
        "n": int(n),
        "dups": dups,
        "conflicts": int(conflicts_2x // 2),
        "range_ok": range_ok,
    }


def fiber_anatomy(pts: np.ndarray, d: int):
    """Compute exact per-axis fiber histograms (max fiber, doubletons, triples)."""
    max_fibers = []
    dbl_by_axis = []
    tri_by_axis = []
    for ax in range(d):
        proj_cols = [j for j in range(d) if j != ax]
        p7 = np.array([7 ** (d - 2 - k) for k in range(d - 1)], dtype=np.int64)
        keys = pts[:, proj_cols].astype(np.int64) @ p7
        _, cnts = np.unique(keys, return_counts=True)
        max_fibers.append(int(cnts.max()) if len(cnts) else 0)
        dbl_by_axis.append(int(np.sum(cnts == 2)))
        tri_by_axis.append(int(np.sum(cnts >= 3)))
    return {
        "max_fiber_by_axis": max_fibers,
        "max_fiber_all_axes": max(max_fibers) if max_fibers else 0,
        "zero_triples_all_axes": (max(tri_by_axis) == 0) if tri_by_axis else True,
        "n_doubletons_last_axis": dbl_by_axis[-1] if dbl_by_axis else 0,
        "n_triples_last_axis": tri_by_axis[-1] if tri_by_axis else 0,
        "is_func_last_axis": (max_fibers[-1] <= 1) if max_fibers else True,
        "min_doubletons_any_axis": min(dbl_by_axis) if dbl_by_axis else 0,
    }


def load_txt_coords(path: str, d: int) -> np.ndarray:
    rows = []
    with open(path) as f:
        for line in f:
            toks = line.strip().split()
            if len(toks) == d:
                rows.append([int(x) for x in toks])
    return np.array(rows, dtype=np.int64)


def check_d5_mask(pts: np.ndarray, mask_name: str) -> bool:
    if mask_name == "none":
        return True
    r = (pts @ W55555_MAT.T) % 7
    if mask_name == "W55555":
        bad = (
            np.isin(r[:, 0], [3, 4]) | np.isin(r[:, 1], [2, 3]) |
            np.isin(r[:, 2], [0, 6]) | np.isin(r[:, 3], [2, 3]) |
            np.isin(r[:, 4], [0, 6])
        )
        return not bool(np.any(bad))
    if mask_name == "W66666":
        bad = (r[:, 0] == 3) | (r[:, 1] == 2) | (r[:, 2] == 0) | (r[:, 3] == 2) | (r[:, 4] == 0)
        return not bool(np.any(bad))
    if mask_name == "W66666_alt":
        bad = (r[:, 0] == 4) | (r[:, 1] == 2) | (r[:, 2] == 6) | (r[:, 3] == 3) | (r[:, 4] == 0)
        return not bool(np.any(bad))
    raise ValueError(mask_name)


def lift_orbit_reps(reps: np.ndarray, sym_mode: str) -> np.ndarray:
    """Independently lift d=7 orbit reps under Z7, Z7Z2, or D7Z2 in Z_7^7."""
    imgs = []
    for s in range(7):
        sh = np.roll(reps, -s, axis=1)
        imgs.append(sh)
        if sym_mode in ("Z7Z2", "D7Z2"):
            imgs.append((-sh) % 7)
        if sym_mode == "D7Z2":
            rv = sh[:, ::-1]
            imgs.append(rv)
            imgs.append((-rv) % 7)
    stacked = np.vstack(imgs)
    p7 = np.array([7 ** (6 - k) for k in range(7)], dtype=np.int64)
    codes = stacked @ p7
    _, uniq_idx = np.unique(codes, return_index=True)
    return stacked[np.sort(uniq_idx)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--strict-hygiene", action="store_true",
                    help="Fail if .tmp_work_wa or any ELF/binary/pyc/pycache artifact exists.")
    ap.add_argument("--out", default=f"{BASE}/wa_s23_verify_all_out.json")
    args = ap.parse_args()

    checks = []

    def record(name, ok, detail):
        checks.append({"name": name, "status": "PASS" if ok else "FAIL", **detail})
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)

    # 1. d=5 .txt witnesses
    d5_txts = [
        ("d5_W55555_cold", "witness_wa_s23_d5_W55555_cold.txt", "W55555", 367),
        ("d5_W66666",      "witness_wa_s23_d5_W66666.txt",      "W66666", 367),
        ("d5_W66666_alt",  "witness_wa_s23_d5_W66666_alt.txt",  "W66666_alt", 367),
        ("d5_full_cold",   "witness_wa_s23_d5_full_cold.txt",   "none",   342),
        ("d5_full_mixed",  "witness_wa_s23_d5_full_mixed.txt",  "none",   367),
    ]
    for tag, fn, mname, min_sz in d5_txts:
        p = f"{BASE}/{fn}"
        if not os.path.exists(p):
            record(tag, False, {"error": f"missing {fn}"})
            continue
        pts = load_txt_coords(p, 5)
        chk = verify_indep_c7_exact(pts, 5)
        mask_ok = check_d5_mask(pts, mname)
        fib = fiber_anatomy(pts, 5)
        ok = chk["range_ok"] and chk["dups"] == 0 and chk["conflicts"] == 0 and mask_ok and chk["n"] >= min_sz
        record(tag, ok, {"file": fn, "d": 5, "mask": mname, "mask_ok": mask_ok, **chk, **fib})

    # 2. d=5 circulant feed .json witnesses
    for tag, fn, meta_fn, keep_set in [
        ("d5_z5circ5_top0", "witness_wa_s23_feed_c7_5_z5circ5_top0_14623_3125v.json", "c7_5_z5circ5_top0_14623_3125v.meta.json", [0, 1, 2, 3, 4]),
        ("d5_z5circ6_top0", "witness_wa_s23_feed_c7_5_z5circ6_top0_15543_7776v.json", "c7_5_z5circ6_top0_15543_7776v.meta.json", [0, 1, 2, 3, 4, 5]),
        ("d5_sparse_cyc_00023", "witness_wa_s23_w4_c7_5_sparse_cyc_00023_3125v.json", "c7_5_sparse_cyc_00023_3125v.meta.json", [0, 1, 2, 5, 6]),
        ("d5_sparse_cyc_00203", "witness_wa_s23_w4_c7_5_sparse_cyc_00203_3125v.json", "c7_5_sparse_cyc_00203_3125v.meta.json", [0, 1, 2, 5, 6]),
    ]:
        p = f"{BASE}/{fn}"
        mp = f"{FEEDS}/{meta_fn}"
        if not os.path.exists(p):
            record(tag, False, {"error": f"missing {fn}"})
            continue
        wj = json.load(open(p))
        mj = json.load(open(mp))
        verts = np.array(mj["vertices"], dtype=np.int64)
        ids = np.array(wj["vertex_ids"], dtype=np.int64)
        pts = verts[ids]
        chk = verify_indep_c7_exact(pts, 5)
        row = mj.get("circ_row", mj.get("row"))
        A = np.array([[row[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.int64)
        y = (pts @ A.T) % 7
        box_ok = bool(np.all(np.isin(y, keep_set)))
        ok = (
            chk["range_ok"] and chk["dups"] == 0 and chk["conflicts"] == 0
            and box_ok and chk["n"] == wj["total_weight"] == wj["n_selected"]
        )
        record(tag, ok, {"file": fn, "d": 5, "box_ok": box_ok, "lp_ub": mj["lp_ub"], **chk})

    # 3. d=6 border-relaxed CSR .json witnesses
    for tag, fn, meta_fn in [
        ("d6_WL_x_W556",   "witness_wa_s23_d6_c7_6_WL_x_W556_18750v.json",   "c7_6_WL_x_W556_18750v.meta.json"),
        ("d6_W556_x_W556", "witness_wa_s23_d6_c7_6_W556_x_W556_22500v.json", "c7_6_W556_x_W556_22500v.meta.json"),
        ("d6_WL_x_W566",   "witness_wa_s23_d6_c7_6_WL_x_W566_22500v.json",   "c7_6_WL_x_W566_22500v.meta.json"),
        ("d6_WL_x_W666",   "witness_wa_s23_d6_c7_6_WL_x_W666_27000v.json",   "c7_6_WL_x_W666_27000v.meta.json"),
    ]:
        p = f"{BASE}/{fn}"
        mp = f"{FEEDS}/{meta_fn}"
        wj = json.load(open(p))
        mj = json.load(open(mp))
        VA = np.array(mj["V_A"], dtype=np.int64)
        VB = np.array(mj["V_B"], dtype=np.int64)
        nB = int(mj["nB"])
        ids = np.array(wj["vertex_ids"], dtype=np.int64)
        pts = np.hstack([VA[ids // nB], VB[ids % nB]])
        chk = verify_indep_c7_exact(pts, 6)
        fib = fiber_anatomy(pts, 6)
        ok = (
            chk["range_ok"] and chk["dups"] == 0 and chk["conflicts"] == 0
            and chk["n"] == wj["total_weight"] == wj["n_selected"] and chk["n"] >= 1108
        )
        record(tag, ok, {"file": fn, "d": 6, **chk, **fib})

    # 4. d=6 .txt witnesses
    wl_c73_va = set(map(tuple, json.load(open(f"{FEEDS}/c7_6_WL_x_C7_3_42875v.meta.json"))["V_A"]))
    for tag, fn, check_va, min_sz in [
        ("d6_WL_x_C7_3",      "witness_wa_s23_d6_WL_x_C7_3.txt",      True,  1108),
        ("d6_full_multibasin", "witness_wa_s23_d6_full_multibasin.txt", False, 1109),
    ]:
        p = f"{BASE}/{fn}"
        pts = load_txt_coords(p, 6)
        chk = verify_indep_c7_exact(pts, 6)
        fib = fiber_anatomy(pts, 6)
        mask_ok = all((int(r[0]), int(r[1]), int(r[2])) in wl_c73_va for r in pts) if check_va else True
        ok = chk["range_ok"] and chk["dups"] == 0 and chk["conflicts"] == 0 and mask_ok and chk["n"] >= min_sz
        record(tag, ok, {"file": fn, "d": 6, "mask_ok": mask_ok, **chk, **fib})

    # 5. d=7 orbit-quotient .json witnesses (INDEPENDENT FULL-TORUS C_7^7 LIFT!)
    d7_orbs = [
        ("d7_W57_D7Z2",           "witness_wa_s23_feed_c7_7_W57_D7Z2_3262262.json",        "c7_7_W57_D7Z2_3262262.meta.json",        "D7Z2", True),
        ("d7_W57_Z7Z2",           "witness_wa_s23_feed_c7_7_W57_Z7Z2_3262262.json",        "c7_7_W57_Z7Z2_3262262.meta.json",        "Z7Z2", True),
        ("d7_W57_Z7",             "witness_wa_s23_feed_c7_7_W57_Z7_3262262.json",          "c7_7_W57_Z7_3262262.meta.json",          "Z7",   True),
        ("d7_D7xZ2_full",         "witness_wa_s23_feed_c7_7_D7xZ2_full_12662v.json",       "c7_7_D7xZ2_full_orbits.meta.json",       "D7Z2", False),
        ("d7_W57_Z7Z2_1366000",   "witness_wa_s23_w4_c7_7_W57_sparse_Z7Z2_1366000.json",   "c7_7_W57_sparse_Z7Z2_1366000.meta.json", "Z7Z2", True),
        ("d7_W57_Z7_1366000",     "witness_wa_s23_w4_c7_7_W57_sparse_Z7_1366000.json",     "c7_7_W57_sparse_Z7_1366000.meta.json",   "Z7",   True),
        ("d7_W57_Z7Z2_3160061",   "witness_wa_s23_w4_c7_7_W57_sparse_Z7Z2_3160061.json",   "c7_7_W57_sparse_Z7Z2_3160061.meta.json", "Z7Z2", True),
        ("d7_W57_Z7_3160061",     "witness_wa_s23_w4_c7_7_W57_sparse_Z7_3160061.json",     "c7_7_W57_sparse_Z7_3160061.meta.json",   "Z7",   True),
    ]
    for tag, fn, meta_fn, sym_mode, has_circ in d7_orbs:
        p = f"{BASE}/{fn}"
        mp = f"{FEEDS}/{meta_fn}"
        if not os.path.exists(p):
            record(tag, False, {"error": f"missing {fn}"})
            continue
        wj = json.load(open(p))
        mj = json.load(open(mp))
        reps_all = np.array(mj["rep_x"], dtype=np.int64)
        wts_all = np.array(mj["weights"], dtype=np.int64)
        ids = np.array(wj["vertex_ids"], dtype=np.int64)
        sum_w = int(wts_all[ids].sum())
        lifted = lift_orbit_reps(reps_all[ids], sym_mode)
        chk = verify_indep_c7_exact(lifted, 7)
        box_ok = True
        if has_circ:
            A = np.array(mj["A"], dtype=np.int64)
            keep_K = set(mj["keep_K"])
            y = (lifted @ A.T) % 7
            box_ok = bool(np.all(np.isin(y, list(keep_K))))
        ok = (
            chk["range_ok"] and chk["dups"] == 0 and chk["conflicts"] == 0
            and box_ok and chk["n"] == sum_w == wj["total_weight"]
        )
        record(tag, ok, {
            "file": fn, "d": 7, "sym_mode": sym_mode,
            "n_orbs_selected": int(len(ids)), "sum_weights": sum_w,
            "lifted_size": chk["n"], "box_ok": box_ok,
            "conflicts": chk["conflicts"], "dups": chk["dups"],
        })

    # 6. d=7 .txt witnesses (auto-include every witness_wa_s23_*d7*.txt present!)
    meta_5555 = json.load(open(f"{FEEDS}/c7_7_WL_x_W5555_78125v.meta.json"))
    va_5555 = set(map(tuple, meta_5555["V_A"]))
    vb_5555 = set(map(tuple, meta_5555["V_B"]))
    meta_5566 = json.load(open(f"{FEEDS}/c7_7_WL_x_W5566_112500v.meta.json"))
    va_5566 = set(map(tuple, meta_5566["V_A"]))
    vb_5566 = set(map(tuple, meta_5566["V_B"]))
    meta_1366 = json.load(open(f"{FEEDS}/c7_7_W57_sparse_Z7Z2_1366000.meta.json"))
    A_1366 = np.array(meta_1366["A"], dtype=np.int64)
    keep_1366 = list(meta_1366["keep_K"])

    d7_txt_files = sorted(glob.glob(f"{BASE}/witness_wa_s23_*d7*.txt"))
    if not d7_txt_files:
        record("d7_txt_presence", False, {"error": "no witness_wa_s23_*d7*.txt found"})
    for p in d7_txt_files:
        fn = os.path.basename(p)
        tag = fn.replace("witness_wa_s23_", "").replace(".txt", "")
        pts = load_txt_coords(p, 7)
        chk = verify_indep_c7_exact(pts, 7)
        fib = fiber_anatomy(pts, 7)
        mask_ok = True
        if "WL_x_W5555" in fn or "WLxW5555" in fn:
            mask_ok = all((tuple(r[:3].tolist()) in va_5555 and tuple(r[3:].tolist()) in vb_5555) for r in pts)
        elif "WL_x_W5566" in fn or "WLxW5566" in fn:
            mask_ok = all((tuple(r[:3].tolist()) in va_5566 and tuple(r[3:].tolist()) in vb_5566) for r in pts)
        elif "1366000" in fn:
            y = (pts @ A_1366.T) % 7
            mask_ok = bool(np.all(np.isin(y, keep_1366)))
        fc_ok = True
        if "func_fc1" in fn:
            fc_ok = fib["is_func_last_axis"]
        ok = chk["range_ok"] and chk["dups"] == 0 and chk["conflicts"] == 0 and mask_ok and fc_ok and chk["n"] > 0
        record(tag, ok, {"file": fn, "d": 7, "mask_ok": mask_ok, "fc_ok": fc_ok, **chk, **fib})

    # 7. Campaign result JSONs
    for rfn in (
        "wa_s23_wave_d6_results.json",
        "wa_s23_wave_feeds_results.json",
        "wa_s23_wave_d7_full_results.json",
        "wa_s23_wave4_sparse_results.json",
        "wa_s23_wave4b_supermult_results.json",
    ):
        rp = f"{BASE}/{rfn}"
        if not os.path.exists(rp):
            record(f"json_{rfn}", False, {"error": "missing"})
            continue
        arr = json.load(open(rp))
        bad = [x["name"] for x in arr if x.get("rc") != 0 or "0 conflicts verified" not in x.get("summary", "")]
        record(f"json_{rfn}", len(arr) > 0 and len(bad) == 0, {"n_runs": len(arr), "bad_runs": bad})

    # 8. Hygiene audit
    tmp_exists = os.path.exists(f"{BASE}/.tmp_work_wa")
    bad_files = []
    for root, dirs, files in os.walk(BASE):
        if "__pycache__" in dirs:
            bad_files.append(os.path.join(root, "__pycache__"))
        for f in files:
            fp = os.path.join(root, f)
            if f.endswith((".pyc", ".bin", ".gbin", ".o", ".so")):
                bad_files.append(fp)
            else:
                try:
                    with open(fp, "rb") as fh:
                        if fh.read(4) == b"\x7fELF":
                            bad_files.append(fp)
                except OSError:
                    pass
    hygiene_ok = (not tmp_exists and len(bad_files) == 0) if args.strict_hygiene else True
    record("hygiene_cleanup", hygiene_ok, {
        "strict": args.strict_hygiene,
        "tmp_work_wa_exists": tmp_exists,
        "bad_files": bad_files,
    })

    n_pass = sum(1 for c in checks if c["status"] == "PASS")
    n_fail = sum(1 for c in checks if c["status"] == "FAIL")
    summary = {"n_total": len(checks), "n_pass": n_pass, "n_fail": n_fail, "checks": checks}
    with open(args.out, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n=== AUDIT SUMMARY: {n_pass}/{len(checks)} PASS, {n_fail} FAIL -> {args.out} ===", flush=True)
    sys.exit(0 if n_fail == 0 else 1)


if __name__ == "__main__":
    main()
