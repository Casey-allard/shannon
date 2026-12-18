#!/usr/bin/env python3
"""
Stage 23 Cycle 2 — Wedge A Standalone Zero-Shared-Code Independent Self-Audit.
Independently verifies EVERY Stage 23 Cycle 2 Wedge A witness from first principles:
  - d=7 C_7^7/Z_7 & W_{6^7}/Z_7 witnesses: independent Z_7 orbit lift + exhaustive O(|S|^2) exact
    conflict check directly in C_7^{box 7} + exact circulant mask check + fiber & chiral (-I) anatomy.
  - d=7 coherent (1,3,6) .qgraph feed witnesses: independent Z_7 / Z_7xZ_2 orbit lift + exhaustive
    exact conflict check directly in C_7^{box 7} + exact keep_K box check.
  - d=8 strong-product quotient witnesses (all 16 runs across Waves 2, 2B, 2C): independent exact
    factor-product verification (wA[a]*wB[b] sum == total_weight, 0 duplicates, exhaustive O(|S|^2)
    zero conflicts in (A [box] B)) + direct C_7^5 W_{55555} coordinate check for hybrid unq runs.
  - Target 3 C_7^5/Z_5 GPU hunt & CP-SAT report integrity + all 6 campaign JSONs + strict cleanup hygiene.
"""
import argparse
import glob
import json
import os
import sys
import numpy as np

BASE  = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
FEEDS = f"{BASE}/feeds"

W55555_MAT = np.array([
    [1, 1, 0, 1, 4],
    [1, 3, 6, 6, 0],
    [3, 6, 6, 0, 1],
    [0, 1, 3, 6, 1],
    [1, 0, 1, 3, 1],
], dtype=np.int64)


def verify_indep_c7_exact(pts: np.ndarray, d: int):
    assert pts.ndim == 2 and pts.shape[1] == d
    n = pts.shape[0]
    if n == 0:
        return {"n": 0, "dups": 0, "conflicts": 0, "range_ok": True}
    range_ok = bool(np.all((pts >= 0) & (pts < 7)))
    p7 = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    codes = pts.astype(np.int64) @ p7
    dups = int(n - len(np.unique(codes)))
    pts_i8 = pts.astype(np.int8)
    conf2 = 0
    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        diff = (pts_i8[i0:i1, None, :] - pts_i8[None, :, :]) % 7
        adj = np.all((diff <= 1) | (diff == 6), axis=-1)
        for r in range(i1 - i0):
            adj[r, i0 + r] = False
        conf2 += int(adj.sum())
    assert conf2 % 2 == 0
    return {"n": int(n), "dups": dups, "conflicts": int(conf2 // 2), "range_ok": range_ok}


def lift_d7_reps(reps: np.ndarray, sym_mode: str) -> np.ndarray:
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
    _, uidx = np.unique(stacked @ p7, return_index=True)
    return stacked[np.sort(uidx)]


def d7_chiral_and_fiber_stats(pts: np.ndarray):
    p7 = np.array([7 ** (6 - k) for k in range(7)], dtype=np.int64)
    c_set = set((pts @ p7).tolist())
    neg_ov = int(sum(1 for c in (((-pts) % 7) @ p7).tolist() if c in c_set))
    p6 = np.array([7 ** (5 - k) for k in range(6)], dtype=np.int64)
    mf, dbl, tri = [], [], []
    for ax in range(7):
        cols = [j for j in range(7) if j != ax]
        _, cnts = np.unique(pts[:, cols] @ p6, return_counts=True)
        mf.append(int(cnts.max()))
        dbl.append(int((cnts == 2).sum()))
        tri.append(int((cnts >= 3).sum()))
    return {
        "neg_I_overlap": neg_ov,
        "max_fiber_all_axes": max(mf),
        "zero_triples_all_axes": (max(tri) == 0),
        "dbl_by_axis": dbl,
    }


def circ_mat_7(row):
    return np.array([[row[(j - i) % 7] for j in range(7)] for i in range(7)], dtype=np.int64)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--strict-hygiene", action="store_true")
    ap.add_argument("--out", default=f"{BASE}/wa_s23c2_verify_all_out.json")
    args = ap.parse_args()

    checks = []

    def record(name, ok, detail):
        checks.append({"name": name, "status": "PASS" if ok else "FAIL", **detail})
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)

    # 1. All d=7 Z_7 zero-CSR witnesses (full C_7^7/Z_7 + W_{6^7}/Z_7): .json + .txt paired!
    z7_prefixes = sorted(
        p[:-5] for p in glob.glob(f"{BASE}/witness_wa_s23c2_*.json")
        if os.path.exists(p[:-5] + ".txt")
    )
    if not z7_prefixes:
        record("d7_z7_presence", False, {"error": "no paired d=7 Z_7 witnesses found"})

    mask_rows = {
        "W67_coh_Z7_1366000": ([1, 3, 6, 6, 0, 0, 0], [1, 2, 3, 4, 5, 6]),
        "W67_coh_Z7_1360000": ([1, 3, 6, 0, 0, 0, 0], [1, 2, 3, 4, 5, 6]),
        "W67_6136000_Z7":     ([6, 1, 3, 6, 0, 0, 0], [1, 2, 3, 4, 5, 6]),
    }
    for pref in z7_prefixes:
        tag = os.path.basename(pref).replace("witness_wa_s23c2_", "")
        wj = json.load(open(pref + ".json"))
        reps = np.array(wj["rep_x"], dtype=np.int64)
        wts = np.array(wj["weights"], dtype=np.int64)
        lifted = lift_d7_reps(reps, "Z7")
        pts_txt = np.loadtxt(pref + ".txt", dtype=np.int64)
        chk = verify_indep_c7_exact(lifted, 7)
        # Check exact equality between lifted reps and .txt file!
        p7 = np.array([7 ** (6 - k) for k in range(7)], dtype=np.int64)
        txt_match = np.array_equal(np.sort(lifted @ p7), np.sort(pts_txt @ p7))
        box_ok = True
        for mk, (row, keep_set) in mask_rows.items():
            if mk in tag:
                A = circ_mat_7(row)
                box_ok = bool(np.all(np.isin((lifted @ A.T) % 7, keep_set)))
        stats = d7_chiral_and_fiber_stats(lifted)
        ok = (
            chk["range_ok"] and chk["dups"] == 0 and chk["conflicts"] == 0
            and chk["n"] == int(wts.sum()) == int(wj["total_weight"]) == len(pts_txt)
            and txt_match and box_ok
        )
        record(f"d7_z7_{tag}", ok, {
            "n_orbs": int(len(reps)), "lifted_W": chk["n"], "conflicts": chk["conflicts"],
            "txt_match": txt_match, "box_ok": box_ok, **stats,
        })

    # 1b. Standalone full-torus d=7 .txt witness (non-Z_7 cross-basin mix)
    mix_p = f"{BASE}/witness_wa_s23c2_w4d_d7_full_mix3564_3426_3686.txt"
    if os.path.exists(mix_p):
        pts_m = np.loadtxt(mix_p, dtype=np.int64)
        chk_m = verify_indep_c7_exact(pts_m, 7)
        stats_m = d7_chiral_and_fiber_stats(pts_m)
        ok_m = chk_m["range_ok"] and chk_m["dups"] == 0 and chk_m["conflicts"] == 0 and chk_m["n"] >= 3686
        record("d7_full_mix3564_3426_3686", ok_m, {**chk_m, **stats_m})

    # 2. All 10 d=7 coherent (1,3,6) .qgraph feed witnesses
    d7_feed_jsons = sorted(glob.glob(f"{BASE}/witness_wa_s23c2_d7_c7_7_W*.json"))
    d7_feed_jsons = [p for p in d7_feed_jsons if not os.path.exists(p[:-5] + ".txt")]
    for p in d7_feed_jsons:
        fn = os.path.basename(p)
        feed_nm = fn.replace("witness_wa_s23c2_d7_", "").replace(".json", "")
        mp = f"{FEEDS}/{feed_nm}.meta.json"
        wj = json.load(open(p))
        mj = json.load(open(mp))
        reps_all = np.array(mj["rep_x"], dtype=np.int64)
        wts_all = np.array(mj["weights"], dtype=np.int64)
        ids = np.array(wj["vertex_ids"], dtype=np.int64)
        sum_w = int(wts_all[ids].sum())
        lifted = lift_d7_reps(reps_all[ids], mj["sym_mode"])
        chk = verify_indep_c7_exact(lifted, 7)
        A = np.array(mj["A"], dtype=np.int64)
        box_ok = bool(np.all(np.isin((lifted @ A.T) % 7, mj["keep_K"])))
        ok = (
            chk["range_ok"] and chk["dups"] == 0 and chk["conflicts"] == 0
            and box_ok and chk["n"] == sum_w == int(wj["total_weight"])
        )
        record(f"d7_feed_{feed_nm}", ok, {
            "sym_mode": mj["sym_mode"], "n_orbs": int(len(ids)),
            "lifted_W": chk["n"], "conflicts": chk["conflicts"], "box_ok": box_ok,
        })

    # 3. All d=8 strong-product quotient witnesses (Waves 2, 2B, 2C — 16 runs!)
    # Preload factor specs cleanly
    meta_cache = {}
    def get_d8_factor_spec(feed_nm):
        if feed_nm in meta_cache:
            return meta_cache[feed_nm]
        if feed_nm == "c7_8_WLxC75_Z3xZ5":
            mA = json.load(open(f"{FEEDS}/c7_8_WLxW66666_Z3xZ5.meta.json"))
            mB = json.load(open(f"{FEEDS}/c7_8_WLxC75_Z6xZ5.meta.json"))
            spec = (mA["weights_A"], mA["adj_A"], mB["weights_B"], mB["adj_B"], None)
        elif feed_nm.endswith("_unq"):
            m = json.load(open(f"{FEEDS}/{feed_nm}.meta.json"))
            mA_src = json.load(open(f"{FEEDS}/c7_8_WLxC75_Z6xZ5.meta.json" if "Z6" in feed_nm else f"{FEEDS}/c7_8_WLxW66666_Z3xZ5.meta.json"))
            V5 = np.array(m["V_B"], dtype=np.int64)
            # Independently verify all 3,125 V_B points lie in W_{55555}!
            r = (V5 @ W55555_MAT.T) % 7
            bad = np.isin(r[:, 0], [3, 4]) | np.isin(r[:, 1], [2, 3]) | np.isin(r[:, 2], [0, 6]) | np.isin(r[:, 3], [2, 3]) | np.isin(r[:, 4], [0, 6])
            assert not np.any(bad) and len(V5) == 3125
            spec = (m["weights_A"], mA_src["adj_A"], [1] * 3125, None, V5.astype(np.int8))
        else:
            m = json.load(open(f"{FEEDS}/{feed_nm}.meta.json"))
            spec = (m["weights_A"], m["adj_A"], m["weights_B"], m["adj_B"], None)
        meta_cache[feed_nm] = spec
        return spec

    d8_jsons = sorted(glob.glob(f"{BASE}/witness_wa_s23c2_d8_*.json"))
    for p in d8_jsons:
        fn = os.path.basename(p)
        # Extract feed name
        core = fn.replace("witness_wa_s23c2_d8_", "").replace(".json", "")
        mode = "seeded" if core.endswith("_seeded") else "cold"
        feed_nm = core[:-(len(mode) + 1)]
        if not feed_nm.startswith("c7_8_"):
            feed_nm = "c7_8_" + feed_nm
        wj = json.load(open(p))
        wA, adjA, wB, adjB, V5_i8 = get_d8_factor_spec(feed_nm)
        nA, nB = len(wA), len(wB)
        ids = np.array(wj["vertex_ids"], dtype=np.int64)
        dups = int(len(ids) - len(np.unique(ids)))
        a_arr = ids // nB
        b_arr = ids % nB
        sum_w = int(sum(wA[int(a)] * wB[int(b)] for a, b in zip(a_arr, b_arr)))

        # Build exact closed adjacency matrix for A (nA <= 43)
        cA = np.eye(nA, dtype=np.bool_)
        for i, nbs in enumerate(adjA):
            for j in nbs:
                cA[i, j] = True
                cA[j, i] = True
        # Exhaustive exact all-pairs conflict check in (A [box] B)!
        if V5_i8 is not None:
            ptsB = V5_i8[b_arr]
            conf2 = 0
            for i0 in range(0, len(ids), 256):
                i1 = min(len(ids), i0 + 256)
                a_close = cA[a_arr[i0:i1][:, None], a_arr[None, :]]
                diff = (ptsB[i0:i1, None, :] - ptsB[None, :, :]) % 7
                b_close = np.all((diff <= 1) | (diff == 6), axis=-1)
                both = a_close & b_close
                for r_i in range(i1 - i0):
                    both[r_i, i0 + r_i] = False
                conf2 += int(both.sum())
            conflicts = conf2 // 2
        else:
            cB = np.eye(nB, dtype=np.bool_)
            for i, nbs in enumerate(adjB):
                for j in nbs:
                    cB[i, j] = True
                    cB[j, i] = True
            a_close = cA[a_arr[:, None], a_arr[None, :]]
            b_close = cB[b_arr[:, None], b_arr[None, :]]
            both = a_close & b_close
            np.fill_diagonal(both, False)
            conflicts = int(both.sum()) // 2

        ok = (
            dups == 0 and conflicts == 0
            and sum_w == int(wj["total_weight"])
            and len(ids) == int(wj["n_selected"])
        )
        record(f"d8_{feed_nm}_{mode}", ok, {
            "nA": nA, "nB": nB, "n_orbs": int(len(ids)),
            "total_W": sum_w, "dups": dups, "conflicts": conflicts,
        })

    # 4. Target 3 C_7^5/Z_5 GPU hunt report check
    h5 = json.load(open(f"{BASE}/wa_s23c2_d5_z5_gpu_hunt_results.json"))
    pos = next((x for x in h5["strata"] if x["tag"] == "posctrl_03"), None)
    ok_h5 = (
        pos is not None and pos["best_W"] == 367 and pos["in_ref56"] is True
        and len(h5["strata"]) == 4 and len(h5["pair03_blocked_trials"]) == 16
        and all(t["best_W"] <= 362 for t in h5["pair03_blocked_trials"])
    )
    record("d5_Z5_distinct367_hunt", ok_h5, {
        "posctrl_W": pos["best_W"] if pos else None,
        "posctrl_sec": pos["sec"] if pos else None,
        "strata_W": {x["tag"]: x["best_W"] for x in h5["strata"]},
        "blocked16_max_W": max(t["best_W"] for t in h5["pair03_blocked_trials"]),
        "distinct_found": len(h5["distinct_367_found"]),
    })

    # 5. All 6 campaign result JSONs
    for rfn in (
        "wa_s23c2_wave1_c77_z7_results.json",
        "wa_s23c2_wave2_d8_results.json",
        "wa_s23c2_wave2b_strongprod_results.json",
        "wa_s23c2_wave2c_d8_unq_results.json",
        "wa_s23c2_wave3_d7_coherent_results.json",
        "wa_s23c2_wave4_d7_grand_finale_results.json",
    ):
        rp = f"{BASE}/{rfn}"
        if not os.path.exists(rp):
            record(f"json_{rfn}", False, {"error": "missing"})
            continue
        arr = json.load(open(rp))
        bad = [x["name"] for x in arr if x.get("rc") != 0 or "0 conflicts verified" not in x.get("summary", "")]
        record(f"json_{rfn}", len(arr) > 0 and len(bad) == 0, {"n_runs": len(arr), "bad_runs": bad})

    # 6. Strict hygiene check
    tmp_exists = os.path.exists(f"{BASE}/.tmp_work_wa")
    bad_files = []
    for root, dirs, files in os.walk(BASE):
        if "__pycache__" in dirs:
            bad_files.append(os.path.join(root, "__pycache__"))
        for f in files:
            fp = os.path.join(root, f)
            if f.endswith((".pyc", ".bin", ".gbin", ".o", ".so", ".spgraph")):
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
