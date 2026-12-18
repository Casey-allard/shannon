#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge A Standalone Zero-Shared-Code Independent Self-Audit.
Verifies all Cycle 2 primal witnesses, fiber/waveguide constraints, exact 6D FFT (Delta_1, Delta_2),
exact C_5 / QRHO5 / Paley(13) lifts, campaign JSON integrity, and workspace hygiene.
Imports ZERO code from any Wedge A/B/C/D modules.
"""
import glob, itertools, json, math, os, subprocess, sys, time
from collections import Counter
import numpy as np

BASE = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
FEEDS = f"{BASE}/feeds"

def c7_close_pt(p, q):
    return all((a - b) % 7 in (0, 1, 6) for a, b in zip(p, q))

def eval_c5_quad(c):
    return max(c[k]*c[k] + (c[(k+1)%5]+c[(k+4)%5])*(c[(k+2)%5]+c[(k+3)%5]) for k in range(5))

def eval_c5_bilin(c, b):
    return max(sum(c[h]*b[(r*h+s)%5] for h in range(5)) for r in (2, 3) for s in range(5))

def eval_p13_quad(c):
    return max(sum(c[h]*c[(2*h+s)%13] for h in range(13)) for s in range(13))

def verify_c7_pow_fast(pts, d):
    assert len(pts) == len(set(pts)), f"Duplicate vertices in d={d} witness!"
    for p in pts:
        assert len(p) == d and all(0 <= x < 7 for x in p), f"Bad tuple {p}"
    occ = set(pts)
    deltas = list(itertools.product((-1, 0, 1), repeat=d))
    z = (0,) * d
    for p in pts:
        for dv in deltas:
            if dv == z:
                continue
            q = tuple((p[i] + dv[i]) % 7 for i in range(d))
            if q in occ:
                raise AssertionError(f"Conflict in C_7^{d}: {p} ~ {q}")
    return True

def fft_delta_d6(pts):
    arr = np.zeros((7,)*6, dtype=np.float64)
    for p in pts:
        arr[p] = 1.0
    M = float(len(pts))
    F2 = np.abs(np.fft.fftn(arr))**2
    # Exact 1D Lovasz eigenvalue weights on Z_7: w*(0)=1, w*(+-3)=0 (in B_1={0,3,4}), others positive!
    # Standard Delta_1 = (1/M^2) sum_{k with 1 coord not in {0,3,4}} |F(k)|^2, Delta_2 = 2 coords not in {0,3,4}
    # Match Cycle 1 wa_verify_all.py exact definition: sum_{hamming_out_B(k)==r} |F(k)|^2 / M^2
    idx = np.indices((7,)*6)
    out_B = ~np.isin(idx, [0, 3, 4])
    n_out = np.sum(out_B, axis=0)
    d1 = float(np.sum(F2[n_out == 1]) / (M * M))
    d2 = float(np.sum(F2[n_out == 2]) / (M * M))
    return round(d1, 3), round(d2, 3)

def verify_c5_c7d(verts, d):
    # verts: list of (h, tuple_d)
    assert len(verts) == len(set((h, tuple(p)) for h, p in verts)), "Duplicate C5xC7d verts!"
    by_h = [[] for _ in range(5)]
    for h, p in verts:
        assert 0 <= h < 5 and len(p) == d and all(0 <= x < 7 for x in p)
        by_h[h].append(tuple(p))
    for h in range(5):
        pts = by_h[h]
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                if c7_close_pt(pts[i], pts[j]):
                    raise AssertionError(f"Intra-slice conflict h={h}: {pts[i]} ~ {pts[j]}")
        pts2 = by_h[(h + 1) % 5]
        for p in pts:
            for q in pts2:
                if c7_close_pt(p, q):
                    raise AssertionError(f"Cross-slice conflict {h}->{h+1}: {p} ~ {q}")
    return [len(by_h[h]) for h in range(5)]

def verify_qrho5(pts):
    pts = [tuple(p) for p in pts]
    assert len(pts) == len(set(pts)), "Duplicate QRHO5 verts!"
    for p in pts:
        assert len(p) == 5 and all(0 <= x < 7 for x in p)
        # Valid orbit: p not close to rho(p)
        rp = p[1:] + p[:1]
        assert not c7_close_pt(p, rp), f"Invalid self-adjacent QRHO5 orbit {p}!"
    # Lift to C_5 x C_7^5 and verify 0 conflicts in full C_5 x C_7^5!
    lifted = []
    for p in pts:
        cur = p
        for h in range(5):
            lifted.append((h, cur))
            cur = cur[1:] + cur[:1]
    hc = verify_c5_c7d(lifted, 5)
    assert hc == [len(pts)] * 5
    return len(pts), 5 * len(pts) * len(pts)

def verify_paley13_c7d(verts, d):
    qr13 = {0, 1, 3, 4, 9, 10, 12}
    assert len(verts) == len(set((h, tuple(p)) for h, p in verts)), "Duplicate P13 verts!"
    by_h = [[] for _ in range(13)]
    for h, p in verts:
        assert 0 <= h < 13 and len(p) == d and all(0 <= x < 7 for x in p)
        by_h[h].append(tuple(p))
    for h1 in range(13):
        for h2 in range(h1, 13):
            if (h2 - h1) % 13 not in qr13:
                continue
            pts1, pts2 = by_h[h1], by_h[h2]
            if h1 == h2:
                for i in range(len(pts1)):
                    for j in range(i + 1, len(pts1)):
                        if c7_close_pt(pts1[i], pts1[j]):
                            raise AssertionError(f"P13 intra conflict h={h1}")
            else:
                for p in pts1:
                    for q in pts2:
                        if c7_close_pt(p, q):
                            raise AssertionError(f"P13 cross conflict {h1},{h2}")
    return [len(by_h[h]) for h in range(13)]

def test_1_torus_witnesses():
    b5_w = [359, 8, 341, 26, 8]
    s15_w = [46990439, 2504616, 41253285, 8180458, 2504616]
    checked = {}
    # QRHO5 witnesses
    for fn in ["witness_wa_c2_qrho5.json", "witness_wa_c2_qrho5_aligned.json", "witness_wa_c2_qrho5_from148.json"]:
        p = f"{BASE}/{fn}"
        if not os.path.exists(p): continue
        d = json.load(open(p))
        m, q10 = verify_qrho5(d["vertices"])
        assert m == d["size"] and q10 == d["quad_lift_d10"]
        checked[fn] = {"m": m, "5m": 5*m, "Q10": q10}
    # C_5 x C_7^d witnesses
    c5_files = [
        "witness_wa_c2_c5_c7_3_size.json",
        "witness_wa_c2_W4.2_C5_d3_size.json",
        "witness_wa_c2_W4.3_C5_d3_quad.json",
        "witness_wa_c2_W4.4_C5_d3_baseR5.json",
        "witness_wa_c2_W4.5_C5_d3_s15.json",
        "witness_wa_c2_W4.6_C5_d4_size.json",
        "witness_wa_c2_W4.7_C5_d4_quad.json",
        "witness_wa_c2_W4.8_C5_d4_baseR5.json",
        "witness_wa_c2_W4.9_C5_d4_s15.json",
        "witness_wa_c2_C5_d5_size_cold.json",
        "witness_wa_c2_C5_d5_quad_baseR5.json",
        "witness_wa_c2_C5_d5_baseR5.json",
        "witness_wa_c2_C5_d5_size_from759.json",
    ]
    for fn in c5_files:
        p = f"{BASE}/{fn}"
        if not os.path.exists(p): continue
        d = json.load(open(p))
        hc = verify_c5_c7d(d["vertices"], d["d"])
        assert sum(hc) == d["size"] and hc == d["h_counts"]
        q = eval_c5_quad(hc)
        b5 = eval_c5_bilin(hc, b5_w)
        s15 = eval_c5_bilin(hc, s15_w)
        checked[fn] = {"d": d["d"], "size": sum(hc), "h": hc, "Q": q, "b5": b5, "s15": s15}
    # Paley(13) witnesses
    for fn in ["witness_wa_c2_P13_d3.json", "witness_wa_c2_P13_d4.json"]:
        p = f"{BASE}/{fn}"
        if not os.path.exists(p): continue
        d = json.load(open(p))
        hc = verify_paley13_c7d(d["vertices"], d["d"])
        assert sum(hc) == d["size"]
        checked[fn] = {"d": d["d"], "size": sum(hc), "Q": eval_p13_quad(hc)}
    assert len(checked) >= 14
    return checked

def test_2_sheared_box_c5_collapse():
    out = {}
    for fn, meta_fn, d_base, exp_sz in [
        ("witness_wa_c2_c5_W5566.json", "c5_x_W_5566_900v_4500v.meta.json", 4, 216),
        ("witness_wa_c2_c5_W55555.json", "c5_x_W55555_15625v.meta.json", 5, 734),
    ]:
        w = json.load(open(f"{BASE}/{fn}"))
        meta = json.load(open(f"{FEEDS}/{meta_fn}"))
        nb = meta["n_base"]
        bverts = meta["base_vertices"]
        lifted = [(vid // nb, tuple(bverts[vid % nb])) for vid in w["vertex_ids"]]
        hc = verify_c5_c7d(lifted, d_base)
        assert sum(hc) == exp_sz == w["size"]
        out[fn] = {"size": sum(hc), "h_counts": hc, "Q": eval_c5_quad(hc)}
    return out

def test_3_d6_witnesses():
    out = {}
    # 1. Verify WLxWL Z3diag JSON -> lifted 1,107 txt
    m_z3 = json.load(open(f"{FEEDS}/c7_6_WL_x_WL_Z3diag_5193v.meta.json"))
    w_z3 = json.load(open(f"{BASE}/witness_wa_c2_d6_WLxWL_Z3diag.json"))
    pts_z3 = [tuple(p) for oid in w_z3["orbit_ids"] for p in m_z3["orbits"][oid]]
    assert len(pts_z3) == 1107 == w_z3["total_weight"]
    verify_c7_pow_fast(pts_z3, 6)

    # 2. Verify WLxWL Z3xZ3 JSON (1,095)
    m_z9 = json.load(open(f"{FEEDS}/c7_6_WL_x_WL_Z3xZ3_1849v.meta.json"))
    w_z9 = json.load(open(f"{BASE}/witness_wa_c2_d6_WLxWL_Z3xZ3.json"))
    pts_z9 = [tuple(p) for oid in w_z9["orbit_ids"] for p in m_z9["orbits"][oid]]
    assert len(pts_z9) == w_z9["total_weight"] == 1095
    verify_c7_pow_fast(pts_z9, 6)
    out["WLxWL_Z3xZ3_1095"] = {"N": len(pts_z9)}

    # 3. Verify all WLxWL 15625v JSONs + 4 sheared box JSONs directly in C_7^6!
    for wfn, mfn in [
        ("witness_wa_c2_d6_WLxWL_15625v.json", "c7_6_WL_x_WL_15625v.meta.json"),
        ("witness_wa_c2_d6_WLxWL_15625v_from1107.json", "c7_6_WL_x_WL_15625v.meta.json"),
        ("witness_wa_c2_d6_WLxWL_15625v_from1108.json", "c7_6_WL_x_WL_15625v.meta.json"),
        ("witness_wa_c2_d6_W2.4_W555555_1109.json", "c7_6_W555555_wa_d6_func_1109_15625v.meta.json"),
        ("witness_wa_c2_d6_W2.5_W555556_1109.json", "c7_6_W555556_wa_d6_func_1109_18750v.meta.json"),
        ("witness_wa_c2_d6_W2.6_W555555_1098.json", "c7_6_W555555_wa_d6_func_np_1098_15625v.meta.json"),
        ("witness_wa_c2_d6_W2.7_W555556_1098.json", "c7_6_W555556_wa_d6_func_np_1098_18750v.meta.json"),
    ]:
        wp = f"{BASE}/{wfn}"
        if not os.path.exists(wp): continue
        w = json.load(open(wp))
        m = json.load(open(f"{FEEDS}/{mfn}"))
        pts = [tuple(m["vertices"][i]) for i in w["vertex_ids"]]
        assert len(pts) == w["size"]
        verify_c7_pow_fast(pts, 6)
        tr = [sum(1 for v in Counter(p[:ax]+p[ax+1:] for p in pts).values() if v >= 3) for ax in range(6)]
        out[wfn] = {"N": len(pts), "triples": tr}

    # 4. Verify all .txt d=6 witnesses with exact fiber, mask, and 6D FFT (Delta_1, Delta_2)
    txt_specs = [
        ("witness_wa_c2_d6_WLxWL_Z3diag_1107.txt", None, False),
        ("witness_wa_c2_d6_WLxWL_1108.txt", None, False),
        ("witness_wa_c2_d6_full_from_WLxWL1107.txt", None, False),
        ("witness_wa_c2_d6_full_from_WLxWL1108.txt", None, False),
        ("witness_wa_c2_d6_fc3_from_WLxWL1107.txt", None, False),
        ("witness_wa_c2_d6_twoplane_1107.txt", "2p1107", False),
        ("witness_wa_c2_d6_twoplane_1098_fc1.txt", "2p1098", True),
        ("witness_wa_c2_d6_bilayer33_fc0.txt", "bilayer33", False),
    ]
    for fn, mask, req_fc1 in txt_specs:
        p = f"{BASE}/{fn}"
        if not os.path.exists(p): continue
        pts = [tuple(map(int, l.split())) for l in open(p) if l.strip()]
        verify_c7_pow_fast(pts, 6)
        if mask == "2p1107":
            for pt in pts:
                assert (pt[0]+4*pt[1]+6*pt[3])%7 not in (3,4) and (pt[0]+pt[1]+4*pt[3])%7 not in (5,6)
        elif mask == "2p1098":
            for pt in pts:
                assert (pt[3]+4*pt[4]+6*pt[5])%7 not in (3,4) and (pt[3]+pt[4]+4*pt[5])%7 not in (1,2)
        elif mask == "bilayer33":
            for pt in pts:
                assert (pt[3]+pt[4]+4*pt[5])%7 not in (1,2)
        mf = [max(Counter(pt[:ax]+pt[ax+1:] for pt in pts).values()) for ax in range(6)]
        tr = [sum(1 for v in Counter(pt[:ax]+pt[ax+1:] for pt in pts).values() if v >= 3) for ax in range(6)]
        if req_fc1:
            assert mf[5] == 1, f"{fn} violated pure func-graph ax=5!"
        d1, d2 = fft_delta_d6(pts)
        out[fn] = {"N": len(pts), "max_fiber": mf, "triples": tr, "Delta_1": d1, "Delta_2": d2}
    return out

def test_4_d7_witnesses():
    out = {}
    specs = [
        ("witness_wa_c2_d7_func.txt", True, None),
        ("witness_wa_c2_d7_release_from_func.txt", False, None),
        ("witness_wa_c2_d7_from3686.txt", False, None),
        ("witness_wa_c2_d7_func_from3670.txt", True, None),
        ("witness_wa_c2_d7_wg7_0000013.txt", False, "wg7"),
    ]
    for fn, req_fc1, mask in specs:
        p = f"{BASE}/{fn}"
        assert os.path.exists(p), f"Missing {fn}"
        pts = [tuple(map(int, l.split())) for l in open(p) if l.strip()]
        verify_c7_pow_fast(pts, 7)
        if mask == "wg7":
            for pt in pts:
                assert (pt[5] + 3*pt[6]) % 7 in (1, 2, 3, 4, 5)
        mf = [max(Counter(pt[:ax]+pt[ax+1:] for pt in pts).values()) for ax in range(7)]
        db = [sum(1 for v in Counter(pt[:ax]+pt[ax+1:] for pt in pts).values() if v == 2) for ax in range(7)]
        tr = [sum(1 for v in Counter(pt[:ax]+pt[ax+1:] for pt in pts).values() if v >= 3) for ax in range(7)]
        if req_fc1:
            assert mf[6] == 1, f"{fn} violated pure K_7/2 func-graph ax=6!"
        out[fn] = {"N": len(pts), "max_fiber": mf, "doubletons": db, "triples": tr}
    return out

def test_5_campaign_json_integrity():
    total_runs = 0
    per_wave = {}
    for fn in [
        "wa_c2_wave2_d6_results.json",
        "wa_c2_wave2b_wlxwl_results.json",
        "wa_c2_wave3_d7_results.json",
        "wa_c2_wave4_a1_results.json",
        "wa_c2_wave5_finale_results.json",
    ]:
        p = f"{BASE}/{fn}"
        assert os.path.exists(p), f"Missing {fn}"
        arr = json.load(open(p))
        for r in arr:
            assert r["rc"] == 0, f"Nonzero rc in {fn}: {r['name']}"
            assert "0 conflicts verified" in r["summary"], f"Missing 0-conflict tag in {r['name']}"
            total_runs += 1
        per_wave[fn] = len(arr)
    return {"total_runs_verified": total_runs, "per_wave": per_wave}

def test_6_hygiene():
    assert not os.path.exists(f"{BASE}/.tmp_work_wa"), ".tmp_work_wa still exists!"
    bad = []
    for root, dirs, files in os.walk(BASE):
        for d in dirs:
            if d == "__pycache__" or d.startswith(".tmp_work_wa"):
                bad.append(os.path.join(root, d))
        for f in files:
            if f.endswith((".pyc", ".bin", ".gbin", ".olean")):
                bad.append(os.path.join(root, f))
    assert not bad, f"Hygiene junk found: {bad}"
    return {"hygiene_clean": True}

def main():
    t0 = time.time()
    tests = [
        ("1_A1_C5_QRHO5_Paley13_Torus_Witnesses", test_1_torus_witnesses),
        ("2_A1_ShearedBox_C5_Synergy_Collapse", test_2_sheared_box_c5_collapse),
        ("3_A2_d6_WLxWL_and_ShearedBox_Witnesses", test_3_d6_witnesses),
        ("4_A2_d7_FuncGraph_and_Waveguide_Witnesses", test_4_d7_witnesses),
        ("5_Campaign_JSON_ZeroConflict_Integrity", test_5_campaign_json_integrity),
        ("6_Hygiene_Check", test_6_hygiene),
    ]
    results = {}
    passed = 0
    for name, fn in tests:
        ts = time.time()
        try:
            data = fn()
            dt = round(time.time() - ts, 3)
            print(f"[PASS] {name} ({dt}s)")
            results[name] = {"status": "PASS", "sec": dt, "details": data}
            passed += 1
        except Exception as e:
            dt = round(time.time() - ts, 3)
            print(f"[FAIL] {name} ({dt}s): {e}")
            results[name] = {"status": "FAIL", "sec": dt, "error": str(e)}
    total_dt = round(time.time() - t0, 3)
    print(f"\nSUMMARY: {passed}/{len(tests)} PASS, {len(tests)-passed} FAIL in {total_dt}s")
    with open(f"{BASE}/wa_c2_verify_all_out.json", "w") as f:
        json.dump({"passed": passed, "total": len(tests), "sec": total_dt, "results": results}, f, indent=2)
    sys.exit(0 if passed == len(tests) else 1)

if __name__ == "__main__":
    main()
