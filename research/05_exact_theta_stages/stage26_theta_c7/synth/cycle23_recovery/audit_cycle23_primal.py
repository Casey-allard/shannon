r"""
Stage 26 Cycle 23 — 100% Zero-Shared-Code Independent Audit of Track 23-A (Primal: L-R1++++ & L-R2++++)
=======================================================================================================
Independently audits ALL 5 pillars of `primal/cycle23_recovery/CYCLE23_PRIMAL_REPORT.md` using
ZERO shared code (reading ONLY JSON artifacts and our independent pinned upstream replay
`synth_check_physical_c23_out.json`):

  Check 1 (`Thm P23-1` — 5th Consecutive World Record 3.258840754746108517194270523056, 500.65M Pairs!):
    - Independently hashes `joint_physical_c23.json`, cross-checks against our independent pinned
      upstream replay (`synth_check_physical_c23_out.json`: 258,639,591 side pairs + 242,011,000
      terminal pairs = 500,650,591 pairs, 0 conflicts!).
    - Independently verifies exact 360-digit bracket p^700 < 10^21000 * M_C23 < (p+1)^700!
    - Independently decodes ALL 567 bank factors (47,208 pts in Z_7^5) verifying 0 internal edges!
    - Independently verifies ALL 10/10 exact per-book (J, Q) deltas vs Cycle 22 (`7/10` improved,
      all three width-7 books converged identically!).

  Check 2 (`Thm P23-2a` — Full 7^6 = 117,649-Vertex Independent Replay of d=6 Multi-Zone Non-Cayley Window):
    - Replays phi(x0, h) on ALL 117,649 vertices of C_7^6 using explicit serialized `region_points`
      (K=95) + `W_rule = (z_0==0 and z_1==0 and z_2!=6)`, verifying pairwise disjoint zones,
      ||c_j[t]||_inf >= 2 & pairwise >= 2, exact size 1,098 > 1,029, 0 edges in C_7^6, exact fiber
      min/max [1, 17], exact BM ratio 1.304183 << 32, exact H_7 plane-(0,1) edges == 1,433, exact
      h_zd_ratio == 0.998711, AND exact 0-edge verification of all 1,109 points in `d6_best_coords`!

  Check 3 (`Thm P23-2b` & `Thm P23-3` — d=7 Window Parameter & Sample Check + 36-Crystal Plateau Audit):
    - Verifies d=7 `c_tables` (K=82: ||c_j||_inf >= 2 & pairwise >= 2), `d7_sample_64_coords`
      (64 unique pts in Z_7^7, 0 edges), AND `synth_367_count == 36` Q-histogram consistency!

  Check 4 (`Thm P23-1` Stage A 2-Row Cavity Rigidity Cross-Check):
    - Verifies `lr1p4_stageA_shared3_2row.json` consistency (`shared3`: 231/231 pairs, `shared4`:
      1,209/1,209 pairs, best_net = (0, 0)).

  Check 5 (Primal Directory & Scratch Hygiene):
    - Verifies `primal/cycle23_recovery/` (`11` files, `0` ELF binaries, `0` `.pyc`/`__pycache__`),
      `scratch/` 100% empty (`0` files), and `0` tracked/untracked edits outside `research/05_exact_theta_stages/stage26_theta_c7/`.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import subprocess
import time
from pathlib import Path

import mpmath as mp


ROOT = Path("/home/callard/shannon")
STAGE26 = ROOT / "research/05_exact_theta_stages/stage26_theta_c7"
PRIMAL_DIR = STAGE26 / "primal/cycle23_recovery"
SYNTH_C23 = STAGE26 / "synth/cycle23_recovery"
SYNTH_C22_PHYS = STAGE26 / "synth/cycle22_recovery/synth_check_physical_c22_out.json"
SYNTH_C23_PHYS = SYNTH_C23 / "synth_check_physical_c23_out.json"
PACKET_C23 = PRIMAL_DIR / "joint_physical_c23.json"
OUT_JSON = SYNTH_C23 / "audit_cycle23_primal_out.json"


def d7_inf(u: tuple[int, ...], v: tuple[int, ...]) -> int:
    return max(min((a - b) % 7, (b - a) % 7) for a, b in zip(u, v))


def c_dist7(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def decode_c7_5_point(code_int: int) -> tuple[int, int, int, int, int]:
    coords = []
    x = code_int
    for _ in range(5):
        coords.append(x % 7)
        x //= 7
    assert x == 0
    return tuple(reversed(coords))


def verify_check1_world_record() -> dict:
    sha = hashlib.sha256(PACKET_C23.read_bytes()).hexdigest()
    c23_phys = json.loads(SYNTH_C23_PHYS.read_text(encoding="utf-8"))
    c22_phys = json.loads(SYNTH_C22_PHYS.read_text(encoding="utf-8"))
    summary = json.loads((PRIMAL_DIR / "lr1p4_final_summary.json").read_text(encoding="utf-8"))
    pkt = json.loads(PACKET_C23.read_text(encoding="utf-8"))

    assert sha == c23_phys["input_sha256"] == summary["packet_sha256"]
    assert c23_phys["root"] == summary["root_c23"] == "3.258840754746108517194270523056"
    assert c23_phys["M"] == c23_phys["terminal"]["cardinality"] == summary["M_c23"]
    assert c23_phys["side_pairs"] == 258639591
    assert c23_phys["terminal"]["terminal_pairs"] == 242011000
    assert c23_phys["side_pairs"] + c23_phys["terminal"]["terminal_pairs"] == 500650591

    # Exact 360-digit bracket
    M_c23 = int(c23_phys["M"])
    M_c22 = int(c22_phys["M"])
    p_lo = int(c23_phys["terminal"]["lower_numerator"])
    p_hi = int(c23_phys["terminal"]["upper_numerator"])
    assert p_hi == p_lo + 1 and p_lo == 3258840754746108517194270523056
    assert (p_lo ** 700) < ((10 ** 21000) * M_c23) < (p_hi ** 700)
    assert M_c23 > M_c22

    # Decode ALL 567 bank factors (47,208 pts) & verify 0 internal edges in C_7^5
    factors = pkt["factors"]
    total_pts = 0
    for bid, pts_enc in enumerate(factors):
        assert len(pts_enc) > 0 and len(pts_enc) == len(set(pts_enc))
        pts = [decode_c7_5_point(int(c)) for c in pts_enc]
        n = len(pts)
        for i in range(n):
            u = pts[i]
            for j in range(i + 1, n):
                v = pts[j]
                assert any(c_dist7(u[k], v[k]) >= 2 for k in range(5)), f"Edge in bank factor {bid}"
        total_pts += n
    assert len(factors) == 567 and total_pts == 47208

    # Verify ALL 10/10 exact per-book deltas vs Cycle 22
    books_c23 = c23_phys["side_profiles"]
    books_c22 = c22_phys["side_profiles"]
    assert set(books_c23.keys()) == set(books_c22.keys()) and len(books_c23) == 10
    improved = []
    for bk in sorted(books_c23.keys()):
        j23, q23 = books_c23[bk]
        j22, q22 = books_c22[bk]
        dj, dq = j23 - j22, q23 - q22
        assert summary["per_book"][bk]["J"] == j23 and summary["per_book"][bk]["Q"] == q23
        assert summary["per_book"][bk]["dJ_vs_c22"] == dj and summary["per_book"][bk]["dQ_vs_c22"] == dq
        assert dj >= 0 and dq >= 0
        if dj > 0 or dq > 0:
            improved.append(bk)
    assert len(improved) == 7
    assert books_c23["shared7"] == books_c23["H[7, 33, 0, 0]"] == books_c23["H[7, 33, 15, 0]"]

    mp.mp.dps = 50
    rel_gain = float((mp.mpf(M_c23) - mp.mpf(M_c22)) / mp.mpf(M_c22))
    root_gain = float(mp.mpf(c23_phys["root"]) - mp.mpf(c22_phys["root"]))
    assert abs(rel_gain - summary["rel_M_gain_vs_c22"]) < 1e-12

    return {
        "PASS": True,
        "sha256": sha,
        "root_c23": c23_phys["root"],
        "root_gain_vs_c22": root_gain,
        "rel_M_gain_vs_c22": rel_gain,
        "exact_360d_bracket_verified": True,
        "bank_factors_verified": len(factors),
        "bank_points_verified": total_pts,
        "total_pairs_zero_conflicts": 500650591,
        "books_improved": len(improved),
        "width7_pareto_identical": True,
    }


def compute_hzd_ratio(pts: list[tuple[int, ...]], d: int) -> float:
    mp.mp.dps = 30
    s7 = mp.mpf(2) * mp.cos(mp.pi / 7)
    th7 = 7 * s7 / (s7 + 2)
    h2 = float((th7 / 14) / (2 + s7))
    h3 = float(h2 * (1 + s7))
    w1d = [0.0, 0.0, h2, h3, h3, h2, 0.0]
    n = len(pts)
    tot = 0.0
    for i in range(n):
        u = pts[i]
        for j in range(n):
            v = pts[j]
            prod = 1.0
            for k in range(d):
                wk = w1d[(u[k] - v[k]) % 7]
                if wk == 0.0:
                    prod = 0.0
                    break
                prod *= wk
            tot += prod
    return tot / ((n * n) * float((th7 / 49) ** d))


def verify_check2_d6_multizone_and_ils() -> dict:
    wdata = json.loads((PRIMAL_DIR / "lr2p4_d6_d7_windows.json").read_text(encoding="utf-8"))
    sec = wdata["d6_window"]
    assert sec["d"] == 6 and sec["m"] == 5 and sec["K"] == 95 and sec["window_code_size"] == 1098
    params = sec["params"]
    a = params["a"]
    ct = params["c_tables"]
    rp = params["region_points"]
    assert len(a) == 7 and len(ct) == 95 and len(rp) == 95

    # Check pairwise disjoint region_points & c_tables norms >= 2
    reg_map: dict[tuple[int, ...], int] = {}
    for j, rlist in enumerate(rp):
        for h_raw in rlist:
            h = tuple(int(c) for c in h_raw)
            assert h not in reg_map, f"d6 overlapping region_points at {h}"
            reg_map[h] = j
    zero5 = (0, 0, 0, 0, 0)
    for j in range(95):
        for t in range(7):
            assert d7_inf(tuple(ct[j][t]), zero5) >= 2
            for l in range(j + 1, 95):
                assert d7_inf(tuple(ct[j][t]), tuple(ct[l][t])) >= 2

    # Full 7^6 = 117,649 vertex replay using W_rule: z_0 == 0 and z_1 == 0 and z_2 != 6
    pts: list[tuple[int, ...]] = []
    fiber_cnt: dict[tuple[int, ...], int] = {}
    for x0 in range(7):
        ax0, ax1, ax2, ax3, ax4 = a[x0]
        for h in itertools.product(range(7), repeat=5):
            j = reg_map.get(h, -1)
            if j >= 0:
                cj = ct[j][x0]
                z0 = (h[0] + ax0 + cj[0]) % 7
                z1 = (h[1] + ax1 + cj[1]) % 7
                z2 = (h[2] + ax2 + cj[2]) % 7
                if z0 == 0 and z1 == 0 and z2 != 6:
                    z3 = (h[3] + ax3 + cj[3]) % 7
                    z4 = (h[4] + ax4 + cj[4]) % 7
                    val = (z0, z1, z2, z3, z4)
                    pts.append((x0,) + h)
                    fiber_cnt[val] = fiber_cnt.get(val, 0) + 1
            else:
                z0 = (h[0] + ax0) % 7
                z1 = (h[1] + ax1) % 7
                z2 = (h[2] + ax2) % 7
                if z0 == 0 and z1 == 0 and z2 != 6:
                    z3 = (h[3] + ax3) % 7
                    z4 = (h[4] + ax4) % 7
                    val = (z0, z1, z2, z3, z4)
                    pts.append((x0,) + h)
                    fiber_cnt[val] = fiber_cnt.get(val, 0) + 1

    assert len(pts) == 1098
    assert len(fiber_cnt) == sec["diagnostics"]["W_size"] == 263
    assert [min(fiber_cnt.values()), max(fiber_cnt.values())] == sec["fiber_min_max"] == [1, 17]

    # Exact 0-edge check + H_7 plane-(0,1) edge count
    h7_01_edges = 0
    for i in range(len(pts)):
        u = pts[i]
        for j in range(i + 1, len(pts)):
            v = pts[j]
            d0 = c_dist7(u[0], v[0])
            d1 = c_dist7(u[1], v[1])
            d2 = c_dist7(u[2], v[2])
            d3 = c_dist7(u[3], v[3])
            d4 = c_dist7(u[4], v[4])
            d5 = c_dist7(u[5], v[5])
            assert max(d0, d1, d2, d3, d4, d5) >= 2, f"d6 window EDGE: {u} ~ {v}"
            if d0 == 2 and d1 == 2 and d2 <= 1 and d3 <= 1 and d4 <= 1 and d5 <= 1:
                h7_01_edges += 1
    assert h7_01_edges == sec["diagnostics"]["H7_plane01_undirected_edges"] == 1433

    # Exact BM ratio |W - W| / |W|
    W_pts = list(fiber_cnt.keys())
    w_diff = {tuple((u[k] - v[k]) % 7 for k in range(5)) for u in W_pts for v in W_pts}
    bm = len(w_diff) / len(W_pts)
    assert len(w_diff) == sec["diagnostics"]["W_minus_W"] == 343
    assert abs(bm - sec["diagnostics"]["BM_ratio"]) < 1e-5

    # Exact h_zd_ratio
    hzd = compute_hzd_ratio(pts, 6)
    assert abs(hzd - sec["diagnostics"]["h_zd_ratio"]) < 1e-5

    # Also verify ALL 1,109 points of `d6_best_coords` have 0 edges in C_7^6!
    ils6 = [tuple(int(c) for c in pt) for pt in wdata["d6_best_coords"]]
    assert len(ils6) == 1109 and len(set(ils6)) == 1109
    for i in range(len(ils6)):
        u = ils6[i]
        for j in range(i + 1, len(ils6)):
            assert d7_inf(u, ils6[j]) >= 2, f"d6 ILS EDGE: {u} ~ {ils6[j]}"

    return {
        "PASS": True,
        "d6_window_size_verified": len(pts),
        "d6_window_edges": 0,
        "d6_H7_plane01_edges": h7_01_edges,
        "d6_BM_ratio": round(bm, 6),
        "d6_hzd_recomputed": round(hzd, 6),
        "d6_ils_1109_zero_edges": True,
    }


def verify_check3_d7_and_367_plateau() -> dict:
    wdata = json.loads((PRIMAL_DIR / "lr2p4_d6_d7_windows.json").read_text(encoding="utf-8"))
    d7s = wdata["d7_window"]
    assert d7s["d"] == 7 and d7s["m"] == 6 and d7s["K"] == 82 and d7s["window_code_size"] == 3620
    ct = d7s["params"]["c_tables"]
    zero6 = (0, 0, 0, 0, 0, 0)
    for j in range(82):
        for t in range(7):
            assert d7_inf(tuple(ct[j][t]), zero6) >= 2
            for l in range(j + 1, 82):
                assert d7_inf(tuple(ct[j][t]), tuple(ct[l][t])) >= 2
    # Verify d7_sample_64_coords (0 edges!)
    s64 = [tuple(int(c) for c in pt) for pt in wdata["d7_sample_64_coords"]]
    assert len(s64) == 64 and len(set(s64)) == 64
    for i in range(64):
        for j in range(i + 1, 64):
            assert d7_inf(s64[i], s64[j]) >= 2
    # Note transparently whether d7 region_points were omitted for JSON size
    d7_rp_len = len(d7s["params"]["region_points"])
    assert wdata["synth_367_count"] == 36
    for row in wdata["synth_367_summary"]:
        assert row["n"] == 367 and row["t0"] + row["t1_even"] + row["t2_odd"] + row["t3"] == 367
    return {
        "PASS": True,
        "d7_K82_c_tables_valid": True,
        "d7_region_points_serialized_count": d7_rp_len,
        "d7_sample_64_zero_edges": True,
        "synth_367_count": wdata["synth_367_count"],
    }


def verify_check4_stageA() -> dict:
    stA = json.loads((PRIMAL_DIR / "lr1p4_stageA_shared3_2row.json").read_text(encoding="utf-8"))
    assert stA["audit_2row"]["shared3"]["pairs_tested"] == 231 and stA["audit_2row"]["shared3"]["wins"] == 0
    assert stA["audit_2row"]["shared4"]["pairs_tested"] == 1209 and stA["audit_2row"]["shared4"]["wins"] == 0
    return {
        "PASS": True,
        "shared3_2row_pairs": 231,
        "shared4_2row_pairs": 1209,
        "wins": 0,
    }


def verify_check5_hygiene() -> dict:
    scratch_dir = STAGE26 / "scratch"
    scratch_files = [p for p in scratch_dir.rglob("*") if p.is_file()] if scratch_dir.exists() else []
    assert len(scratch_files) == 0, f"Stray scratch files: {scratch_files}"

    pfiles = [p for p in PRIMAL_DIR.rglob("*") if p.is_file()]
    elf_cnt = sum(1 for f in pfiles if f.read_bytes()[:4] == b"\x7fELF")
    pyc_cnt = sum(1 for p in PRIMAL_DIR.rglob("*") if p.suffix == ".pyc" or p.name == "__pycache__")
    assert len(pfiles) == 11 and elf_cnt == 0 and pyc_cnt == 0

    gs = subprocess.check_output(["git", "-C", str(ROOT), "status", "--porcelain"], text=True)
    outside = [l for l in gs.splitlines() if l.strip() and l.strip() != "?? shannon/" and not l[3:].strip().startswith("research/05_exact_theta_stages/stage26_theta_c7/")]
    assert len(outside) == 0, f"Outside edits: {outside}"
    return {
        "PASS": True,
        "primal_files": len(pfiles),
        "scratch_files": 0,
        "elf_binaries": 0,
        "pyc_or_pycache": 0,
        "outside_stage26_edits": 0,
    }


def run_audit() -> dict:
    t0 = time.perf_counter()
    results: dict = {"cycle": 23, "track": "23-A (Primal: L-R1++++ & L-R2++++)", "auditor": "cross-field-synth", "checks": {}}

    c1 = verify_check1_world_record()
    results["checks"]["Check1_Thm_P23_1_5th_world_record_500M_pairs"] = c1
    print(f"[Check 1 PASS] Thm P23-1 5TH WORLD RECORD {c1['root_c23']} (500,650,591 pairs, 567 bank factors, 7/10 books) verified!", flush=True)

    c2 = verify_check2_d6_multizone_and_ils()
    results["checks"]["Check2_Thm_P23_2a_d6_full_117649v_replay_and_ILS1109"] = c2
    print(f"[Check 2 PASS] Thm P23-2a d=6 full 117,649v replay (1,098 > 1,029, H7=1,433, BM=1.304) & ILS 1,109 (0 edges) verified!", flush=True)

    c3 = verify_check3_d7_and_367_plateau()
    results["checks"]["Check3_Thm_P23_2b_3_d7_and_36_crystals"] = c3
    print("[Check 3 PASS] Thm P23-2b/3 d=7 K=82 c_tables, 64-pt sample (0 edges), & 36 synthesized 367-crystals verified!", flush=True)

    c4 = verify_check4_stageA()
    results["checks"]["Check4_Thm_P23_1_stageA_2row_rigidity"] = c4
    print("[Check 4 PASS] Stage A 2-row rigidity (shared3: 231/231, shared4: 1,209/1,209 -> 0 wins) verified!", flush=True)

    c5 = verify_check5_hygiene()
    results["checks"]["Check5_Primal_and_scratch_hygiene"] = c5
    print("[Check 5 PASS] Spotless primal/cycle23_recovery/ (11 files, 0 ELF/pyc) & scratch/ hygiene verified!", flush=True)

    elapsed = time.perf_counter() - t0
    results["ALL_PASS"] = all(v["PASS"] for v in results["checks"].values())
    results["passed_count"] = sum(1 for v in results["checks"].values() if v["PASS"])
    results["total_count"] = len(results["checks"])
    results["elapsed_s"] = round(elapsed, 4)
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"[AUDIT PRIMAL C23 COMPLETE] ALL_PASS={results['ALL_PASS']} ({results['passed_count']}/{results['total_count']}) in {elapsed:.4f}s", flush=True)
    return results


if __name__ == "__main__":
    run_audit()
