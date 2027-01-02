r"""
Move 147 Track 1 — Proof-Level Q5a:
  Part 1A: Ambient-Rank-Capped (x_k <= R) 2D Cross-Tube DFZ-Meet Polymatroid LP
           on Cbar_7^{*2} (max_orbits=380, n_meet_pairs=20), double-verified to
           max_viol <= 1e-12 on BOTH R=5.0 (U_5) and R=4.90 (U_49), calibrated on
           C_5^{*2} == 5.000000. Records primal values on key 2D orbits
           (K_4, 14v tube, 21v strip, 24v cross-strip, I_10, all_49).
  Part 1B: Minimal Obstruction-Core Ladder on Cbar_7^{*2}[K_3bar] (r=14 vs 15) and
           Cbar_7^{*2}[K_4bar] (r=19 vs 20) over F_2 vs F_3 using Move 146's
           verified K-pivot hard-diag!=0 row-level WalkSAT (ff_noncirc_minrk.c).

Strict constraints:
  - Single-threaded local macOS only (HiGHS threads=1, single-threaded C99).
  - PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - Uses transient scratch/ff_noncirc_minrk (deleted before commit).
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMP_DIR = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP_DIR / "data" / "track1_results.json"
M146_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move146-q5a-dfz-meet-lp-f2-f3-noncirc-and-q2-d6-coprime-2d-fast-bls"
    / "checks"
)
if str(M146_DIR) not in sys.path:
    sys.path.insert(0, str(M146_DIR))
import check_track1_q5a_dfz_meet_lp_and_ff_noncirc as m146  # noqa: E402

C_SRC = M146_DIR / "ff_noncirc_minrk.c"
C_BIN = REPO_ROOT / "scratch" / "ff_noncirc_minrk"

THETA_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_BAR_7 = 7.0 / THETA_7


def ensure_ff_binary() -> None:
    if C_BIN.exists():
        return
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror", str(C_SRC), "-lm", "-o", str(C_BIN)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")


def build_extra_2d_cross_tube_seeds(i10: list[tuple[int, int]]) -> tuple[list[int], dict[str, int]]:
    def vid(x: int, y: int) -> int:
        return (x % 7) * 7 + (y % 7)

    def m_pts(pts: list[tuple[int, int]]) -> int:
        m = 0
        for x, y in pts:
            m |= 1 << vid(x, y)
        return m

    k4 = m_pts([(x, y) for x in (0, 1) for y in (0, 1)])
    v14 = m_pts([(x, y) for x in (0, 1) for y in range(7)])
    strip21 = m_pts([(x, y) for x in (0, 1, 2) for y in range(7)])
    cross24 = m_pts([(x, y) for x in range(7) for y in range(7) if x in (0, 1) or y in (0, 1)])
    i10_m = m_pts(i10)
    all49 = (1 << 49) - 1
    all49_no_k4 = all49 ^ k4

    extra = [i10_m, all49, all49_no_k4, v14, strip21, cross24]
    # 3x3 and 3x4 torus plaques
    for w in (3, 4):
        extra.append(m_pts([(x, y) for x in range(3) for y in range(w)]))
        extra.append(m_pts([(x, y) for x in range(w) for y in range(3)]))
    # 2D cross-tube unions ({0,1} x S1) U (S2 x {0,1})
    s_choices = [(0, 1, 2), (0, 1, 3), (0, 2, 4), (0, 2, 5), (0, 1, 2, 3), (0, 1, 3, 5), (0, 2, 4, 6)]
    for s1 in s_choices:
        for s2 in s_choices:
            if s1 <= s2:
                pts_u = [(x, y) for x in (0, 1) for y in s1] + [(x, y) for x in s2 for y in (0, 1)]
                extra.append(m_pts(pts_u))
    # Deduplicate
    seen = set()
    uniq = []
    for m in extra:
        if m not in seen:
            seen.add(m)
            uniq.append(m)
    key_orbits = {
        "K_4": k4,
        "V_14": v14,
        "strip3_21": strip21,
        "cross_24": cross24,
        "I_10": i10_m,
        "all_49": all49,
        "all_49_no_K4": all49_no_k4,
    }
    return uniq, key_orbits


def run_part_1a_capr_lp() -> dict:
    print("=== Part 1A: Ambient-Rank-Capped (x_k <= R) 2D Cross-Tube DFZ-Meet LP ===")
    i10, _, u49 = m146.build_exact_i10_and_u49()
    u5 = m146.build_u5_col_mask()
    c5 = m146.build_c5_col_mask()
    extra_seeds, key_orbits = build_extra_2d_cross_tube_seeds(i10)

    # Monkeypatch solve_lp_with_primal to enforce x_k - R <= 0 for ALL non-R vars k >= 1,
    # AND capture the primal vector for inspecting key 2D orbits!
    orig_solve = m146.solve_lp_with_primal
    last_capr_rows = [0]

    def capr_solve(c_obj, rows, rhs, bounds):
        rows2 = list(rows)
        rhs2 = list(rhs)
        cnt = 0
        for k in range(1, len(c_obj)):
            rows2.append({k: 1.0, 0: -1.0})
            rhs2.append(0.0)
            cnt += 1
        last_capr_rows[0] = cnt
        return orig_solve(c_obj, rows2, rhs2, bounds)

    m146.solve_lp_with_primal = capr_solve
    try:
        # Note: m146.run_dfz_meet_orbit_lp checks max_viol on all rows added inside it;
        # x_k <= R is trivially satisfied on every realization (rank(S) <= ambient rank R!).
        c5_res = m146.run_dfz_meet_orbit_lp(
            "C_5^{*2}_capR_calib", 5, [("R5.0_U5", c5, 1.0, 5.0)], [], max_orbits=180, n_meet_pairs=4
        )
        assert abs(c5_res["lb"] - 5.0) < 1e-6, f"C_5^*2 capR calib failed: {c5_res['lb']}"
        print(f"  Calib C_5^*2 (capR): lb={c5_res['lb']:.6f} (capR_rows={last_capr_rows[0]}, viols={c5_res['realization_max_viols']})")

        # Capture primal for Cbar_7^*2 base & DFZ-meet (max_orbits=380, n_meet_pairs=20)
        captured: dict = {}
        def capr_solve_capture(c_obj, rows, rhs, bounds):
            val, sol, st = capr_solve(c_obj, rows, rhs, bounds)
            captured["sol"] = sol.copy()
            captured["n_vars"] = len(c_obj)
            captured["capr_rows"] = last_capr_rows[0]
            return val, sol, st

        m146.solve_lp_with_primal = capr_solve_capture
        cb7_base = m146.run_dfz_meet_orbit_lp(
            "Cbar_7^{*2}_capR_base_380", 7,
            [("R5.0_U5", u5, 1.0, 5.0), ("R4.90_I10", u49, 10.0, 4.9)],
            extra_seeds, max_orbits=380, n_meet_pairs=0, inspect_anatomy=True,
        )
        cb7_base["capr_rows"] = captured["capr_rows"]
        print(f"  Base+capR (380): lb={cb7_base['lb']:.6f} (n_orb={cb7_base['n_orbits']}, rows={cb7_base['n_rows']}+{cb7_base['capr_rows']}, viols={cb7_base['realization_max_viols']})")

        cb7_dfz = m146.run_dfz_meet_orbit_lp(
            "Cbar_7^{*2}_capR_dfz_380_m20", 7,
            [("R5.0_U5", u5, 1.0, 5.0), ("R4.90_I10", u49, 10.0, 4.9)],
            extra_seeds, max_orbits=380, n_meet_pairs=20, inspect_anatomy=True,
        )
        cb7_dfz["capr_rows"] = captured["capr_rows"]
        print(f"  DFZ+capR (380, m=20): lb={cb7_dfz['lb']:.6f} (n_orb={cb7_dfz['n_orbits']}, meets={cb7_dfz['n_meet_pairs']}, rows={cb7_dfz['n_rows']}+{cb7_dfz['capr_rows']}, dfz_ing={cb7_dfz['dfz_ing_rows']}, viols={cb7_dfz['realization_max_viols']})")

        # Reconstruct exact orbit list order from run_dfz_meet_orbit_lp? Better: inspect key orbits directly
        # by matching sample sizes in cb7_dfz["anatomy"] AND doing a clean key-orbit lookup via canonical check!
        perms = m146.m145.aut_group_cp_sq(7)
        def canon(mask: int) -> int:
            pts = [i for i in range(49) if (mask >> i) & 1]
            best = mask
            for pm in perms:
                m = 0
                for v in pts:
                    m |= 1 << pm[v]
                if m < best:
                    best = m
            return best

        # Rebuild exact orb list identically to run_dfz_meet_orbit_lp
        A_g, verts = m146.m145.build_cbar_or_sq_adj(7)
        nbr_g = [sum((1 << j) for j in range(49) if j == i or A_g[i, j] == 1) for i in range(49)]
        all_m = (1 << 49) - 1
        def b_max(s: int) -> int:
            forb = 0
            tmp = s
            while tmp:
                lb = tmp & -tmp
                forb |= nbr_g[lb.bit_length() - 1]
                tmp ^= lb
            return all_m ^ forb
        canon_cache: dict[int, int] = {0: 0}
        orb_set: set[int] = set()
        def gc(m: int) -> int:
            c = canon_cache.get(m)
            if c is None:
                c = canon(m)
                canon_cache[m] = c
            return c
        for sm in m146.m145.make_seeds_cp_sq(7) + extra_seeds:
            if sm > 0: orb_set.add(gc(sm))
            bm = b_max(sm)
            if bm > 0: orb_set.add(gc(bm))
        base_list = sorted(orb_set, key=lambda m: (m.bit_count(), m))
        small_reps = [c for c in base_list if c.bit_count() <= 14]
        for i in range(min(28, len(small_reps))):
            if len(orb_set) >= 380: break
            a = small_reps[i]
            for j in range(i + 1, min(38, len(small_reps))):
                b = small_reps[j]
                u_ab = a | b
                if u_ab != a and u_ab != b and u_ab.bit_count() <= 24:
                    orb_set.add(gc(u_ab))
                    if len(orb_set) >= 380: break
                in_ab = a & b
                if in_ab > 0:
                    orb_set.add(gc(in_ab))
                    if len(orb_set) >= 380: break
        orbs = sorted(orb_set, key=lambda m: (m.bit_count(), m))
        assert len(orbs) == cb7_dfz["n_orbits"], f"Orbit count mismatch: {len(orbs)} vs {cb7_dfz['n_orbits']}"
        orb_id = {c: idx for idx, c in enumerate(orbs)}
        sol = captured["sol"]
        n_orb = len(orbs)
        key_primal = {}
        for kname, kmask in key_orbits.items():
            cid = orb_id.get(gc(kmask))
            if cid is not None:
                key_primal[kname] = {
                    "size": kmask.bit_count(),
                    "oid": cid,
                    "u_opt": round(float(sol[1 + cid]), 6),
                    "w_opt": round(float(sol[1 + n_orb + cid]), 6),
                }
            else:
                key_primal[kname] = {"size": kmask.bit_count(), "oid": None}
        print("  Key 2D orbit primal values (DFZ+capR):")
        for kname, kv in key_primal.items():
            print(f"    {kname:12s} (sz={kv['size']:2d}): {kv}")
    finally:
        m146.solve_lp_with_primal = orig_solve

    return {
        "c5_calib": c5_res,
        "cbar7_base_capr": cb7_base,
        "cbar7_dfz_capr": cb7_dfz,
        "key_2d_orbits_primal": key_primal,
        "proves_minrk_20": cb7_dfz["lb"] > 4.75 + 1e-9,
    }


def build_induced_blowup_zero_adj(base_verts: list[tuple[int, int]], b: int) -> tuple[np.ndarray, list[int]]:
    nb = len(base_verts)
    n = nb * b
    z = np.zeros((n, n), dtype=np.int8)
    v2i = {pt: i for i, pt in enumerate(base_verts)}
    for i, (xi, yi) in enumerate(base_verts):
        for j, (xj, yj) in enumerate(base_verts):
            dx = (xi - xj) % 7
            dy = (yi - yj) % 7
            if dx in (0, 1, 6) and dy in (0, 1, 6):
                for c1 in range(b):
                    for c2 in range(b):
                        u = i * b + c1
                        v = j * b + c2
                        if u != v:
                            z[u, v] = 1
    piv_clique = [v2i[pt] * b + c for pt in ((0, 0), (0, 1), (1, 0), (1, 1)) for c in range(b)]
    return z, piv_clique


def run_ff_case(label: str, base_verts: list[tuple[int, int]], b: int, p: int, r: int, n_seeds: int, tl: float) -> dict:
    zmat, piv_k = build_induced_blowup_zero_adj(base_verts, b)
    gpath = REPO_ROOT / "scratch" / f"m147_{label}_b{b}_p{p}_r{r}.txt"
    dpath = REPO_ROOT / "scratch" / f"m147_{label}_b{b}_p{p}_r{r}_dump.txt"
    m146.write_zero_graph(gpath, p, r, zmat, piv_k)
    runs = []
    any_sat = False
    verified_rk = None
    best_E = 10**9
    for s in range(n_seeds):
        args = [str(C_BIN), str(gpath), f"{tl:.2f}", str(147000 + 1000 * b + 100 * r + 13 * p + s), str(dpath)]
        res = subprocess.run(args, capture_output=True, text=True, timeout=tl + 15.0, check=True)
        rec = json.loads(res.stdout.strip())
        runs.append(rec)
        if rec["best_E"] < best_E:
            best_E = rec["best_E"]
        if rec["sat"]:
            any_sat = True
            verified_rk, _ = m146.verify_dumped_matrix(dpath, zmat)
            break
    for fp in (gpath, dpath):
        if fp.exists():
            fp.unlink()
    return {
        "core": label,
        "n_base": len(base_verts),
        "b": b,
        "N": int(zmat.shape[0]),
        "k_piv": len(piv_k),
        "p": p,
        "r": r,
        "n_seeds": n_seeds,
        "tl_per_seed": tl,
        "any_sat": any_sat,
        "best_E": best_E,
        "verified_rank": verified_rk,
    }


def run_part_1b_core_ladder() -> dict:
    print("\n=== Part 1B: Minimal Obstruction-Core Ladder on Cbar_7^{*2}[K_3, K_4] ===")
    ensure_ff_binary()
    v14 = sorted({(x, y) for x in (0, 1) for y in range(7)})
    cores = [
        ("V_14", v14),
        ("V_plus_2", sorted(set(v14) | {(2, 0), (2, 1)})),
        ("V_plus_4cross", sorted(set(v14) | {(2, 0), (2, 1), (6, 0), (6, 1)})),
        ("V_plus_4col", sorted(set(v14) | {(2, 0), (2, 1), (2, 2), (2, 3)})),
        ("strip3_21", sorted({(x, y) for x in (0, 1, 2) for y in range(7)})),
        ("cross_24", sorted({(x, y) for x in range(7) for y in range(7) if x in (0, 1) or y in (0, 1)})),
        ("strip4_28", sorted({(x, y) for x in (0, 1, 2, 3) for y in range(7)})),
        ("cross3_29", sorted({(x, y) for x in range(7) for y in range(7) if x in (0, 1, 2) or y in (0, 1)})),
    ]

    results = []
    # b=3 (target r=14, plus r=13 control on V_14 and r=15 competence on strip3_21, cross_24)
    for cname, cverts in cores:
        ranks = [14, 13] if cname == "V_14" else ([14, 15] if cname in ("strip3_21", "cross_24") else [14])
        ns, tl = (5, 2.5) if cname == "V_14" else (4, 2.0)
        for r in ranks:
            for p in (2, 3):
                rec = run_ff_case(cname, cverts, 3, p, r, ns, tl)
                results.append(rec)
                print(f"  b=3 {cname:14s} ({rec['N']:3d}v) F_{p} r={r:2d}: sat={str(rec['any_sat']):5s} best_E={rec['best_E']:3d} ver_rk={rec['verified_rank']}")

    # b=4 (target r=19, plus r=18 control on V_14 and r=20 competence on cross_24)
    for cname, cverts in cores:
        ranks = [19, 18] if cname == "V_14" else ([19, 20] if cname == "cross_24" else [19])
        ns, tl = (5, 2.5) if cname == "V_14" else (4, 2.0)
        for r in ranks:
            for p in (2, 3):
                rec = run_ff_case(cname, cverts, 4, p, r, ns, tl)
                results.append(rec)
                print(f"  b=4 {cname:14s} ({rec['N']:3d}v) F_{p} r={r:2d}: sat={str(rec['any_sat']):5s} best_E={rec['best_E']:3d} ver_rk={rec['verified_rank']}")

    # Check for parity splits on any (core, b, r)
    by_cbr: dict[tuple[str, int, int], dict[int, dict]] = {}
    for rec in results:
        by_cbr.setdefault((rec["core"], rec["b"], rec["r"]), {})[rec["p"]] = rec
    parity_splits = []
    for (cname, b, r), mp in by_cbr.items():
        if 2 in mp and 3 in mp and mp[2]["any_sat"] != mp[3]["any_sat"]:
            parity_splits.append({"core": cname, "b": b, "r": r, "F2": mp[2], "F3": mp[3]})

    return {"runs": results, "parity_splits": parity_splits}


def main() -> None:
    t0 = time.time()
    p1a = run_part_1a_capr_lp()
    p1b = run_part_1b_core_ladder()
    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "theta_bar_7_sq": THETA_BAR_7 ** 2,
        "theta_bar_7_pow4": THETA_BAR_7 ** 4,
        "part_1a_capr_dfz_lp": p1a,
        "part_1b_core_ladder": p1b,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 1 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
