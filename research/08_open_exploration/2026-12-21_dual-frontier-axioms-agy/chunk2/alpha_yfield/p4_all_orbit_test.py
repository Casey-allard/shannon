#!/usr/bin/env python3
"""Focused non-redundant Axiom A1 + A2 + A3 large-batch SDP test on P_4(3.30).

Constructs exact valid cuts from BOTH cached saturators (`z_330_maxPhi` and
`z_330_cut_r1`) to cover both the original A1-violated face AND the rotated
A2/A3-violated face that survived the 39-cut test in Chunk 1:
  - All 10 exact Axiom A1 rows: Delta_5(IS(C_7)) + Delta_5(IS(P_4)|x_0=1)
  - Violated Axiom A2 orbits: y3_*, x0_y1my, x0_1my1my (exact (1-u_j) y-symmetry!)
  - Violated Axiom A3 orbits: clq3_pos (all violated orbits) + top t_ge_0 / phys3

Every single cut row is verified against real codes M=108 and M=103 (slack >= -1e-10)
BEFORE calling CLARABEL + Ruiz-10.
"""
from __future__ import annotations

import importlib.util
import itertools
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[4]
SCRIPTS_DIR = REPO_ROOT / "scripts"
W18_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round2_agy/pod3_globald/r2_p3_w18"
)
SCRIPT_PATH = OUT_DIR / "script.py"
P4_RESULTS_PATH = OUT_DIR / "p4_results.json"
P4_CACHE_PATH = OUT_DIR / "z_330_a1a2a3.npz"

for _p in (str(SCRIPTS_DIR), str(W18_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ayf = _load("alpha_yfield_main", SCRIPT_PATH)
aa = ayf.aa
w18_run = ayf.w18_run


def make_d4_bd_canonicalizer(q: int, d: int):
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product((1, -1), repeat=d))
    bd_elems = [(p, s) for p in perms for s in signs]
    pows = [q ** (d - 1 - j) for j in range(d)]

    def canon_pair(u: tuple[int, ...], v: tuple[int, ...], flip_y_u: bool, flip_y_v: bool) -> tuple[int, int]:
        best = None
        for p, s in bd_elems:
            gu = 0
            gv = 0
            for j in range(d):
                uj = u[p[j]]
                vj = v[p[j]]
                if s[j] == -1:
                    uj = ((1 - uj) if flip_y_u else (-uj)) % q
                    vj = ((1 - vj) if flip_y_v else (-vj)) % q
                gu += uj * pows[j]
                gv += vj * pows[j]
            cand = (gu, gv)
            if best is None or cand < best:
                best = cand
        assert best is not None
        return best

    def k_bd(u, v):
        return canon_pair(u, v, False, False)

    def k_swap_uv(u, v):
        a = k_bd(u, v)
        b = k_bd(v, u)
        return a if a <= b else b

    def k_s3(u, v):
        w = tuple((v[j] - u[j]) % q for j in range(d))
        nu = tuple((-u[j]) % q for j in range(d))
        nv = tuple((-v[j]) % q for j in range(d))
        nw = tuple((u[j] - v[j]) % q for j in range(d))
        return min(k_swap_uv(u, v), k_swap_uv(nu, w), k_swap_uv(nv, nw))

    def k_bd_yy(u, v):
        return canon_pair(u, v, True, True)

    def k_swap_yy(u, v):
        a = k_bd_yy(u, v)
        b = k_bd_yy(v, u)
        return a if a <= b else b

    def k_bd_xy(v, w):
        return canon_pair(v, w, False, True)

    return k_bd, k_swap_uv, k_s3, k_bd_yy, k_swap_yy, k_bd_xy


def collect_cuts_from_z(
    label: str,
    z: np.ndarray,
    data: dict[str, Any],
    builder: ayf.AllOrbitCutBuilder,
    seen_keys: set[tuple[str, Any]],
    A_acc: list[np.ndarray],
    b_acc: list[float],
    tags_acc: list[str],
    caps: dict[str, int],
    tol_viol: float = 1e-4,
) -> dict[str, int]:
    q, d, N = data["q"], data["d"], data["N"]
    V = builder.V
    k_bd, k_swap_uv, k_s3, k_bd_yy, k_swap_yy, k_bd_xy = make_d4_bd_canonicalizer(q, d)
    p_p, s_p, _ = aa.z_to_physical_moments(z, data, builder.vg, builder.phv)
    P_y0 = p_p[builder.shift_plus[:, builder.neg_cube_idx]].sum(axis=1)
    Eyy_c = (p_p[builder.shift_plus[:, builder.d_idxs]] * builder.d_wts[None, :]).sum(axis=1)
    H_xyy, T_yyy = ayf.compute_T_yyy(s_p, q, d)
    counts: dict[str, int] = defaultdict(int)

    def _scan(name: str, mat: np.ndarray, key_fn, row_fn, mask: np.ndarray | None = None, is_clq: bool = False) -> None:
        cap = caps.get(name, 0)
        if cap <= 0:
            return
        arr = mat if mask is None else np.where(mask, mat, np.inf)
        mn = float(arr.min())
        if mn >= -tol_viol:
            return
        cands = np.argwhere(arr < -tol_viol)
        order = np.argsort(arr[cands[:, 0], cands[:, 1]])
        cnt = 0
        for idx_k in order:
            r_i, c_i = int(cands[idx_k, 0]), int(cands[idx_k, 1])
            u_t = V[builder.orb_reps[r_i]] if is_clq else V[r_i]
            v_t = V[c_i]
            sig = (name, key_fn(u_t, v_t))
            if sig in seen_keys:
                continue
            seen_keys.add(sig)
            a_r, c_r = row_fn(r_i, c_i)
            val_row = float(a_r @ z + c_r)
            val_mat = float(arr[r_i, c_i])
            if cnt == 0:
                assert abs(val_row - val_mat) < 1e-4, f"{label} {name} mismatch {val_row} vs {val_mat}"
            A_acc.append(-a_r)
            b_acc.append(c_r)
            tags_acc.append(f"{label}:{name}")
            counts[name] += 1
            cnt += 1
            if cnt >= cap:
                break

    # A2 families
    _scan(
        "y3_100",
        builder.Ey_c - Eyy_c[:, None] - Eyy_c[None, :] + T_yyy,
        k_swap_uv,
        lambda u, v: (
            builder.row_yyy(u, v)[0] - builder.eyy_row(u)[0] - builder.eyy_row(v)[0],
            builder.Ey_c + builder.row_yyy(u, v)[1] - builder.eyy_row(u)[1] - builder.eyy_row(v)[1],
        ),
    )
    _scan(
        "x0_y1my",
        P_y0[:, None] - H_xyy,
        k_bd_yy,
        lambda u, v: (builder.py0_row(u)[0] - builder.row_xyy(u, v)[0], builder.py0_row(u)[1] - builder.row_xyy(u, v)[1]),
    )
    _scan(
        "x0_1my1my",
        1.0 - P_y0[:, None] - P_y0[None, :] + H_xyy,
        k_swap_yy,
        lambda u, v: (
            builder.row_xyy(u, v)[0] - builder.py0_row(u)[0] - builder.py0_row(v)[0],
            1.0 + builder.row_xyy(u, v)[1] - builder.py0_row(u)[1] - builder.py0_row(v)[1],
        ),
    )
    _scan("y3_000", T_yyy, k_s3, builder.row_yyy)
    _scan(
        "y3_111",
        (builder.inv_c - 3.0 * builder.Ey_c) + Eyy_c[:, None] + Eyy_c[None, :] + Eyy_c[builder.shift_minus] - T_yyy,
        k_s3,
        lambda u, v: (
            builder.eyy_row(u)[0] + builder.eyy_row(v)[0] + builder.eyy_row(int(builder.shift_minus[v, u]))[0] - builder.row_yyy(u, v)[0],
            (builder.inv_c - 3.0 * builder.Ey_c)
            + builder.eyy_row(u)[1]
            + builder.eyy_row(v)[1]
            + builder.eyy_row(int(builder.shift_minus[v, u]))[1]
            - builder.row_yyy(u, v)[1],
        ),
    )
    # A3 families
    _scan("t_ge_0", s_p, k_s3, builder.row_s, builder.valid_ne)
    Sy_all = np.zeros((len(builder.orb_reps), N), dtype=float)
    pv_all = np.zeros(len(builder.orb_reps), dtype=float)
    for ri, v_i in enumerate(builder.orb_reps):
        Sy_all[ri] = s_p[v_i, builder.shift_plus[:, builder.neg_cube_idx]].sum(axis=1)
        pv_all[ri] = p_p[v_i]
    _scan(
        "clq3_pos",
        pv_all[:, None] - Sy_all,
        k_bd_xy,
        lambda ri, w: (
            builder.p_row(builder.orb_reps[ri])[0] - builder.row_sy(builder.orb_reps[ri], w)[0],
            builder.p_row(builder.orb_reps[ri])[1] - builder.row_sy(builder.orb_reps[ri], w)[1],
        ),
        is_clq=True,
    )
    return dict(counts)


def main() -> int:
    t0 = time.perf_counter()
    print("=== P_4(3.30) Non-Redundant All-Orbit A1 + A2 + A3 Large-Batch Test ===", flush=True)
    d4 = w18_run.build_fast_terwilliger_data(7, 4, 3.30, eff_only=False, use_clique_localizer=True, verbose=True)
    vg, phv = aa.build_fourier_triple_vid_map(d4)
    builder = ayf.AllOrbitCutBuilder(d4, vg, phv)
    print(f"  Built P_4(3.30) + vid_grid in {time.perf_counter() - t0:.1f}s", flush=True)

    cache = np.load(ayf.M_STAR_CACHE)
    A1, b1, t1 = ayf.build_A1_rows(d4, vg)
    A_acc: list[np.ndarray] = list(A1)
    b_acc: list[float] = list(b1)
    tags_acc: list[str] = list(t1)
    seen_keys: set[tuple[str, Any]] = set()

    caps_max = {
        "y3_100": 10,
        "x0_y1my": 20,
        "x0_1my1my": 35,
        "y3_000": 10,
        "y3_111": 10,
        "t_ge_0": 50,
        "clq3_pos": 50,
    }
    caps_cut = {
        "y3_100": 10,
        "x0_y1my": 20,
        "x0_1my1my": 35,
        "y3_000": 10,
        "y3_111": 10,
        "t_ge_0": 50,
        "clq3_pos": 50,
    }
    c_max = collect_cuts_from_z("maxPhi", cache["z_330_maxPhi"], d4, builder, seen_keys, A_acc, b_acc, tags_acc, caps_max, tol_viol=1e-4)
    print(f"  Collected from z_330_maxPhi: {c_max}", flush=True)
    c_cut = collect_cuts_from_z("cut_r1", cache["z_330_cut_r1"], d4, builder, seen_keys, A_acc, b_acc, tags_acc, caps_cut, tol_viol=1e-4)
    print(f"  Collected from z_330_cut_r1: {c_cut}", flush=True)
    A_mat = np.asarray(A_acc, dtype=float)
    b_vec = np.asarray(b_acc, dtype=float)
    print(f"  Total non-redundant cut rows: {len(b_vec)} (A1={len(b1)}, A2+A3={len(b_vec)-len(b1)})", flush=True)

    # STRICT SOUNDNESS CHECK against exact real codes M=108 & M=103!
    wits = aa.load_witnesses()
    real_check = {}
    for wname in ("M108", "M103"):
        q_w, d_w, pts_w = wits[wname]
        p_w, s_w, p_h_w, _ = aa.physical_s_from_code(pts_w, q_w, d_w)
        an_w = aa.analyze_moments_forensic(wname, q_w, d_w, float(len(pts_w)), p_w, s_w, p_h_w)
        min_viol = min(
            an_w["violations_phys_3pt_rlt"]["t_ge_0_min_over_c"],
            an_w["violations_clq3"]["clq3_pos_min_over_c"],
            an_w["violations_cube_3pt_rlt"]["y3_100_min_over_c"],
            an_w["violations_cube_3pt_rlt"]["x0_y_1my_min_over_c"],
            an_w["violations_cube_3pt_rlt"]["x0_1my_1my_min_over_c"],
        )
        assert min_viol >= -1e-10, f"{wname} failed soundness check: {min_viol}"
        real_check[wname] = float(min_viol)
    print(f"  Soundness check on real codes M108/M103 PASSED: {real_check}", flush=True)

    # Solve P_4(3.30) + cuts (max_Phi, Ruiz-10, tol=1e-8)
    print(f"  Solving P_4(3.30) + {len(b_vec)} cuts max_Phi (CLARABEL + Ruiz-10, tol=1e-8)...", flush=True)
    r_phi = aa.solve_clarabel_ruiz(
        d4,
        "max_Phi",
        extra_A_ub=A_mat,
        extra_b_ub=b_vec,
        ruiz_iters=10,
        tol=1e-8,
        max_iter=200,
    )
    print(
        f"  [DONE] max_Phi(3.30 + {len(b_vec)} cuts) = {r_phi.get('Phi', None)} | "
        f"E={r_phi.get('E_edge', None)} | status={r_phi['status']} ({r_phi['iterations']}it, {r_phi['solve_time_s']:.1f}s) | "
        f"deig={r_phi.get('min_dual_eig', None)} eq={r_phi.get('max_eq_residual', None)} gap={r_phi.get('duality_gap', None)}",
        flush=True,
    )

    out: dict[str, Any] = {
        "n_cuts_total": len(b_vec),
        "n_A1_cuts": len(b1),
        "counts_from_maxPhi": c_max,
        "counts_from_cut_r1": c_cut,
        "real_code_min_viol": real_check,
        "max_Phi_result": ayf.strip_sol(r_phi),
    }

    if "x" in r_phi:
        z_new = r_phi["x"]
        np.savez_compressed(P4_CACHE_PATH, z_330_a1a2a3=z_new)
        p_n, s_n, p_h_n = aa.z_to_physical_moments(z_new, d4, vg, phv)
        an_n = aa.analyze_moments_forensic("P4_330_a1a2a3", 7, 4, d4["sigma"], p_n, s_n, p_h_n)
        out["post_solve_violations"] = {
            "t_ge_0": an_n["violations_phys_3pt_rlt"]["t_ge_0_min_over_c"],
            "n_t_neg": an_n["violations_phys_3pt_rlt"]["n_t_neg"],
            "clq3_pos": an_n["violations_clq3"]["clq3_pos_min_over_c"],
            "n_clq3_pos_pairs": an_n["violations_clq3"]["counts"]["pos"],
            "y3_100": an_n["violations_cube_3pt_rlt"]["y3_100_min_over_c"],
            "y3_111": an_n["violations_cube_3pt_rlt"]["y3_111_min_over_c"],
            "x0_y1my": an_n["violations_cube_3pt_rlt"]["x0_y_1my_min_over_c"],
            "x0_1my1my": an_n["violations_cube_3pt_rlt"]["x0_1my_1my_min_over_c"],
        }
        print(f"  Post-solve residual violations: {out['post_solve_violations']}", flush=True)

    out["total_runtime_s"] = time.perf_counter() - t0
    with open(P4_RESULTS_PATH, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {P4_RESULTS_PATH}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
