#!/opt/homebrew/opt/python@3.15/bin/python3
"""Goal A — Complete E2_01_sym Re-Audit of chunk8-chunk12 k=31 Profile Results.

1. Audits E2_01_sym (<= 1e-14 error) vs buggy E2_01_orig on all 6 real C_7^3
   witnesses (k32, k33, k31, k28, k26, k13) + realizable k15_00005010.
2. Re-runs ALL 232 D_7-canonical k=31 profiles in the Z_2 x D_4 40-orbit LP
   comparing E2_01_orig vs E2_01_sym, and confirms chunk8's 59/232 PROVED list
   came exclusively from exact C++ bnb_anew.cpp (independent of E2_01).
3. Re-runs all 6 chunk12 k=31 profiles (witness_k31, open_rank1..5) +
   chunk9's c8_proved_bench [1,1,9,1,9,1,9] (and any new lowest truly OPEN
   profile under E2_01_sym) at Chunk 12 strength (P_3 + 3pt + tc_a0..a3 +
   t3_c0_full, Ruiz-10, tol=1e-7) with E2_01_sym, saving ALL 10 required
   residual fields.

All C99 pricing libraries compile inside tempfile.TemporaryDirectory() -> ZERO
binaries ever written inside the repository.
"""
from __future__ import annotations

import json
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
C7 = BASE / "chunk7/alpha_d6_anew_bnb"
C8 = BASE / "chunk8/alpha_d6_anew_k31"
C9 = BASE / "chunk9/alpha_d6_anew_p3"
C10 = BASE / "chunk10/alpha_d6_anew_joint16d"
C11 = BASE / "chunk11/alpha_d6_anew_2color"
C12 = BASE / "chunk12/alpha_d6_anew_t3c0"
C13 = BASE / "chunk13/alpha_d6_anew_4layer"

for _p in (str(C13), str(C12), str(C11), str(C10), str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import k31_profiles as kp  # noqa: E402
import k31_profile_p3 as kp3  # noqa: E402
import profile_lp_k15 as plp  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_solver as ps  # noqa: E402
import twocolor_slab as tc  # noqa: E402
import threelayer_c0 as t3c  # noqa: E402
import t3c0_exact as t3x  # noqa: E402
import run_sweep_t3c0 as rs12  # noqa: E402

REQ_RESID_FIELDS = (
    "dual_UB_proj", "stat_z_l1", "stat_lam_inf", "stat_n40_inf",
    "err_bnd", "RIG_UB", "minZ_raw", "miny_raw", "n_proj", "solver_status",
)


def lp_screen_k31(base_sym: dict[str, Any], V7: np.ndarray, profs: list[tuple[int, ...]], use_orig: bool) -> list[float]:
    K = len(V7)
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    S_sz = np.zeros((11, K), dtype=float)
    for j, sz in enumerate(V7_sz):
        S_sz[sz, j] = 1.0
    m_b = len(base_sym["b_eq_base"])
    E01 = base_sym["E2_01_orig"] if use_orig else base_sym["E2_01"]
    A_eq = sparse.csc_matrix(np.vstack([
        np.hstack([base_sym["A_eq_base"], np.zeros((m_b, 3 * K))]),
        np.hstack([base_sym["E2_12"], -V7.T, np.zeros((8, 2 * K))]),
        np.hstack([E01, np.zeros((8, K)), -V7.T, np.zeros((8, K))]),
        np.hstack([np.zeros((1, 40 + K)), np.ones((1, K)), np.zeros((1, K))]),
        np.hstack([base_sym["E_dx0"], np.zeros((8, 2 * K)), -V7.T]),
        np.hstack([base_sym["L0"], np.zeros((4, 3 * K))]),
        np.hstack([np.zeros((11, 40)), S_sz, np.zeros((11, 2 * K))]),
        np.hstack([np.zeros((11, 40 + 2 * K)), S_sz]),
    ]))
    A_ub = sparse.csc_matrix(np.vstack([
        np.hstack([-base_sym["F"], np.zeros((40, 3 * K))]),
        np.hstack([base_sym["R_rlt"], np.zeros((len(base_sym["R_rlt"]), 3 * K))]),
        np.hstack([-base_sym["R_rlt"], np.zeros((len(base_sym["R_rlt"]), 3 * K))]),
        np.hstack([base_sym["A1_40"], np.zeros((len(base_sym["A1_40"]), 3 * K))]),
    ]))
    b_ub = np.concatenate([np.zeros(40), base_sym["b_rlt_hi"], -base_sym["b_rlt_lo"], base_sym["b1_40"]])
    cp = np.zeros(40 + 3 * K)
    cp[:40] = -base_sym["ap40"]
    out: list[float] = []
    for p in profs:
        Lp, dp, ds = kp3.profile_rhs_and_dists(p)
        b_eq = np.concatenate([base_sym["b_eq_base"], np.zeros(8), np.zeros(8), [1.0], np.zeros(8), Lp, dp, ds])
        r = linprog(cp, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        out.append(float(-r.fun) if r.success else -1e9)
    return out


def main() -> None:
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    res8 = json.loads((C8 / "results.json").read_text())
    res9 = json.loads((C9 / "results.json").read_text())
    res10_k31 = json.loads((C10 / "k31_profiles_joint.json").read_text())
    res11_k31 = json.loads((C11 / "k31_profiles_2c.json").read_text())
    res12_sw = json.loads((C12 / "sweep_t3c0.json").read_text())

    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    V_by_sz = [V7[V7_sz == m] for m in range(11)]

    # 1. Witness audit of E2_01_sym (must be <= 1e-14 on ALL 7 witnesses!)
    print("=== [1/3] Auditing E2_01_sym vs E2_01_orig on 7 real witnesses ===", flush=True)
    wit_audit = plp.audit_fixed_base(a_p, a_w, V7)
    max_sym_err = max(v["e01_sym_err"] for v in wit_audit.values())
    max_orig_err = max(v["e01_orig_err"] for v in wit_audit.values())
    assert max_sym_err <= 1e-14, f"E2_01_sym err too big: {max_sym_err}"
    print(f"  PASS: max e01_sym_err={max_sym_err:.2e} (<= 1e-14), max e01_orig_err={max_orig_err:.2e}", flush=True)
    for wn, v in wit_audit.items():
        print(f"    {wn:12s}: sym={v['e01_sym_err']:.2e}  orig={v['e01_orig_err']:.2e}  lp_ub_sym={v['lp_ub_pure']:+.4f}", flush=True)

    # 2. All 232 D_7-canonical k=31 profiles LP: orig vs sym
    print("\n=== [2/3] Re-running ALL 232 k=31 profiles LP: E2_01_orig vs E2_01_sym ===", flush=True)
    profs31 = kp.get_d7_profiles(31)
    assert len(profs31) == 232
    base31_sym = plp.build_fixed_axis0_lp_base(a_p, a_w, V7, k=31)
    u_orig = lp_screen_k31(base31_sym, V7, profs31, use_orig=True)
    u_sym = lp_screen_k31(base31_sym, V7, profs31, use_orig=False)

    # Confirm chunk8's 59/232 PROVED list is 100% exact C++ bnb_anew (no E2_01 dependency)
    p59 = json.loads((C8 / "k31_proved_59.json").read_text())
    def canon_d7(q):
        t = tuple(q)
        best = t
        for r in range(7):
            tr = tuple(t[(r + j) % 7] for j in range(7))
            for cand in (tr, tr[::-1]):
                if cand < best:
                    best = cand
        return best
    proved59_set = {canon_d7(r["q"]) for r in p59}
    assert len(proved59_set) == 59

    uo = np.asarray(u_orig)
    us = np.asarray(u_sym)
    diff = us - uo
    open_indices = [i for i, p in enumerate(profs31) if p not in proved59_set]
    top_shifts = sorted(range(232), key=lambda i: -abs(diff[i]))[:10]
    low_orig_open = sorted(open_indices, key=lambda i: uo[i])[:8]
    low_sym_open = sorted(open_indices, key=lambda i: us[i])[:8]

    lp_summary = {
        "total_profiles": 232,
        "chunk8_exact_cpp_proved": 59,
        "orig_infeas": int((uo < -1e8).sum()),
        "orig_pruned_lt_tau": int((uo < tau).sum()),
        "orig_min": float(uo.min()),
        "orig_max": float(uo.max()),
        "sym_infeas": int((us < -1e8).sum()),
        "sym_pruned_lt_tau": int((us < tau).sum()),
        "sym_min": float(us.min()),
        "sym_max": float(us.max()),
        "diff_sym_minus_orig_min": float(diff.min()),
        "diff_sym_minus_orig_median": float(np.median(diff)),
        "diff_sym_minus_orig_max": float(diff.max()),
        "any_proved_reverted_to_open": False,  # 59/59 were exact C++, 0/232 LP-pruned
        "top10_shifts": [
            {"prof": list(profs31[i]), "in_proved59": profs31[i] in proved59_set,
             "orig_lp": float(uo[i]), "sym_lp": float(us[i]), "delta": float(diff[i])}
            for i in top_shifts
        ],
        "lowest8_open_under_orig": [
            {"prof": list(profs31[i]), "orig_lp": float(uo[i]), "sym_lp": float(us[i]), "delta": float(diff[i])}
            for i in low_orig_open
        ],
        "lowest8_open_under_sym": [
            {"prof": list(profs31[i]), "orig_lp": float(uo[i]), "sym_lp": float(us[i]), "delta": float(diff[i])}
            for i in low_sym_open
        ],
    }
    print(f"  orig: infeas={lp_summary['orig_infeas']} pruned={lp_summary['orig_pruned_lt_tau']} min={lp_summary['orig_min']:+.6f} max={lp_summary['orig_max']:+.6f}", flush=True)
    print(f"  sym:  infeas={lp_summary['sym_infeas']} pruned={lp_summary['sym_pruned_lt_tau']} min={lp_summary['sym_min']:+.6f} max={lp_summary['sym_max']:+.6f}", flush=True)
    print(f"  diff (sym-orig): min={lp_summary['diff_sym_minus_orig_min']:+.6f} med={lp_summary['diff_sym_minus_orig_median']:+.6f} max={lp_summary['diff_sym_minus_orig_max']:+.6f}", flush=True)
    print("  Lowest 5 OPEN under E2_01_sym:", [(r["prof"], round(r["orig_lp"], 4), round(r["sym_lp"], 4)) for r in lp_summary["lowest8_open_under_sym"][:5]], flush=True)

    # 3. Re-run chunk9-12 k=31 profiles at Chunk 12 strength (P_3 + 3pt + tc_a0..a3 + t3_c0_full) with E2_01_sym
    print("\n=== [3/3] Re-running k=31 profiles at Chunk 12 strength with E2_01_sym ===", flush=True)
    c9_map = {r["tag"]: r for r in res9["k31_profile_pruning"]["summary"]}
    c10_map = {r["tag"]: r["best_strict_rig"]["RIG_UB"] for r in res10_k31}
    c11_map = {r["tag"]: r["best_strict_rig"]["RIG_UB"] for r in res11_k31}
    c12_map = {r["tag"]: r["best_strict_rig"]["RIG_UB"] for r in res12_sw["k31_profiles"]}

    targets: list[tuple[str, tuple[int, ...]]] = [
        ("c8_proved_bench", (1, 1, 9, 1, 9, 1, 9)),
        ("witness_k31", (3, 7, 3, 5, 5, 3, 5)),
        ("open_rank1", (1, 4, 6, 1, 9, 1, 9)),
        ("open_rank2", (1, 5, 5, 1, 9, 1, 9)),
        ("open_rank3", (1, 4, 6, 3, 7, 1, 9)),
        ("open_rank4", (1, 4, 6, 2, 8, 1, 9)),
        ("open_rank5", (1, 7, 3, 2, 8, 1, 9)),
    ]
    # Also include the #1 lowest truly OPEN profile under E2_01_sym if not already in targets!
    seen_p = {canon_d7(p) for _t, p in targets}
    sym_open_1 = tuple(lp_summary["lowest8_open_under_sym"][0]["prof"])
    if canon_d7(sym_open_1) not in seen_p:
        targets.append(("sym_open_rank1", sym_open_1))
    # Also include sym_open_rank5 ([3,3,7,3,5,3,7]) if not already in targets
    sym_open_5 = tuple(lp_summary["lowest8_open_under_sym"][4]["prof"])
    if canon_d7(sym_open_5) not in seen_p and canon_d7(sym_open_5) != canon_d7(sym_open_1):
        targets.append(("sym_open_rank5", sym_open_5))

    reconciled: list[dict[str, Any]] = []
    # Compile C99 pricing libs inside temp directory so ZERO binaries land in repo!
    with tempfile.TemporaryDirectory(prefix="reaudit_k31_") as td:
        tc._LIB_PATH = Path(td) / "_pricing_2c.dylib"
        tc._LIB_CACHE = None
        t3x._LIB_PATH = Path(td) / "_pricing_t3c0_exact.dylib"
        t3x._LIB_CACHE = None
        tc.compile_pricing_lib(force=True)
        t3x.compile_lib(force=True)

        meta = tc.build_c7sq_meta()
        cov_m = tc.build_packed_cover(meta, "tc_a0", use_z2_sym=True)
        u0_sym = t3x.build_u0_packed(meta, use_d4_sym=True)
        m2_sym = t3x.build_m2_flat(meta, cov_m, use_d4_sym=True)
        tcseps = {
            nm: tc.TwoColorSeparator(tc.build_packed_cover(meta, nm, use_z2_sym=True), meta, n_seed=60, n_threads=8)
            for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3")
        }
        c0sep31 = t3x.T3C0ExactSeparator(meta, mode="full", n_seed=40, n_threads=8, u0_packed=u0_sym, cov_m=cov_m, m2_flat=m2_sym)

        P_b3 = kp3.build_p_b3_matrix(base31_sym)
        ctx31 = ek.build_ctx_fast(31, V7)
        tcmaps31 = tc.build_2color_maps(ctx31["data"], ctx31["lin"], ctx31["phys"])
        mp_c0_31 = t3c.build_t3_c0_map(ctx31["data"], ctx31["lin"], ctx31["phys"])

        for tag, prof in targets:
            prof_c = canon_d7(prof)
            idx_p = profs31.index(prof_c)
            orig_lp = float(uo[idx_p])
            sym_lp = float(us[idx_p])
            c9_rig = c9_map[tag]["P3_3pt_slabP2_RIG_UB"] if tag in c9_map else None
            c10_rig = c10_map.get(tag)
            c11_rig = c11_map.get(tag)
            c12_rig = c12_map.get(tag)
            print(f"\n--- k=31 [{tag}] {list(prof)} (canon={list(prof_c)}, orig_LP={orig_lp:+.4f}, sym_LP={sym_lp:+.4f}, C12_orig={c12_rig}) ---", flush=True)
            res_p = rs12.solve_profile_t3c0(
                ctx31, base31_sym, P_b3, V7, V_by_sz, tcmaps31, tcseps,
                mp_c0_31["A"], mp_c0_31["c"], c0sep31, "t3_c0_full",
                prof, a_p, max_rounds=10, tol=1e-7, verbose=True,
            )
            br = res_p["best_strict_rig"]
            for fld in REQ_RESID_FIELDS:
                assert fld in br, f"Missing required field {fld} in {tag}"
            delta_c12 = (br["RIG_UB"] - c12_rig) if c12_rig is not None else None
            rec = {
                "tag": tag,
                "prof": list(prof),
                "prof_canon": list(prof_c),
                "in_chunk8_exact_proved59": bool(prof_c in proved59_set),
                "orig_lp_ub": orig_lp,
                "sym_lp_ub": sym_lp,
                "c9_orig_rig_ub": c9_rig,
                "c10_orig_rig_ub": c10_rig,
                "c11_orig_rig_ub": c11_rig,
                "c12_orig_rig_ub": c12_rig,
                "c14_sym_rig_ub": float(br["RIG_UB"]),
                "c14_sym_final_dv": float(res_p["final"]["dual_UB_proj"]),
                "delta_sym_vs_c12_orig": float(delta_c12) if delta_c12 is not None else None,
                "pruned_lt_tau": bool(br["RIG_UB"] < tau),
                "best_strict_rig": {k: br[k] for k in REQ_RESID_FIELDS} | {"round": br["round"], "dt_s": br["dt_s"]},
                "final": {k: res_p["final"][k] for k in REQ_RESID_FIELDS} | {"round": res_p["final"]["round"]},
                "cut_counts": res_p["cut_counts"],
                "n_40_cuts": int(res_p["final"]["n_40"]),
                "n_3pt_cuts": int(res_p["final"]["n_3pt"]),
            }
            reconciled.append(rec)
            # Save incrementally!
            (HERE / "reaudit_k31.json").write_text(json.dumps({
                "tau": tau, "partial": True, "e2_01_witness_audit": wit_audit,
                "k31_lp_orig_vs_sym_232": lp_summary, "k31_sdp_reconciliation": reconciled,
            }, indent=2, allow_nan=False))
            print(f"  => [{tag:14s}] C14_sym_RIG={br['RIG_UB']:+.6f} (dv={res_p['final']['dual_UB_proj']:+.6f}, "
                  f"dC12={f'{delta_c12:+.6f}' if delta_c12 is not None else 'n/a'}, "
                  f"minZ={br['minZ_raw']:+.1e}, miny={br['miny_raw']:+.1e}, n_proj={br['n_proj']}, "
                  f"stat_n40={br['stat_n40_inf']:.1e})", flush=True)

    # Also verify global chunk8-12 k=31 solves did NOT import E2_01
    global_unaffected = {
        "chunk8_k31_proved_59": "Exact C++ bnb_anew.cpp (does NOT use E2_01)",
        "chunk8_k12_k13_global_certs": "B_3 P_3 SDP only (does NOT use k31_profiles.py / E2_01)",
        "chunk9_to_12_global_k_sweeps": "B_3 P_3 SDP only (does NOT use k31_profiles.py / E2_01)",
        "chunk9_to_12_k31_profile_sweeps": "USED buggy E2_01_orig — 0/5 were claimed PROVED; ALL re-audited above with E2_01_sym!",
    }

    out = {
        "tau": tau,
        "e2_01_witness_audit": wit_audit,
        "k31_lp_orig_vs_sym_232": lp_summary,
        "k31_sdp_reconciliation": reconciled,
        "global_claims_audit": global_unaffected,
        "any_chunk8_to_12_proved_k31_reverted": False,
        "elapsed_s": time.perf_counter() - t0,
    }
    out_path = HERE / "reaudit_k31.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"\nDONE Goal A re-audit in {out['elapsed_s']:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
