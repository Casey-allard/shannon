#!/usr/bin/env python3
r"""00_selftest.py -- cross-library selftests for Phase75 Pod E w1.

Verifies that the reused tensor_lib (TL), n21_lib (NL), audit_lib (AL) and
crosscheck (XCHECK) paths agree on constants, phi, F_7 RREF, and on the small
line(1,2,3) factor, and that brute D enumeration / MITM / nullspace enum /
DP histogram all agree there.  Writes outputs/00_selftest.json.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as AL  # noqa: E402
import crosscheck as XCHECK  # noqa: E402
import n21_lib as NL  # noqa: E402
import p75_lib as P  # noqa: E402
import tensor_lib as TL  # noqa: E402

CHECKS = []


def check(cid, ok, detail=""):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)


def main():
    t0 = time.time()
    # ---- constants ----
    check("u1_tensorlib_equals_auditlib",
          abs(TL.u1 - AL.U) < 1e-16, f"{TL.u1!r} vs {AL.U!r}")
    check("u1_formula_1_over_2cospi7",
          abs(TL.u1 - 1.0 / (2.0 * math.cos(math.pi / 7.0))) < 1e-16)
    check("ln1u_agrees",
          abs(TL.ln1u - AL.LN1U) < 1e-16, f"{TL.ln1u!r} {AL.LN1U!r}")
    check("theta_consistent",
          abs(TL.theta - 7.0 / (1.0 + 2.0 * TL.u1)) < 1e-14, repr(TL.theta))
    check("n21_lib_u1_equals_tl", NL.U1 == TL.u1, repr(NL.U1))

    # ---- phi agreement on dense grid in [1/3,1] (reachable range) ----
    grid = np.linspace(1.0 / 3.0, 1.0, 4001)
    phi_tl = TL.phi_vec(grid)
    phi_nl = NL.phi_fast(grid)
    phi_al = np.array([AL.phi_float(x) for x in grid])
    phi_x = np.array([XCHECK._phi(x) for x in grid])
    d_nl = float(np.max(np.abs(phi_tl - phi_nl)))
    d_al = float(np.max(np.abs(phi_tl - phi_al)))
    d_x = float(np.max(np.abs(phi_tl - phi_x)))
    check("phi_tl_equals_nl_fast", d_nl < 1e-13, f"maxdiff={d_nl:.3e}")
    check("phi_tl_equals_audit_float", d_al < 1e-13, f"maxdiff={d_al:.3e}")
    check("phi_tl_equals_crosscheck", d_x < 1e-13, f"maxdiff={d_x:.3e}")
    # full range incl. below 1/3 for TL vs AL
    grid_all = np.linspace(1.0 / 7.0, 1.0, 3001)
    d_all = float(np.max(np.abs(TL.phi_vec(grid_all) -
                               np.array([AL.phi_float(x) for x in grid_all]))))
    check("phi_tl_equals_audit_full_range", d_all < 1e-13, f"maxdiff={d_all:.3e}")

    # ---- F_7 RREF agreement on random small matrices ----
    rng = np.random.default_rng(20261222)
    rref_ok = True
    rref_detail = []
    for trial in range(25):
        nr = int(rng.integers(2, 5))
        nc = int(rng.integers(5, 10))
        M = rng.integers(0, 7, size=(nr, nc))
        rr_nl = NL.rref_mod7(M)
        R_al, piv_al = AL.rref_mod7(M.tolist())
        R_tl, piv_tl = TL.rref(M.tolist())
        if rr_nl is None:
            ok = len(R_al) < nr
        else:
            R_nl, piv_nl = rr_nl
            ok = (R_nl.tolist() == R_al == R_tl and
                  list(piv_nl) == list(piv_al) == list(piv_tl))
        rref_ok = rref_ok and ok
        if not ok:
            rref_detail.append(trial)
    check("rref_three_implementations_agree_25_random", rref_ok,
          f"failures={rref_detail}")

    # ---- line(1,2,3) factor: brute D over 3^3 ----
    L = P.LINE_ROWS
    D_brute = []
    for d in itertools.product((-1, 0, 1), repeat=3):
        if sum(int(a) * int(b) for a, b in zip(L[0], d)) % 7 == 0:
            D_brute.append(d)
    D_brute = np.array(sorted(D_brute), dtype=np.int8)
    check("line_brute_D_size3", D_brute.shape == (3, 3), str(D_brute.tolist()))
    check("line_brute_D_set",
          set(map(tuple, D_brute.tolist())) ==
          {(-1, -1, 1), (0, 0, 0), (1, 1, -1)},
          str(D_brute.tolist()))

    D_mitm = AL.build_D_mitm(L, split_left=1)
    check("line_mitm_equals_brute_signed",
          AL.D_sets_equal_lex(D_brute, D_mitm), f"|mitm|={len(D_mitm)}")
    D_mitm2 = AL.build_D_mitm(L, split_left=2)
    check("line_mitm_split2_equals_brute",
          AL.D_sets_equal_lex(D_brute, D_mitm2), f"|mitm2|={len(D_mitm2)}")
    D_enum, R_l, piv_l = P.rref_kernel_exact_signed(L)
    check("line_nullspace_enum_equals_brute",
          AL.D_sets_equal_lex(D_brute, D_enum), f"|enum|={len(D_enum)}")
    check("line_rref_rank1_piv0", (len(R_l), list(piv_l)) == (1, [0]),
          f"{R_l} {piv_l}")
    hb = P.brute_hitting_all(L)
    check("line_brute_hitting_bad0_of_6",
          hb["nonzero_words"] == 6 and hb["bad_nonzero"] == 0 and hb["hit"] == 6,
          str(hb))
    ha = AL.hitting_brute(L)
    check("line_auditlib_hitting_bad0",
          ha["bad_nonzero"] == 0 and ha["nonzero_words"] == 6, str(ha))
    ht = TL.brute_hitcheck(L)
    check("line_tensorlib_hitting_bad0",
          ht["bad"] == 0 and ht["nonzero_total"] == 6, str(ht))

    # ---- line stats across all paths ----
    Ds = D_brute
    wt = (Ds != 0).sum(axis=1)
    Sym = np.where(Ds == -1, 6, Ds).astype(np.int8)
    st_nl = P.stats_from_NL(NL.stats_from_D(Sym, wt))
    st_np = P.stats_from_TL(TL.trie_stats_np(Ds, wt, 3))
    st_ref = P.stats_from_TL(TL.trie_stats_ref(Ds, wt, 3))
    st_al = P.stats_from_AL(AL.trie_float(Ds))
    st_x = P.stats_from_XCHECK(XCHECK.recursive_eval_levels(Ds))
    named = {"TL_np": st_np, "TL_ref": st_ref, "AL_float": st_al,
             "XCHECK_recursive": st_x}
    maxd, matrix = P.max_abs_diff_stats(
        named, keys=["R_phi", "R2", "R_J", "R_full", "Ea", "target",
                     "C_full", "Z", "HminusL"])
    check("line_stats_all_paths_agree", maxd < 1e-12,
          f"maxpairdiff={maxd:.3e}")
    check("line_NL_fast_agrees_scalar_ref",
          abs(st_nl["R_phi"] - st_ref["R_phi"]) < 1e-12 and
          abs(st_nl["R2"] - st_ref["R2"]) < 1e-12 and
          abs(st_nl["Ea"] - st_ref["Ea"]) < 1e-12,
          f"NL Rphi={st_nl['R_phi']!r} ref={st_ref['R_phi']!r}")

    ok_exp, comp = P.compare_to_expected(st_np, P.BRIEF_LINE["stats"], {})
    check("line_stats_match_brief_float", ok_exp,
          json.dumps({k: v["abs_diff"] for k, v in comp.items()}))
    ok_exp_al, comp_al = P.compare_to_expected(st_al, P.BRIEF_LINE["stats"], {})
    check("line_AL_float_matches_brief_float", ok_exp_al,
          json.dumps({k: v["abs_diff"] for k, v in comp_al.items()}))

    dec = AL.trie_decimal(Ds, prec=80)
    check("line_decimal80_Rphi_consistent_float",
          abs(float(dec["R_phi"]) - st_np["R_phi"]) < 1e-14,
          f"dec={P.dec_to_str(dec['R_phi'])[:40]} float={st_np['R_phi']!r}")

    # ---- line DP histogram ----
    hist_D = P.weight_hist(Ds)
    hist_dp = AL.weight_hist_dp_dense(np.array(L, dtype=np.int64))
    check("line_DP_hist_matches_brute", hist_dp == hist_D,
          f"dp={hist_dp} brute={hist_D}")

    all_pass = all(c["pass"] for c in CHECKS)
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p75-w1",
        "selftest": "cross-library agreement + line(1,2,3) factor",
        "constants": {"u1": TL.u1, "ln1u": TL.ln1u, "theta": TL.theta},
        "phi_max_abs_diff": {"TL_vs_NL": d_nl, "TL_vs_AL": d_al,
                             "TL_vs_XCHECK": d_x, "TL_vs_AL_full_range": d_all},
        "line": {
            "D_brute": Ds.tolist(),
            "stats_TL_np": st_np, "stats_TL_ref": st_ref,
            "stats_AL_float": st_al, "stats_NL_fast": st_nl,
            "stats_XCHECK": st_x,
            "stats_path_matrix": matrix,
            "stats_vs_brief": comp,
            "decimal80": {k: P.dec_to_str(dec[k]) for k in
                          ["R_phi", "R2", "R_J", "R_full", "Ea", "target",
                           "Z", "C_full", "HminusL"]},
            "hitting_brute": hb,
            "histogram_brute": P.hist_to_str(hist_D),
            "histogram_dp": P.hist_to_str(hist_dp),
        },
        "checks": CHECKS,
        "n_checks": len(CHECKS),
        "n_pass": sum(1 for c in CHECKS if c["pass"]),
        "all_pass": bool(all_pass),
        "elapsed_sec": round(time.time() - t0, 3),
    }
    P.save_json(OUT / "00_selftest.json", out)
    print(f"DONE all_pass={all_pass} pass={out['n_pass']}/{out['n_checks']} "
          f"elapsed={out['elapsed_sec']}s")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
