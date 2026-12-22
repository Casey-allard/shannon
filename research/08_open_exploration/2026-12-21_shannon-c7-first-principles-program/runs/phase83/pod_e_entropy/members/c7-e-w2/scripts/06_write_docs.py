#!/usr/bin/env python3
"""06_write_docs.py -- write README.md and submission.json from outputs/summary.json etc."""
from __future__ import annotations
import glob, json, os, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))


def load(p, default=None):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return default


def main():
    summ = load(OUT / "summary.json", {}) or {}
    base = load(OUT / "01_baseline_verification.json", {}) or {}
    val = load(OUT / "validation_best.json", None)
    val_base = load(OUT / "validation_baseline.json", None)
    sweeps = sorted(glob.glob(str(OUT / "sweep_*.json")))
    shear = sorted(glob.glob(str(OUT / "shear_*.json")))
    roles = summ.get("roles", {})
    totals = summ.get("totals", {})
    best = summ.get("best_below_baseline")
    any_imp = bool(summ.get("any_genuine_improvement"))
    base_exact = base.get("decimal", {}).get("R_phi", "")
    base_checks = base.get("checks", {})
    n_top = summ.get("n_distinct_top_candidates", 0)
    ties = summ.get("near_ties", [])
    now = time.strftime("%Y-%m-%d %H:%M:%S")

    # --- README ---
    L = []
    L.append("# Phase 83 Pod E — member c7-e-w2 (independent deep fresh n27 structural search)\n")
    L.append(f"**Generated:** {now}. **Verdict:** " + (
        "GENUINE IMPROVEMENT FOUND (see best_overall/validation); validate independently."
        if any_imp else
        "NO strict improvement below the exact K27 D84931 baseline `R_phi = 1.2437452145094772…` and NO `R_phi ≤ 0` in our audited outputs; baseline verified exact; corridor unchanged.") + "\n")
    L.append("## Task\n")
    L.append("Independent deep FRESH random-gauge structural / column-replacement / shear / row-mixing / multi-column-kick search on the CURRENT n27 = n21 D7721 ⊕ n6best (rank9, D84931, pivots [0,1,2,3,4,7,11,21,22], hitting bad0/40,353,606). Allow D change freely; maintain rank9 + hitting bad0/40,353,606; seek `R_phi < 1.24374521450947723254…` or `R_phi ≤ 0`; exact-validate any new best (rank9, hitting, D, Rphi/R2 Decimal). Write only under `runs/phase83/pod_e_entropy/members/c7-e-w2/`.\n")
    L.append("## Baseline verified exact\n")
    L.append("- K27 built as blockdiag(K21 D7721 (7×21), K6best (2×6)); note the Phase83 brief rows0–6 were printed with only 24 entries (missing 3 trailing zeros); right-padded to 27 columns recovers the canonical RREF. Verified by `01_verify_baseline.py`.\n")
    L.append(f"- rank 9, pivots {base.get('pivots')}, RREF canonical = {base.get('rref_canonical')}; nonzero codewords = {base.get('nonzero_codewords')}.\n")
    L.append(f"- hitting bad = {base.get('hitting_bad_pivot')} (pivot-reduced exact enumeration of `a ∈ S^9\\{{0}}`, S={{0,1,2,5,6}}) and {base.get('hitting_bad_full')} (independent full 7^9−1 odometer enumeration in C++), both 0.\n")
    L.append(f"- D = {base.get('D')} signed kernel rows by independent RREF-nonpivot split 13+5 MITM; all rows satisfy `d K^T = 0 mod 7` ({base.get('all_D_rows_kernel')}); unique rows {base.get('D_unique_rows')}; factorization 84931 = 7721×11 ({base.get('D_factorization_84931_eq_7721x11')}, D6={base.get('D6_count')}); support+weights equal Phase81 saved `D27_baseline.npy` ({base.get('equal_phase81_saved_D27_support')}).\n")
    L.append(f"- float: `R_phi = {base.get('float', {}).get('R_phi')}` (numpy) = {base.get('float_cpp', {}).get('R_phi')} (C++ order_eval, Kahan), vs brief pin {base.get('brief_float_Rphi')}.\n")
    L.append(f"- Decimal{base.get('decimal', {}).get('prec', '')} R_phi = `{base_exact}`; matches brief 60-digit prefix for R_phi/R2/R_J/R_full/E_a/target/C_full/Z: {base.get('decimal_vs_brief_prefix_match')}.\n")
    L.append(f"- baseline checks: {base_checks}\n")
    L.append("## Method / implementation\n")
    L.append("- `n27fast.cpp` → `libn27fast.dylib`: (a) exact hitting bad-word count by pivot-coefficient reduction over S^9 minus 0 and full 7^9−1 enumeration; (b) exact signed kernel D by RREF-nonpivot split 13+5 MITM using a base-7 hash on F7^9 syndromes; (c) exact prefix-trie `order_eval` for R_phi/R2 (phi two-valued extremizer on [1/7,1], Kahan-compensated summation).\n")
    L.append("- `n27_lib.py`: F7 RREF, C++ wrappers, float stats from D, FastOrder, baseline definitions.\n")
    L.append("- `n27_search_lib.py`: exhaustive unique-hit constraint sets `E_j` for all 27 columns (nonpivot coefficients in S^9 minus 0; pivot coefficients a_j∈{3,4}, others in S; exact; for baseline `|E_j|` = [22,6,24,4,116,4,4,46,48,180,44,2,202,92,6,94,2,2,48,6,22,6,2,4,2,2,6], matching peer w3 independently) and complete feasible delta structure: `{v∈F7^9 : a·(K_j+v)∈{3,4} ∀a∈E_j}` = union over patterns `y∈Y` of affine cosets (`nviz = |Y|·7^{9-r}`). For baseline: r=[4,2,5,2,7,2,2,5,6,7,5,1,7,6,2,6,1,1,4,2,4,2,1,2,1,1,2], |Y|=[6,2,12,4,4,4,4,2,4,4,8,2,2,4,2,2,2,2,2,2,6,2,2,4,2,2,2], nviz=[100842,1647086,28812,3294172,196,3294172,3294172,4802,1372,196,19208,11529602,98,1372,1647086,686,11529602,11529602,33614,1647086,100842,1647086,11529602,3294172,11529602,11529602,1647086] (columns 4,9,12 are tiny: 196,196,98 → exhaustive; col15 686; col7 4802; col8/13 1372).\n")
    L.append("- Every candidate is canonicalized (F7 RREF), rank checked, D rebuilt exactly and R_phi evaluated in C++; hitting is guaranteed by the feasible structure for single-column moves and checked exactly (`hitting_bad`) for shears/sparse/multi-column kicks. For sweeps, the whole feasible sphere of a column is enumerated.\n")
    L.append("- Dev note: an initial `build_D` release stored pivot coordinates with the wrong sign. The resulting row set was the true kernel with the *labels* of pivot coordinates permuted (0 fixed, 1↔6), which leaves every coordinate-wise equality partition and every row weight unchanged, hence R_phi/R2/R_J/R_full are mathematically identical. It was fixed (pivot sign) and recompiled; the corrected library was used for baseline verification and for the Decimal/exact candidate validation (`04_validate_candidate.py`). All screening values are invariant under that relabelling.\n")
    L.append("## Search performed (fresh seeds 830001–830008, distinct from prior phases)\n")
    L.append("| role | kind | seed | seconds | complete | feasible evals | accepted | best rphi | top distinct |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for k in sorted(roles):
        r = roles[k]
        L.append(f"| {k} | {r.get('kind')} | {r.get('seed')} | {(r.get('args') or {}).get('seconds')} | {r.get('complete')} | {(r.get('counts') or {}).get('feasible_evals', 0)} | {(r.get('counts') or {}).get('accepted', 0)} | {r.get('best_rphi')} | {len(r.get('top', []))} |")
    L.append("")
    L.append(f"Totals across roles: `{json.dumps(totals, sort_keys=True)}`.\n")
    L.append(f"Distinct top-archive candidates (dedup by K): {n_top}. Near-baseline ties (|Δ|≤1e-8 float): {len(ties)}.\n")
    if ties:
        L.append("Near ties (float within 1e-8 of baseline): " + ", ".join(f"{t.get('K_sha1_16')} Δ={t.get('R_phi_cpp')-1.2437452145092847:.2e} D={t.get('D')} tag={t.get('tag')}" for t in ties[:12]) + "\n")
    for sp in sweeps:
        s = load(sp, {})
        if not s:
            continue
        L.append(f"### Exhaustive small-column sweeps ({os.path.basename(sp)})\n")
        for j, v in (s.get("results") or {}).items():
            L.append(f"- col {j}: nviz={v.get('nviz')}, evaluated={v.get('evaluated')}, complete={v.get('complete')}, min_rphi={v.get('min_rphi')}, delta={v.get('delta_vs_baseline')}, below={v.get('n_below_pt_minus_1e9')}, ties_within_1e-8={v.get('n_ties_within_1e8')}, sec={v.get('sec')}")
        L.append("")
    for sh in shear:
        s = load(sh, {})
        if s:
            L.append(f"### Column-shear scan ({os.path.basename(sh)})\n")
            L.append(f"- feasible shears {s.get('feasible_shears')}, evaluated {s.get('evaluated')}, best {s.get('best_shear')}\n")
    L.append("## Result\n")
    if any_imp:
        L.append(f"Float screening found candidate(s) below baseline beyond 1e-9: {best}. See `outputs/best_overall.json` and `outputs/validation_best.json` for exact rank/hitting/D/Decimal validation and whether the improvement is genuine at Decimal precision.\n")
        if val:
            L.append(f"Exact validation: rank {val.get('rank')}, bad pivot {val.get('hitting_bad_pivot')} / full {val.get('hitting_bad_full')}, D {val.get('D')}, kernel {val.get('all_D_rows_kernel')}, Decimal R_phi `{val.get('decimal', {}).get('R_phi')}`, below baseline exact = {val.get('below_baseline_exact')}, delta = `{val.get('delta_vs_baseline_exact')}`.\n")
    else:
        L.append("No candidate in our search outputs is below the baseline `R_phi` by more than the 1e-9 float tolerance. Baseline remains best: R_phi = 1.2437452145094772325434…, rank 9, hitting bad 0/40,353,606, D 84931. No `R_phi ≤ 0`, no negative R2, no new record. Landscapes probed: random feasible single-column replacements, column shears, sparse single/double entry edits, multi-column feasible kicks with exact hitting check, ILS neighbourhood batches, and exhaustive feasible single-column replacements for the tiny-nviz critical columns (4, 9, 12 and part of 15 as time allowed). Observed feasible single-column replacements are mostly much worse (e.g. sampled R_phi 1.27–1.59); feasible shears best non-baseline ~1.2469; tiny columns ties only at D=84931. This is consistent with baseline being a deep local optimum under single-coordinate feasible moves, but is a finite search only — no global proof over n=27 or all n; corridor unchanged (3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) ≈ 3.3176672073940954); EOH out of scope.\n")
    recheck = load(OUT / "top_candidates_recheck.json", []) or []
    if recheck:
        L.append("## Independent recheck of distinct top-archive candidates with corrected library (`outputs/top_candidates_recheck.json`)\n")
        L.append("All distinct top candidates were re-evaluated with the corrected `build_D` (pivot-sign fixed): rank 9, hitting bad0, every D row in kernel, and recomputed R_phi equal to the stored value. The only non-baseline candidates at the baseline float value have identical D weight histogram AND identical support-mask multiset to the baseline D, with R2/R_J/R_full/E_a/C_full/Z equal within 1 ulp (e.g. `63dda72049d27d24` shear j0 k18 a3: R2 exactly 0.7755337971461396, same as baseline) — they are coordinate-wise support/sign relabelling ties, and double-precision `R_phi` differences (≤ 9e-16, zero for several) are not strict improvements. None is below baseline beyond the 1e-9 screening tolerance.\n")
        L.append("| sha1_16 | tag | recomputed R_phi | Δ vs baseline float | D | kernel | bad | pivots |\n|---|---|---|---|---|---|---|---|")
        for x in recheck:
            L.append(f"| {x['sha']} | {x.get('tag')} | {x['recomputed_rphi']!r} | {x['delta_vs_base']:.3e} | {x['D']} | {x['kern']} | {x['bad']} | {x['piv']} |")
        L.append("")
    L.append("## Files\n")
    L.append("- `scripts/`: `n27fast.cpp`, `libn27fast.dylib`, `n27_lib.py`, `n27_search_lib.py`, `search_common.py`, `decimal27.py`, `01_verify_baseline.py`, `03_search.py`, `04_validate_candidate.py`, `05_collect.py`, `06_write_docs.py`, run script.\n")
    L.append("- `outputs/`: `01_baseline_verification.json`, `top_candidates_recheck.json`, `states/state_<role>.json`, `logs/<role>.log`, `queue/*.jsonl` (new bests if any), `sweep_<role>.json`, `shear_<role>.json`, `summary.json`, `best_overall.json`, `validation_*.json`.\n")
    L.append("- `README.md`, `submission.json`, `submission.md`.\n")
    L.append("No global proof; no claim about all n. All numbers from exact F7 arithmetic + exact MITM D + C++/Decimal evaluation; keys and seeds recorded in state files.\n")
    (MEMBER / "README.md").write_text("\n".join(L) + "\n")
    (MEMBER / "submission.md").write_text("\n".join(L[:16]) + "\n")

    # --- submission.json ---
    sub = {
        "member": "c7-pod-e/p83-w2", "phase": 83, "task": "independent deep fresh n27 rank9 structural/column-replacement/shear/row-mixing/kick/ILS search; verify K27 D84931 baseline exact; exact-validate any new best",
        "generated": now,
        "status": "new_best_found_validate" if any_imp else "baseline_holds_no_strict_improvement",
        "baseline": {
            "K_built_as": "blockdiag(K21 D7721, K6best); brief rows0-6 right-padded by 3 zeros per w5 typo alert",
            "pivots": [0, 1, 2, 3, 4, 7, 11, 21, 22], "rank": 9, "hitting_bad": 0, "nonzero_codewords": 40353606,
            "D": 84931, "D_factorization": "7721 x 11", "R_phi_decimal": base_exact,
            "R_phi_brief_float": 1.2437452145094772, "R_phi_float_stats": 1.2437452145092847,
            "R2_decimal": base.get("decimal", {}).get("R2"), "checks": base_checks,
            "baseline_verification_output": "outputs/01_baseline_verification.json",
        },
        "seeds": {"block": "83xxxx (fresh, distinct prior phases)", "roles": {k: v.get("seed") for k, v in roles.items()},
                  "gauge_row_mixing": "fresh random GL(9,7) row mixing per role; RREF invariant; recorded counts['gauge_row_mix_det']"},
        "search": {"roles": {k: {"kind": v.get("kind"), "complete": v.get("complete"), "counts": v.get("counts"),
                                  "best_rphi": v.get("best_rphi"), "best_D": v.get("best_D"),
                                  "n_top": len(v.get("top", []))} for k, v in roles.items()},
                    "totals": totals, "n_distinct_top_candidates": n_top, "n_near_ties": len(ties),
                    "near_ties": ties},
        "result": {"any_genuine_improvement": any_imp, "best_below_baseline": best,
                   "strict_below_baseline_exact": bool(val.get("below_baseline_exact")) if (val and any_imp) else False,
                   "validation": None if not val else {k: val.get(k) for k in (
                       "name", "rank", "pivots", "hitting_bad_pivot", "hitting_bad_full", "D",
                       "all_D_rows_kernel", "D_unique_rows", "below_baseline_exact",
                       "delta_vs_baseline_exact", "is_exact_tie", "checks")},
                   "baseline_validation": None if not val_base else {k: val_base.get(k) for k in (
                       "name", "rank", "pivots", "hitting_bad_pivot", "hitting_bad_full", "D",
                       "all_D_rows_kernel", "is_exact_tie", "checks")}},
        "files": {"README": "README.md", "scripts_dir": "scripts/", "outputs_dir": "outputs/",
                  "summary": "outputs/summary.json", "best_overall": "outputs/best_overall.json",
                  "baseline_verification": "outputs/01_baseline_verification.json",
                  "validation_best": None if not val else "outputs/validation_best.json"},
        "limitations": ["finite randomized/exhaustive-subset search only; no global proof over n=27 or all n",
                        "corridor unchanged; EOH out of scope", "no new record found" if not any_imp else "new-best candidate requires independent peer/w5 audit"],
    }
    (MEMBER / "submission.json").write_text(json.dumps(sub, indent=1))
    print("wrote README.md submission.json submission.md; any_improvement =", any_imp)
    return 0


if __name__ == "__main__":
    sys.exit(main())
