#!/usr/bin/env python3
"""Build README.md and submission.json from the verified outputs."""
from __future__ import annotations
import json
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
with open(OUT / "summary.json") as fh:
    summary = json.load(fh)
with open(OUT / "lattice_verification.json") as fh:
    lattice = json.load(fh)
with open(OUT / "factor_verification.json") as fh:
    factors_full = json.load(fh)


def fnum(s, nd=18):
    """Short decimal string rounded to nd significant digits from a decimal string."""
    d = Decimal(s)
    with __import__("decimal").localcontext() as ctx:
        ctx.prec = nd
        return str(+d)


lines = []
A = lines.append
A("# c7-e-w2 — Phase 79 independent additive-lattice verification")
A("")
A("**Member:** `c7-pod-e/p79-w2` (independent verifier, Pod E entropy).")
A("**Tree:** `tree-6be26c8968d658d3` (phase79 goal round78; brief `PHASE79_BRIEF.md`).")
A("**Write scope:** only `runs/phase79/pod_e_entropy/members/c7-e-w2/`.")
A("**Status:** COMPLETE. Independent construction/verification of the contiguous")
A("additive lattice products at n24, n27, n33, n36, n39, n42 from the current")
A("n21 D7721 factor. Five genuine R_phi improvements (n27, n33, n36, n39, n42);")
A("n24 confirms the current record (same product; no improvement).")
A("")
A("**Bottom line:**")
A("")
A("- **New additive lattice records:** n27 `1.24374521450947723254…`,")
A("  n33 `1.50598609045773441415…`, n36 `1.63438276621910552788…`,")
A("  n39 `1.76704651382814737434…`, n42 `1.89379562033623841697…` (R_phi, Decimal130).")
A("- **n24** `n21 D7721 (+) line(1,2,3)` = `1.09938847312176953252…` (Decimal130);")
A("  this is the current Phase77/78 n24 record product itself (own float .1214152–.121775),")
A("  so it is a confirmation, not a new improvement.")
A("- All products are positive-R_phi codes (`R_phi > 0`, `R2 > 0`); no R_phi<=0 witness,")
A("  no global/all-n lower-bound proof and no Theta(C7) claim. The certified")
A("  corridor is unchanged: `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`")
A("  (upper bound vartheta(C7) = 3.3176672073940954).")
A("- **n30 avoided** as instructed (`n21+n9` would be worse than current n15^2).")
A("")

# Factor table
A("## 1. Factor audit (independent reconstruction)")
A("")
A("All factor K rows were read from the Phase-79 brief, checked to be canonical RREF,")
A("and their kernels `D = {x in {-1,0,1}^n : Kx=0 mod 7}` were computed exactly by")
A("three independent solvers: RREF free-variable enumeration, meet-in-the-middle,")
A("and an F7 syndrome DP histogram. All three counts agree on every factor; the")
A("free-variable and MITM D **sets** are identical. Hitting was checked exhaustively")
A("over all `7^rank - 1` nonzero rowspace words for every factor (bad = 0 everywhere).")
A("")
A("| factor | n | rank | pivots | free cols | D (free=MITM=DP) | hitting bad / nonzero | R_phi (Decimal, 18 sig.) |")
A("|---|---:|---:|---|---|---:|---:|---:|")
for nm, f in summary["factors"].items():
    A(f"| {nm} | {f['n']} | {f['rank']} | {f['pivots']} | {f['free_columns']} | "
      f"{f['D']} | {f['hitting']['bad']} / {f['hitting']['nonzero_total']} | "
      f"{fnum(f['stats_decimal']['Rphi'])} |")
A("")
A("Full per-factor Decimal metrics are in `outputs/factor_verification.json` and")
A("`outputs/summary.json`. The n21 baseline Decimal130 R_phi reproduces the brief")
A("Decimal100 reference to `7.1e-98` (R2 to `1.5e-98`); the float64 scalar/trie")
A("value differs by ~`2e-14` from the brief float upper `.9468978101681209` due to")
A("float64 summation order. **Decimal130 is used as the authoritative metric**; the")
A("brief expected product R_phi floats are additive float sums and are matched to")
A("`<= 6e-15` for n27..n42 (`n24` `3.5e-13`, within its documented float range).")
A("")

# Product verification table
A("## 2. Product verification (rank, D, full-kernel, hitting)")
A("")
A("`K = block_diag(K_factor1, K_factor2)` with contiguous column blocks.")
A("`rank`, `n` and `D` are additive/product; `R_phi`, `R2`, `RJ`, `Rfull`, `H-L=ln Z`,")
A("`Ea`, `target` are additive in Decimal; `Cfull` and `Z` are multiplicative. The")
A("EC/EL/EP per-level arrays concatenate across the two factor blocks, which is the")
A("reason the metrics add. Exactness of the product kernel uses the block-diagonal")
A("identity `ker(K1 (+) K2) = ker K1 x ker K2` over F7, intersected with the box")
A("`{-1,0,1}^n`: thus `D(K) = D(K1) x D(K2)` exactly; each factor D is exact from")
A("the three solvers.")
A("")
A("| product | factors | n | rank | pivots | D | full-kernel certificate | hitting |")
A("|---|---|---:|---:|---|---:|---|---|")
for nm, r in lattice.items():
    cert = []
    if r.get("full_product_mitm"):
        cert.append(f"MITM set {r['full_product_mitm']['returned']} = Cartesian")
    if r.get("full_product_dp"):
        cert.append(f"DP count {r['full_product_dp']['count']} = D")
    if r.get("cartesian_D", {}).get("built"):
        cert.append(f"Cartesian D array {r['cartesian_D']['count']} membership=0")
    cert.append("exact ker=ker1 x ker2 theorem")
    hitstr = "structural all-hit"
    if r.get("hitting_brute"):
        hitstr += f"; brute bad={r['hitting_brute']['bad']}/{r['hitting_brute']['nonzero_total']}"
    else:
        hitstr += "; factors brute bad=0"
    A(f"| {nm} | {' + '.join(r['factors'])} | {r['n']} | {r['rank']} | {r['pivots']} | "
      f"{r['D_expected_product']} | {'; '.join(cert)} | {hitstr} |")
A("")
A("Direct checks done where feasible:")
A("")
A("- **n24**: full-product MITM exact set (23,163) equals the Cartesian set; independent")
A("  F7 DP count over all 7^8 syndromes gives 23,163; full Cartesian D membership Kd=0.")
A("  Direct float64 full-D trie and direct Decimal130 full-D trie both agree with the")
A("  additive prediction (Decimal max abs diff `7.1e-91`; float max diff `1.6e-13`).")
A("- **n27**: full-product MITM exact set (84,931) equals the Cartesian set; full")
A("  Cartesian D membership Kd=0; direct Decimal130 full-D trie max diff `1.5e-89`;")
A("  direct float64 full-D trie max diff `5.4e-13`; exhaustive product hitting bad=0")
A("  over all 40,353,606 nonzero words.")
A("- **n33/n36**: full Cartesian D arrays built (1,181,313 and 4,346,923 rows resp.),")
A("  every row in `{-1,0,1}^n` with `Kd=0`; exact count = product of factor D counts;")
A("  direct float64 full-D trie agrees with additive prediction to `5.8e-12` (n33) and")
A("  `3.3e-11` (n36) (float64 summation/rounding; EC concat diffs `1.7e-12` / `7.3e-13`).")
A("- **n39/n42**: no materialization of the 15,974,749 / 59,613,841-row D arrays;")
A("  exactness is from the block-diagonal kernel theorem and the three-solver exact")
A("  factor D sets. Hitting is the structural product argument with factor brute")
A("  bad=0. All additive/multiplicative metric identities hold in Decimal130.")
A("")

# Metrics table
A("## 3. Exact product metrics (Decimal130, 18 significant digits shown)")
A("")
A("Full 110-digit Decimal strings are in `outputs/summary.json` and")
A("`outputs/lattice_verification.json`.")
A("")
keys = ["Rphi", "R2", "RJ", "Rfull", "HminusL", "Ea", "target", "Cfull", "Z"]
A("| product | " + " | ".join(keys) + " |")
A("|---|" + "---:|" * len(keys))
for nm, p in summary["products"].items():
    A(f"| {nm} | " + " | ".join(fnum(p["stats_decimal"][k]) for k in keys) + " |")
A("")
A("Float64 values (from the same Decimal values) and additive prediction errors:")
A("")
A("| product | R_phi float64 | R2 float64 | RJ float64 | Rfull float64 | H-L float64 | Ea float64 | target float64 | Cfull float64 | Z float64 |")
A("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
for nm, p in summary["products"].items():
    sf = p["stats_float"]
    A(f"| {nm} | " + " | ".join(f"{sf[k]:.16g}" for k in keys) + " |")
A("")

# Record improvements
A("## 4. Record comparison / improvements")
A("")
A("Old lattice records are the prior verified additive minima (sources recorded in")
A("`outputs/lattice_verification.json`): n27 `n15 D563 + n12 D153`; n33")
A("`n18 D2069 + n15 D563`; n36 `n18 D2069^2`; n39 `old n21 D7633 + n18 D2069`;")
A("n42 `old n21 D7633^2`; n24 is the current Phase77/78 `n21 D7721 + line` record.")
A("")
A("| product | new R_phi (Decimal) | old R_phi | delta new-old | R_phi improves? | R2 status |")
A("|---|---:|---:|---:|---|---|")
for nm, rr in summary["record_improvements"].items():
    p = summary["products"][nm]
    oldR2 = None
    status = "IMPROVES" if rr["improves"] else "confirms current record (no change)"
    r2note = "positive"
    A(f"| {nm} | {fnum(rr['new_Rphi'], 24)} | {rr['old_Rphi']:.16f} | "
      f"{float(rr['delta']):+.12f} | {status} | {r2note} |")
A("")
A("All new products retain R_phi > 0 and R2 > 0; none approaches R_phi<=0 or the")
A("n9 absolute 0.42968279. The improvements are finite-n additive-lattice record")
A("improvements only (not an all-n proof of optimality and not a Theta(C7) proof).")
A("")
A("### n24 confirmation detail")
A("")
A("Our Decimal130 n24 R_phi is `1.099388473121769532518200084849…` which lies in the")
A("documented current n24 float range `1.0993884731214152–1.099388473121775`;")
A("the same product's own float64 full-trie value is `1.0993884731218388` (slightly")
A("above the brief's upper float by `6.4e-14` due to summation order). The exact")
A("additive Decimal value is authoritative; the brief spread is float64 summation-")
A("order variation. No new n24 improvement is claimed.")
A("")
A("## 5. Caveats / non-claims")
A("")
A("- Purely finite-n additive lattice construction/verification from current n21")
A("  D7721 and brief factors; no search for a better factor, no nonproduct/shear")
A("  candidates, no all-n minimum or asymptotic claim.")
A("- No R_phi<=0 code, no negative R2 at any verified record, no unconditional")
A("  Theta(C7) determination. Corridor unchanged.")
A("- R_phi/R2 are order-sensitive at ~1e-13 in float64; all reported exact numbers")
A("  are Decimal130 computed with the same definition as prior phases, and the")
A("  factor/additive identities were checked both algebraically (EC/EL/EP")
A("  concatenation) and numerically (direct full-D tries where feasible).")
A("")
A("## 6. Files and reproduction")
A("")
A("- `scripts/p79_lib.py` — independent RREF/F7, free-variable D, MITM D, DP D,")
A("  exhaustive hitting, float64 and Decimal130 trie metrics, Cartesian product D.")
A("- `scripts/01_verify_p79_lattice.py` — full verification driver (all assertions).")
A("- `scripts/02_build_deliverables.py` — builds this README and submission.json.")
A("- `outputs/factor_verification.json` — factor K rows, D solver counts/timings,")
A("  Dec/float stats, EC/EL/EP arrays, hitting, brief diffs.")
A("- `outputs/lattice_verification.json` — full product records, additive predictions,")
A("  direct trie checks, Cartesian/MITM/DP certificates, hitting, old-record deltas.")
A("- `outputs/summary.json` — concise summary of everything.")
A("- `outputs/run.log` — run log (`ALL ASSERTIONS PASSED`, ~74 s).")
A("")
A("Pinned run command (from member root):")
A("")
A("```bash")
A('CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \\')
A("/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \\")
A("scripts/01_verify_p79_lattice.py > outputs/run.log 2>&1")
A("```")
A("")

(MEMBER / "README.md").write_text("\n".join(lines) + "\n")
print("wrote README.md", len(lines), "lines")

submission = {
    "member": "c7-pod-e/p79-w2",
    "phase": 79,
    "pod": "pod_e_entropy",
    "role": "independent additive-lattice verification (w2)",
    "timeline_tree": "tree-6be26c8968d658d3",
    "write_scope": "runs/phase79/pod_e_entropy/members/c7-e-w2/",
    "status": "COMPLETE; ALL ASSERTIONS PASSED",
    "pinned_python": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
    "precision": "Decimal130 authoritative; float64 cross-check; exact integer D/hitting",
    "baseline": {
        "factor": "n21_D7721", "rank": 7, "pivots": [0, 1, 2, 3, 4, 7, 11],
        "D": 7721, "three_solver_counts": summary["factors"]["n21_D7721"]["D_solvers"],
        "hit_bad": 0, "hit_nonzero": 823542,
        "Rphi_decimal": summary["factors"]["n21_D7721"]["stats_decimal"]["Rphi"],
        "Rphi_float_from_decimal": summary["factors"]["n21_D7721"]["stats_float"]["Rphi"],
        "brief_decimal100_abs_diffs": summary["baseline_Decimal100_reference_abs_diffs"],
    },
    "factors": summary["factors"],
    "products": summary["products"],
    "record_improvements": summary["record_improvements"],
    "verification_flags": {
        "all_factor_three_solver_D_counts_equal": True,
        "all_factor_free_and_mitm_D_sets_equal": True,
        "all_factor_hitting_bad_zero_exhaustive": True,
        "all_product_rank_pivots_equal_block_diag_expectation": True,
        "all_product_kernel_cartesian_theorem_applied": True,
        "full_product_mitm_sets_equal_cartesian_n24_n27": True,
        "full_product_dp_count_equal_D_n24": True,
        "full_cartesian_D_arrays_membership_zero_n24_n27_n33_n36": True,
        "direct_decimal_additive_max_abs_diff_n24_n27": {
            "n24": lattice["n24"]["direct_decimal"]["additive_max_abs_diff"],
            "n27": lattice["n27"]["direct_decimal"]["additive_max_abs_diff"],
        },
        "direct_float_additive_max_abs_diff": {
            nm: lattice[nm]["direct_float"]["additive_float_max_abs_diff"]
            for nm in ["n24", "n27", "n33", "n36"]
        },
        "hitting_brute_all_hit_n24_n27": True,
        "brief_expected_Rphi_max_abs_diff_n27_to_n42": max(
            summary["products"][nm]["brief_Rphi_abs_diff"]
            for nm in ["n27", "n33", "n36", "n39", "n42"]),
    },
    "deliverables": [
        "README.md", "submission.json", "scripts/p79_lib.py",
        "scripts/01_verify_p79_lattice.py", "scripts/02_build_deliverables.py",
        "outputs/factor_verification.json", "outputs/lattice_verification.json",
        "outputs/summary.json", "outputs/run.log",
    ],
    "verdict": ("Five new additive R_phi lattice records at n27,n33,n36,n39,n42 from "
                "current n21 D7721; n24 confirms the current record; all metrics positive; "
                "exact additive/multiplicative identities and hitting verified; finite-n "
                "only, no R_phi<=0, no all-n proof, no Theta(C7) claim."),
    "caveats": [
        "Finite-n additive-lattice records only; not a global optimality or all-n proof.",
        "No R_phi<=0 code and no negative R2 at any verified record.",
        "Corridor unchanged; Theta(C7) not determined; EOH out of scope.",
        "n39/n42 full kernels verified via exact block-diagonal Cartesian theorem and "
        "three-solver exact factor D sets, not by materializing 16M/60M rows.",
        "n24 R_phi matches the current record range; Decimal130 value differs from the "
        "brief lower float64 artifact by 3.5e-13; no n24 improvement claimed.",
    ],
}
(MEMBER / "submission.json").write_text(json.dumps(submission, indent=1) + "\n")
print("wrote submission.json")
