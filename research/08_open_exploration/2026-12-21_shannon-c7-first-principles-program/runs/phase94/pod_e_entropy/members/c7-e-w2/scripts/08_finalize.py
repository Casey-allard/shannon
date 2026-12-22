#!/usr/bin/env python3
"""p94-w2: compile final summary, submission.json, submission.md, README.md."""
from __future__ import annotations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"


def load(name):
    return json.loads((OUT / name).read_text())


def main():
    base = load("01_verify_baseline.json")
    n9s = load("02_n9_structural.json")
    n9t = load("02_n9_twocol.json")
    n9tc = load("02_n9_tricol.json")
    n9sa = load("02_n9_sa_940211.json")
    n21s = load("03_n21_struct.json")
    val = load("05_validate_new_best.json")
    lw = load("06_coset_lowweight_w3.json")
    csa = load("06_coset_sa_941101.json")
    prop = load("07_propagation.json")

    summary = {
        "member": "c7-e-w2", "phase": 94, "pod": "pod_e_entropy",
        "status": "FINAL_COMPLETE",
        "headline": "Independent validation of w1 NEW n30 record K_new=[[U,K21],[K9,0]] (B-first, U[:,5]=-t*, t*=(0,0,3,0,0,6,0)); 28/28 PASS; exact Decimal Rphi lowered by Delta; propagated to 26 lengths<=300; no lower n21/n9 factor and no lower n21 coset than t* found.",
        "baseline_audit": {
            "pass": base["pass"], "checks": base["n_checks"],
            "elapsed_s": base["elapsed_s"],
            "rank": 10, "pivots": [0, 1, 2, 3, 4, 7, 11, 21, 23, 25],
            "D": base["D"]["D30"], "hitting_bad": 0, "hitting_total": 282475248,
            "digest_lex": base["D"]["D30_digest_lex"],
            "Rphi_decimal": base["decimal"]["n30_Rphi_full"],
            "R2_80": base["decimal"]["R2_80"],
            "Rphi_brief_prefix_match_chars": base["decimal"]["matching_prefix_chars"],
            "Rphi_brief_note": "brief Decimal180 token matches exact first 177 chars; last digits are working-precision artifact (cf phase92/93 w5); exact fresh Decimal180/220 tail differs accordingly",
        },
        "new_best_n30": {
            "source": "w1 candidate rows independently rebuilt from t*",
            "structure": val["structure"],
            "tstar": val["tstar"],
            "rows": val["candidate_rows"],
            "column_order": val["column_order"],
            "validation_pass": val["pass"], "validation_checks": val["n_checks"],
            "rank": 10, "pivots": val["pivots"],
            "D_size": val["D"]["size"], "D_digest_lex": val["D"]["digest_lex"],
            "D_hist": val["D"]["hist"],
            "hitting_bad": val["hitting"]["bad"], "hitting_total": val["hitting"]["total"],
            "direct_float": val["direct_float"],
            "decimal": {
                "R_phi": val["decimal"]["R_phi"],
                "R2": val["decimal"]["R2"],
                "R_J": val["decimal"]["R_J"],
                "R_full": val["decimal"]["R_full"],
                "Ea": val["decimal"]["Ea"],
                "target": val["decimal"]["target"],
                "Z": val["decimal"]["Z"],
                "C_full": val["decimal"]["C_full"],
                "HminusL": val["decimal"]["HminusL"],
                "R2_positive": val["decimal"]["R2_positive"],
                "Rphi_positive": val["decimal"]["Rphi_positive"],
                "coset_Rphi": val["decimal"]["coset_Rphi"],
                "coset_R2": val["decimal"]["coset_R2"],
            },
            "coset_tstar_Rphi_40": val["coset_tstar_Rphi_40"],
            "coset_0_Rphi_40": val["coset_0_Rphi_40"],
            "coset_tstar_below_baseline": val["coset_tstar_below_baseline"],
            "delta_vs_baseline_decimal60": val["delta_vs_baseline_decimal60"],
            "delta_vs_baseline_80": prop["Delta_80"],
        },
        "coset_search": {
            "lowweight_exhaustive": {
                "weights": "0..3", "n_targets": lw["n_targets"],
                "min": lw["min"], "n_below_tstar": lw["n_below_tstar"],
                "elapsed_s": lw["elapsed_s"],
                "lowest20": lw["lowest20"][:10],
            },
            "sa_over_F7_7": {
                "seeds": csa["seeds"], "budget_s": csa["budget_s"],
                "total_evals": csa["total_evals"], "best_R": csa["best_R"],
                "best_t": csa["best_t"], "improved_on_tstar": csa["improved_on_tstar"],
                "elapsed_s": csa["elapsed_s"],
            },
            "conclusion": "no target lower than t*=(0,0,3,0,0,6,0) found; weight<=3 exhaustive min uniquely +-t*; SA over all F7^7 best t*",
        },
        "factor_searches": {
            "n9": {
                "structural": {"counts": n9s["counts"], "n_candidates": n9s["n_candidates"],
                               "best_R": n9s["best"]["R"], "lower": len(n9s["lower"]),
                               "ties": n9s["ties"], "elapsed_s": n9s["elapsed_s"]},
                "twocol_exhaustive_over_feasible_product": {
                    "n_proposals": n9t["n_proposals"], "valid": n9t["valid"],
                    "best_R": n9t["best"]["R"], "lower": len(n9t["lower"]),
                    "ties": n9t["ties"], "elapsed_s": n9t["elapsed_s"]},
                "tricol_exhaustive_over_feasible_product": {
                    "stats": n9tc["stats"], "best_R": n9tc["best"]["R"],
                    "lower": len(n9tc["lower"]), "elapsed_s": n9tc["elapsed_s"]},
                "sa_fresh": {"seeds": n9sa["seeds"], "budget_s": n9sa["budget_s"],
                             "total_evals": n9sa["total_evals"], "best_R": n9sa["best_R"],
                             "baseline_R": n9sa["baseline_R"], "any_below": n9sa["any_below"],
                             "elapsed_s": n9sa["elapsed_s"]},
                "conclusion": "no lower n9 factor; baseline Rphi 0.41896528721670934 remains best",
            },
            "n21": {
                "feasible_single_col_canonical_total": 1014380,
                "feasible_sizes": n21s["feasible_sizes"],
                "structural_exhaustive": {
                    "proposals": n21s["proposals"], "evals": n21s["evals"],
                    "valid_hit": n21s["valid_hit"], "ties": n21s["ties"],
                    "best_R": n21s["best"]["R"], "lower": len(n21s["lower"]),
                    "exhaustive_small_cols": n21s["exhaustive_cols"],
                    "elapsed_s": n21s["elapsed_s"],
                    "scope": "all 882 single-entry edits, 2520 shears, 105 scalings, exhaustive single-column replacements for 12 low-count columns (5960 feasible vectors); all submitted to hitting test (except feasible columns guaranteed)",
                },
                "not_completed": "uniform sampling of large feasible single-col sets, n21 SA/ILS/beam/evolution waves stopped at FINALIZE",
                "conclusion": "no lower n21 factor found in completed sweeps; baseline Rphi 0.9468978101679006 remains best",
            },
        },
        "mixing_theory": {
            "F1_reduction": "Rphi_F1(W)=Rphi21+sum_s P_W(s) Rphi9(s); full n9 coset spectrum computed (343 syndromes): unique minimum Rphi9(0)=0.41896528721670934, second 0.49164382229636, max 0.86179073070993, Z9 coset rel spread 9.19e-16; hence every non-gauge F1 W is strictly worse than baseline; formula vs direct verified on zero/col5/col13/dense W (diff <=1e-11).",
            "F2_reduction": "B-first order Rphi_F2(U)=Rphi9+sum_{y in D9} p9(y) R21(-U y); verified vs direct B-first on zero/single/dense U (diff <=2.5e-11). New best is F2 with U[:,5]=-t* in B-first order.",
            "F2_natural_Afirst": "no reduction used; direct n30 trie natural-order F2 samples were not completed before FINALIZE",
        },
        "propagation": {
            "Delta_80": prop["Delta_80"],
            "improved_lengths_le_300": prop["improved_lengths"],
            "n_improved": prop["n_improved"],
            "n48_new": prop["n48_new"], "n51_new": prop["n51_new"],
            "periodic_examples": prop["periodic_n30_k_n21"],
            "rows": prop["rows"],
            "unchanged_examples": {
                "n42": "old 1.89379562033623841696815980771329477378 < n30_new+n12 = 1.924721499857065258...",
                "n45": "old 2.046286283289888741... < n30_new+n15 = 2.05311817561843637...",
                "n54": "old 2.452883900625853622... < n30_new+n24 = 2.465021692688...",
                "n57": "old 2.581280576387224736... < n30_new+n27 = 2.604747210443...",
                "n60": "old 2.713944323996266582... < n30_new+n30_new = 2.731266439134900108...",
            },
            "note": prop["note"],
        },
        "fresh_seeds": {
            "n9_sa": n9sa["seeds"],
            "coset_sa": csa["seeds"],
            "n30_mix_deterministic_tags": [940601, 940701, 940801, 940901, 940921, 940941],
        },
        "limitations": [
            "Finite/local/stochastic searches only; no global optimality proof for n21/n9/n30; no all-n proof; no unconditional Theta; corridor unchanged; EOH out of scope.",
            "FINALIZE received during remaining waves: exhaustive F2 single/two-entry sweep, n21 sampled/SA/ILS/beam/evolution, F1 waves and direct natural-order F2 samples were stopped/not completed.",
            "F2 natural A-first order has no product reduction; only B-first order F2 was exhaustively/reduction analysed.",
            "n21 large feasible single-column sets (~1.008M vectors) were not exhaustively enumerated; only low-count columns were exhaustive.",
            "Decimal Rphi/symmetry check for +t*/-t*: values agree to 30 digits and differ 3e-209 in Decimal220 from rounding order; tolerance 1e-170 check passes.",
        ],
        "files": sorted(p.name for p in OUT.iterdir()),
    }
    (OUT / "08_final_summary.json").write_text(json.dumps(summary, indent=1))
    (ROOT / "submission.json").write_text(json.dumps(summary, indent=1))

    R30 = val["decimal"]["R_phi"]
    R30_short = R30[:190]
    readme = f"""# Phase 94 - Pod E - member c7-e-w2

Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All work under `runs/phase94/pod_e_entropy/members/c7-e-w2/`. Fresh seeds new94xxxx.

## HEADLINE - NEW n30 RECORD independently validated (w1 candidate); propagation to 26 lengths

* **New n30 best** `K_new = [[U,K21],[K9,0]]` (B-first order; cols 0..8 = n9 coords y,
  cols 9..29 = n21 coords x), `U[:,5] = -t*`, `t*=(0,0,3,0,0,6,0)`.
  Rows identical to w1 `outputs/03_candidate_new_best.json::candidate_rows`.
* Independent validation: **28/28 PASS** (`outputs/05_validate_new_best.json`):
  rank **10**, pivots `[0,2,4,5,9,10,11,12,13,20]`;
  `D = 355543` distinct rows, `K_new D^T = 0`; built independently from factor cosets:
  `y5=0` (11 rows of D9) -> D21 (7721), `y5=+-1` (18+18 rows) -> coset21(+-t*) (7517 each);
  `11*7721 + 36*7517 = 355543`; weight histogram matches.
  **Full DIRECT hitting scan bad 0 / 282,475,248** (38 s, 8 workers).
* Exact Decimal (coset-trie additive formula, prec180):
  `R_phi = {R30}`
  `Delta vs baseline = {prop["Delta_80"]}`
  `R2 = {val["decimal"]["R2"]}` (> 0)
  `R_J = {val["decimal"]["R_J"]}`
  `R_full = {val["decimal"]["R_full"]}`
  `Ea = {val["decimal"]["Ea"]}`, `Z = {val["decimal"]["Z"]}`, `C_full = {val["decimal"]["C_full"]}`
* Direct float C trie over all 355543 rows: `R_phi 1.3656332195772753`,
  `R2 0.7568640988358473`; coset-additive formula `R_phi 1.3656332195672256`
  (diff 1.0e-11); exact Decimal `1.365633219567450054...`; w1 additive_float
  `1.3656332195674619` agrees to 1.2e-14.
* Coset mechanism: `R21(t*) = 0.9463024739082153692898300171208804309262...`
  `< R21(0) = 0.946897810168119208484...`; coset R2 `0.6308457233504686... > 0`.

## Baseline audit (36/36 PASS, `outputs/01_verify_baseline.json`)

K30 = blockdiag(K21 D7721 rank7 piv[0,1,2,3,4,7,11], KORDER n9 D47 rank3 piv[0,2,4]):
rank10, RREF self, piv `[0,1,2,3,4,7,11,21,23,25]`, `D30=362887=7721*47`,
D30 lex digest `b804b2de81b56d5147dc3bc70998f31a31d03e47309c2d2e4f9304027168ea71`
(matches w5/brief), weight hist convolution, D21 MITM (10|11) set-equal,
`D21 lex digest a2c86ba19b091cc5850fce7c3ebefb3672e0c75a17382a9ea8b7b39d3e007ec2`.
Hitting full direct: n21 bad 0/823542, n9 bad 0/342, n30 bad 0/282475248.
Exact Decimal baseline R_phi:
`{base["decimal"]["n30_Rphi_full"]}`
(brief token matches first 177 chars; remaining token tail is a working-precision
artifact, cf phase92/93 w5). R2 `{base["decimal"]["R2_80"]}` > 0.

## n21 coset search for lower targets (`outputs/06_*`)

* Exhaustive all targets of Hamming weight 0..3 (8359 targets): minimum = t* and -t*
  (size 7517, float R 0.9463024739079753), `n_below_tstar=0`; next best target
  `1.0027838771915976` > baseline 0.9468978101679006.
* Fresh-seed SA over all F7^7 targets: seeds 941101..941108, 90 s, **19,338 evals**,
  best = t*, `improved_on_tstar=False`.
* Conclusion: no lower coset target than t* found; no lower candidate noted.

## Factor searches - no lower n21 or n9

* **n9** (`outputs/02_n9_*`): structural exhaustive single-column 286 feasible canon,
  single-entry 162, two-entry 12636, shear 432, scaling 45 -> 0 lower, best baseline
  0.41896528721670934. Two-column over per-column feasible products: 30,308 proposals,
  6,272 valid -> 0 lower. Three-column over products: 1,514,136 proposals, 52,160 valid
  evals -> 0 lower. Fresh-seed SA 8 workers seeds 940211..940218, 60 s, **350,398 evals**
  -> 0 below baseline.
* **n21** (`outputs/03_n21_struct.json`, `outputs/00_feasibility_counts.log`):
  exact feasible single-column canonical replacement total **1,014,380** across 21
  columns (sizes {n21s["feasible_sizes"]}).
  Exhaustive sweep: 9,467 proposals, 7,638 evals valid -> **0 lower**, 66 ties, best
  baseline 0.9468978101679006; includes all 882 single-entry edits, 2,520 shears,
  105 scalings, and exhaustive single-column replacements for all 12 low-count columns
  ({n21s["exhaustive_cols"]}).
  Not completed at FINALIZE: sampling of large feasible columns (~1.008M vectors),
  n21 SA/ILS/beam/evolution waves.

## F1/F2 mixing reduction and new-best interpretation (`scripts/mix94.py`)

* Hitting/Fourier identity: cosets of K21 and K9 have equal u^wt mass
  (Z9 coset rel spread 9.19e-16).
* F1 `[[K21,0],[W,K9]]` in natural A-then-B order:
  `R_phi(W)=R_phi21+sum_s P_W(s) R_phi9(s)`. Complete n9 coset spectrum (343 syndromes):
  unique minimum at s=0 `0.41896528721670934`, second `0.49164382229636`,
  max `0.86179073070993`. Hence every non-gauge F1 W is strictly worse than baseline;
  formula vs direct C trie verified on zero/col5/col13/dense W (diff <=1e-11).
* F2 `[[K21,U],[0,K9]]` in **B-first** order:
  `R_phi(U)=R_phi9+sum_{{y in D9}} p9(y) R21(-U y)`; verified vs direct B-first
  trie on zero/single/dense U (diff <=2.5e-11). The new best is exactly F2 with
  `U[:,5]=-t*`; it is the first improvement over the baseline n30.
* F2 natural A-first order has no product reduction; direct natural-order samples
  were not completed before FINALIZE.

## Propagation of Delta (exact additive DP, `outputs/07_propagation.json`)

Delta = {prop["Delta_80"]}.
`R_phi` additive for direct sums; valid compositions include `n30_new (+) k*n21`
and products of `n30_new`.

* **Improved lengths <= 300** (26): `{prop["improved_lengths"]}`;
  every one lowers by exactly Delta.
* n48 new = `{prop["n48_new"]}`
* n51 new = `{prop["n51_new"]}`
* Periodic `n30_new (+) k*n21`: `R = R30_new + k*R21`; lowers by Delta for all k>=0
  (k=1 is n51=2.31253102973556926259560603530447869623..., k=2 is n72
  3.2594288399036884710796859391...).
* Unchanged records: n42 (old 1.8937956203 < n30'+n12 1.9247215),
  n45 (2.0462862833 < n30'+n15 2.0531182), n54 (2.4528839006 < n30'+n24 2.4650217),
  n57 (2.5812805764 < n30'+n27 2.6047472),
  n60 (2.7139443240 < n30'^2 2.7312664391), and n24,n27,n33,n36,n39,n63.
* Full table of 26 improved lengths with compositions and Decimal80 values in JSON.

## Scripts / outputs

* `scripts/01_verify_baseline.py`, `scripts/hitter.py` - baseline 36/36 audit + parallel direct hitting.
* `scripts/lib94.py`, `scripts/codes94.py`, `scripts/solver94.py` - D7721/K9 constants,
  MITM DEngine, C-trie wrapper, general hitting-feasibility solver.
* `scripts/02_n9_search.py` - n9 exhaustive structural/two-col/tri-col + SA; outputs `02_n9_*`.
* `scripts/03_n21_search.py` - n21 exhaustive struct + sample/SA/ILS/beam/evolution modes;
  outputs `03_n21_struct.json` (other modes not run before FINALIZE).
* `scripts/mix94.py`, `scripts/04_n30_mix.py` - F1/F2 evaluators and waves (theorem/cosets/
  f1wave/f2exh/f2random/f2natural modes; only mix94.py checks run inline, f2exh stopped
  at FINALIZE).
* `scripts/05_validate_candidate.py` - 28/28 new-best validation, Decimal180/220 convention.
* `scripts/06_coset_search.py` - lowweight exhaustive + SA target search.
* `scripts/07_propagation.py`, `scripts/08_finalize.py` - propagation and final roll-up.
* `outputs/01_verify_baseline.*`, `02_n9_*`, `03_n21_struct.*`, `04_f2exh.log` (stopped),
  `05_validate_new_best.*`, `06_coset_*`, `07_propagation.json`, `08_final_summary.json`.

## Honest limitations

Finite/local/stochastic searches only; no global optimality proof for n21/n9/n30; no
all-n proof; no unconditional Theta; corridor unchanged; EOH out of scope. FINALIZE
arrived during remaining waves: exhaustive F2 single/two-entry sweep, n21
sampled/SA/ILS/beam/evolution, F1 waves and direct natural-order F2 samples were
stopped/not completed. Decimal symmetry of +t*/-t* differs by 3e-209 from rounding
order (tolerance check 1e-170 passes); exact Rphi computed fresh.
"""
    (ROOT / "README.md").write_text(readme)

    submd = f"""# c7-e-w2 Phase 94 submission (FINAL)

**Status: FINAL_COMPLETE.** New lower n30 record independently validated.

## Result

* New n30 best `K_new=[[U,K21],[K9,0]]` B-first, `U[:,5]=-t*`, `t*=(0,0,3,0,0,6,0)`
  (w1 candidate, rows identical).
* Validation **28/28 PASS**: rank10, pivots [0,2,4,5,9,10,11,12,13,20], D=355543
  distinct, kernel ok, full direct hitting **bad 0 / 282,475,248**, direct 30-coord
  C trie over all 355543 rows, exact Decimal.
* Exact Rphi = `{R30}`
* Delta vs baseline exact = `{prop["Delta_80"]}`
* R2 = `{val["decimal"]["R2"]}` > 0; RJ = `{val["decimal"]["R_J"]}`;
  Rfull = `{val["decimal"]["R_full"]}`.
* Coset lower value: `R21(t*)=R21(-t*) = 0.9463024739082153692898300171208804309262...`
  < `R21(0)=0.946897810168119208484...`; coset R2=0.6308457233504686...>0.
* Propagation: delta lowers **26 lengths <=300**:
  `{prop["improved_lengths"]}`; n48 new `{prop["n48_new"]}`,
  n51 new `{prop["n51_new"]}`, periodic n30_new(+)k*n21 lowers by Delta.
  n42,n45,n54,n57,n60 and all other records unchanged.
* No lower n9 factor (exhaustive tri/counts + 350,398 SA evals), no lower n21 factor
  in completed sweeps (7,638 evals exhaustive struct, 1,014,380 feasible single-col
  vectors identified), no lower n21 coset target than t* (weight<=3 exhaustive
  8,359 targets + 19,338 SA evals).
* Baseline audit 36/36 PASS (rank/D/hitting/digests/Decimal).
* Limitations: finite/local searches; remaining waves stopped at FINALIZE
  (F2 single/two-entry exhaustive, n21 sampled/SA/ILS/beam/evolution, F1 waves,
  natural-order F2 samples); no global optimality proof; no all-n proof; no
  unconditional Theta; corridor unchanged; EOH out of scope.
"""
    (ROOT / "submission.md").write_text(submd)
    print("wrote README.md submission.json submission.md 08_final_summary.json")


if __name__ == "__main__":
    main()
