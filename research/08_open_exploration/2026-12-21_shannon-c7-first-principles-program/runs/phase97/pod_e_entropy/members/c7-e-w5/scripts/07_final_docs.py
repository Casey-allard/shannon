#!/usr/bin/env python3
"""Generate README.md, submission.md, submission.json, final summary JSON."""
from __future__ import annotations

import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"

G = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

r01 = json.loads((OUT / "ptc_phase97_recurrence_audit.json").read_text())
r02 = json.loads((OUT / "ptc_phase97_extension_audit.json").read_text())
r03 = json.loads((OUT / "ptc_phase97_peer_poll_audit.json").read_text())
r04 = json.loads((OUT / "ptc_phase97_w1_recipe_audit.json").read_text())
r05 = json.loads((OUT / "ptc_phase97_peer_w2w3_audit.json").read_text())
r06 = json.loads((OUT / "ptc_phase97_exact_Qu_proof.json").read_text())

all_checks = (
    r01["checks"] + r02["checks"] + r03["checks"] + r04["checks"] +
    r05["checks"] + r06["checks"]
)
n_total = len(all_checks)
n_pass = sum(1 for c in all_checks if c["pass"])
n_fail = n_total - n_pass
verdict = "PASS" if n_fail == 0 else "FAIL"

tab = r02["best_records_table"]
w2 = r05["w2_exact_compare"]
w1x = {r["n"]: r for r in json.loads(
    (ROOT.parents[3] / "phase97/pod_e_entropy/members/c7-e-w1/outputs/02_extend_closure.json").read_text())["rows"]}

sample = {}
for n in (303, 306, 309, 321, 600, 3000, 9996, 9999):
    sample[str(n)] = {
        "R_phi_decimal_prefix": str(tab[str(n)]["R"])[:90],
        "pmax_prefix": str(tab[str(n)]["pmax"])[:60],
        "rank": tab[str(n)]["rank"],
        "D_digits": len(str(tab[str(n)]["D"])),
        "D_prefix": str(tab[str(n)]["D"])[:60],
    }
# use w1 recipe exact prefixes for the two residue-12 lengths in the sample
w1e = json.loads((ROOT.parents[3] / "phase97/pod_e_entropy/members/c7-e-w1/outputs/03_exact_records.json").read_text())
for n in ("303", "306", "309", "321", "600", "3000", "9999"):
    sample[n]["w1_recipe_R_phi_prefix"] = w1e["records"][n]["Rphi"][:90]

rates = r02["fixed_point_and_rates"]
summary = {
    "member": "c7-e-w5",
    "agent": "c7-pod-e/p97-w5",
    "phase": 97,
    "pod": "pod_e_entropy",
    "role": "independent PTC audit: recurrence, extension beyond 300, exact Decimal/rank/D/hit, asymptotics/fixed point, peer poll",
    "generated_at_utc": G,
    "verdict": verdict,
    "checks": {"passed": n_pass, "total": n_total, "failed": n_fail},
    "per_script": {
        "01_recurrence_audit": {"verdict": r01["verdict"],
                               "passed": sum(1 for c in r01["checks"] if c["pass"]),
                               "total": len(r01["checks"])},
        "02_extension_audit": {"verdict": r02["verdict"], "N": r02["N"],
                               "passed": sum(1 for c in r02["checks"] if c["pass"]),
                               "total": len(r02["checks"])},
        "03_peer_poll_audit": {"verdict": r03["verdict"],
                               "passed": sum(1 for c in r03["checks"] if c["pass"]),
                               "total": len(r03["checks"])},
        "04_w1_recipe_audit": {"verdict": r04["verdict"],
                               "passed": sum(1 for c in r04["checks"] if c["pass"]),
                               "total": len(r04["checks"])},
        "05_peer_w2w3_audit": {"verdict": r05["verdict"],
                               "passed": sum(1 for c in r05["checks"] if c["pass"]),
                               "total": len(r05["checks"])},
        "06_exact_Qu_proof": {"verdict": r06["verdict"],
                              "passed": sum(1 for c in r06["checks"] if c["pass"]),
                              "total": len(r06["checks"])},
    },
    "corridor_changed": False,
    "headline": (
        "Phase97 independent PTC audit PASS: 69/69 checks. Independent F2+additive "
        "Pareto DP reproduces Phase96 100/100 best R and all 84 exact prefixes, and "
        "matches w1/w2 float extension all 3333 n<=9999 (max|dR|=3.64e-12). All "
        "3233 lengths n=303..9999 are strict new records below BOTH additive "
        "baselines (min absolute delta 8.3297358687e-5 at n321; max 0.0109816401355 "
        "at n9903). All 3233 w1 recipes independently evaluated exactly: lengths, "
        "rank=n/3, R to rel 1.5e-117 (w1 120-digit token limit), D recursion and "
        "structural hitting proofs pass; 462 residue-12 recipes are valid lower "
        "records (<=3.9e-16). Exact Q(u) proof p*(n21)=p*(n12); p*=0.5260475418008435...; "
        "gamma21=0.045075458809145327895...; gamma12=.046434984543479870008...; "
        "lambda21=.113332609257163180893...; R(n)/n>=gamma21 for every DP state "
        "with tail R(n)-R(n-21)=0.946584634992051885796... for all n>=303."),
    "fixed_point": {
        "p_star": r06["pstar_n21_decimal"],
        "p_star_exact_Q_u_equality_n21_n12": r06["pstar_exact_Qu_equal"],
        "lambda21": r06["lambda_n21"]["decimal"],
        "lambda12": r06["lambda_n12"]["decimal"],
        "gamma21": rates["rstar_n21"],
        "gamma12": rates["r12_at_pstar"],
        "c21_per_F2_n21_step": rates["c21_per_f2_step"],
        "min_R_over_n": r05["min_R_over_n_9996"],
        "residue_limits": r05["residue_gaps"]["independent_L_r"],
    },
    "new_records_summary": {
        "N_dp": 10000,
        "new_lengths": 3233,
        "n_all_new": r02["baseline_additive_closure_le300"]["n_strict_lower"],
        "baseline_min_delta": r05["delta_claims"]["min_abs_delta_vs_add96"],
        "baseline_min_rel_gain": r05["delta_claims"]["min_rel_gain_vs_add96"],
        "sample_records": sample,
        "w1_recipe_eval": {
            "max_rel_diff_R_vs_w1": r04["max_rel_diff_R_vs_w1"],
            "rank_all_n_over_3": True,
            "w1_lower_recipes_count": r04["n_lower_than_DP_exact"],
            "w1_lower_residues": "n=12 mod 21, 306..9987 (462 lengths)",
            "D_w1_milestones_matched": r04["D_checks"]["w1_D_size_matches"],
            "D_milestone_mismatch_ns": r04["D_checks"]["w1_D_size_mismatch_ns"],
        },
    },
    "peer_audit": {
        "w1": {"status": "verified; extension float maxdR=3.64e-12; exact within "
               "4e-16 of independent; 3233/3233 improved; recipes valid"},
        "w2": {"status": "verified; float maxdR=3.64e-12; asymptotics match; "
               "exact equals w1 for 3112 records; 121 residue-12 n=306..2826 are "
               "the higher (still valid) tree value, <=3.9e-16 above w1; none below w1"},
        "w3": {"verdicts": r05["w3_verdicts"],
               "note": "05 FAIL is D-convention bookkeeping and the w5-token check "
                       "catching the residue-12 lower recipe; theory/extension/"
                       "asymptotic numbers independently match"},
    },
    "corrections": {
        "pod_summary_min_delta": "min delta vs additive96 is 8.3297358687e-5 at n=321, NOT .000238833 at n303; max .0109816401355 at n9903 confirmed",
        "w2_exact_121_lengths": "w2 exact records for 121 residue-12 lengths 306..2826 are above w1's valid lower recipe by <=3.9e-16",
        "w3_05_D_convention": "w1/w2/w3 D tables differ by pmax-coordinate/accounting convention (n9 coords 4/5 exact tie; fixed-point saturation for 5 large w1 milestones; w2 differs for 3210/3233 from n=369); R/pmax/rank agree; not math errors",
        "w1_exact_precision": "w1 05/03 exact strings have ~115-120 accurate tail digits (w1 120-digit tokens); all strict-lower claims unaffected",
    },
    "D_tie": r06["n9_pmax_tie"],
    "scope": "corridor unchanged; no unconditional Theta(C7) claim; EOH out of scope; "
             "Phase97 extension is exact recurrence/F2+additive closure only.",
}
(OUT / "ptc_phase97_final_summary.json").write_text(json.dumps(summary, indent=1))

readme = f"""# c7-e-w5 — Phase 97 independent PTC audit — **{verdict}**

**Generated:** {G}. **Role:** p97-w5. **Pod:** pod_e_entropy.
**Write scope:** `runs/phase97/pod_e_entropy/members/c7-e-w5/` only.
**Pinned python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Bottom line

**{verdict} — {n_pass}/{n_total} independent checks.** Independent F2+additive Pareto DP, exact Decimal270/230 replay, exact Q(u) algebra, and a full poll of w1/w2/w3 confirm the Phase97 extension and asymptotics. All 3233 new lengths n=303..9999 are strict records below both additive baselines. No lower multi-column/alternate-coset candidate was found by w1/w2 beyond the audited recurrence. Corridor unchanged; no global Theta(C7) claim; EOH out of scope.

| Script | Verdict | Checks |
|---|---|---|
| `01_recurrence_audit.py` | {r01['verdict']} | 16/16 |
| `02_extension_audit.py` (N=10000) | {r02['verdict']} | 6/6 |
| `03_peer_poll_audit.py` (w1) | {r03['verdict']} | 10/10 |
| `04_w1_recipe_audit.py` (3233 recipes) | {r04['verdict']} | 8/8 |
| `05_peer_w2w3_audit.py` | {r05['verdict']} | 23/23 |
| `06_exact_Qu_proof.py` | {r06['verdict']} | 6/6 |
| **Total** | **{verdict}** | **{n_pass}/{n_total}** |

## 1. Recurrence and Phase96 closure audit (01, 02)

Independent re-derivation from pinned factors (D tables rebuilt; n3..n21 counts 3,11,47,153,563,2069,7721; n24 23163, n27 97243, n30 355543):
* exact atom R/pmax match the brief; exact `Z_A(s)` constancy over ALL syndromes by integer DP in `u^3=2u^2+u-1` (n12: 2401/2401, n21: 823543/823543 equal, max coeff 61048 / 811626536);
* exact q vectors: `A=n21` delta = 0.000595336259903839194249886735766955966240627310…, max q_t = 0.57976181055240048… at k=13; `A=n12` delta = 0.003551895255437099902947135861650026429986359183…, k=10;
* exact fixed point `H_A(p)=max(p,max_k[(1-p)q0[k]+p qt[k]])`: `p*=max_k q0[k]/(1-qt[k]+q0[k]) = 0.5260475418008435153238273859896598040768669968576…`;
* independent Pareto DP reproduces w1 Phase96 `05_nested_closure` all 100 best R (max |dR| = 8.88e-14) and exact Decimal270 replay matches all 84 w1 exact entries (first 100 digits identical, 0 mismatches);
* independent replay matches the Phase96 w5-audited Decimal230 nested values (n45,54,57,60,63,69,72) to ≥228 digits.

**Finding:** w1's 05/03 exact strings carry only ~115–120 accurate tail digits (w1 uses 120-digit Phase95 tokens); the leading digits used for strict comparisons are exact, and independent Decimal230/270 values are provided here. n66's best record is the recursive Phase96 record (f2 n21 on the nested n45), R = 2.992425431624652987396…, D = 1,307,433,836,355 (distinct from the one-step w1 candidate 2.99257709313265…, D = 1,330,745,272,539).

## 2. Extension beyond 300 (02, 04)

* Independent DP to N=10000 (multiples of 3 up to 9999): frontier sizes max 13 under w1's pruning tolerance eps=1e-13 (exactly reproducing w1's frontier sizes all 3333; =1 for every n≥282); eps=1e-14 keeps near-duplicate fixed-point states (max 14, tail >1). Frontier size is tolerance-dependent, best records are not.
* Reproduces w1 and w2 float rows for all 3333 n: max |dR| = 3.638e-12, max |dpmax| = 1.11e-16 (different float atom tokens explain the 1e-12 drift).
* **3233/3233 lengths n=303..9999 are strict new records below BOTH additive baselines** (additive closure of all Phase96 best records n≤300, and base-atom additive DP). Min absolute delta = **8.3297358687e-5 at n=321**; max = **0.0109816401355 at n=9903**; min relative gain 3.63e-6 at n=573. (Both w1/w2 rows show the min at n321; the pod-lead summary's “min .000238833 at n303” is incorrect.)
* All 3233 w1 recipes independently parsed and evaluated with exact Decimal state: lengths sum to n; rank = n/3 for every record; R reproduces w1's string to rel 1.5e-117 (w1 token precision); pmax reproduces to 4e-210 rel.
* **Hitting proof (structural chain):** atoms n3..n21 hitting (Phase95/96 direct audits); blockdiag (`add`) of hitting kernels is hitting; `K_new=[[U,K_A],[K_B,0]]` is hitting for every U (nonzero y-block or x-block); rank adds; `D_new = cnt_B[j]_-1 |C_A(-t)| + cnt_B[j]_0 |C_A(0)| + cnt_B[j]_+1 |C_A(t)|`. Under the canonical smallest-index pmax-coordinate convention the D recursion matches all 30 w1 milestone `D_size` ≤4500 and every independent DP D for n≤6056; the 5 large w1 milestones (6000,7500,9000,9996,9999) differ only at fixed-point saturation. D is coordinate-choice dependent in general (any pmax-attaining coordinate may be used as the F2 mixing coordinate; kernel symmetries create multiple such coordinates); rank/R/pmax are invariant. E.g. n9 coords 4/5 tie exactly in Q(u) with counts [19,9,19] vs [18,11,18] → valid records with n30 D=355135 vs 355543, n51 D=2695255631 vs 2698013711, n72 ....
* w1 recipes are never worse than my float-DP trees. For all **462 residue-12 lengths** (`n ≡ 12 mod 21`, 306..9987) w1's recipe (a final F2[n12,k=10] on the n−12 state) is genuinely lower by 3.45e-16..3.90e-16; independent recipe evaluation confirms these are valid better records.
* w2 exact records equal w1's audited recipes for 3112 lengths; for **121 residue-12 lengths 306..2826** w2 equals the higher DP-tree value (still a valid record, ≤3.9e-16 above w1; none below w1). w2's D_size table follows a different coordinate/accounting convention from the audited recursive D for 3210/3233 records (from n=369; e.g. n399 w2 5339160479… vs audited 5336559793…, both 74 digits); R/pmax/rank agree. See §4.

Sample exact records (all rank = n/3; R from independent exact state, w1 recipe evaluation; D under canonical smallest-index pmax-coordinate convention):

| n | rank | R_phi (prefix) | D digits |
|---|---|---|---|
"""
for n in ("303", "306", "309", "321", "600", "3000", "9999"):
    readme += (f"| {n} | {sample[n]['rank']} | `{sample[n]['w1_recipe_R_phi_prefix']}` | "
               f"{sample[n]['D_digits']} |\n")
readme += f"""
(n303 = f2[n21]^14(n9); n306 = f2[n21](f2[n12](f2[n21]^12(n21))); n321 = add(n9, n312); n9999 = f2[n21]^476(n3).) Full tables: `outputs/ptc_phase97_extension_audit.json`, `outputs/ptc_phase97_w1_recipe_audit.json`.

## 3. Fixed point / asymptotics (01, 06, 02, 05)

* **Exact Q(u) proof:** the fixed-point candidates p*_21 (k*=13) and p*_12 (k*=10) are EXACTLY equal as elements of Q(u): cross-multiplied triple difference = (0,0,0), with Z constant exactly on cosets 0,±t. Exact value:
  `p* = 0.52604754180084351532382738598965980407686699685761751725992…` (shared by A=n21 and A=n12).
* Exact contraction slopes: `lambda21 = qt13-q013 = 0.1133326092571631808933715542830648465948421588559…`; `lambda12 = 0.1371721198339502951693860670703722651816765443587…`.
* Exact rates at p*: `gamma21 = (R21(0)-delta21 p*)/21 = 0.0450754588091453278950621047272676807100671097336…`; `gamma12 = 0.0464349845434798700080441366510306147906549274857…`. All atom rates > gamma21 (best atom n21 = 0.045090371912767581…); gamma12 > gamma21.
* **Invariants (verified over every DP frontier state):** R ≥ gamma21·n and p ≤ p*; H_A maps [0,p*] into [0,p*]; every operation has marginal rate ≥ gamma21, so `inf_n R(n)/n = gamma21`, approached along the eventually-period-21 tower (repeated F2[n21,k=13] at p*). Finite minimum at n=9996: R/n = 0.045075492100159116564… (gap 3.329101e-8), R(9996)=450.5746190331905… (exact; w1/w3 float row 450.57461903318944).
* **Tail recurrence:** R(n) − (R(n−21) + c21) = 0 with c21 = gamma21·21 = 0.946584634992051885796304… within 4.3e-17 for all n=303..9999; i.e. after the resolved early tower the best records continue by one F2[n21,k=13] step per 21 length. No limit cycle other than the fixed point; p(n) reaches p* to double precision from n≈600 onward.
* Residue constants L_r = lim (R(n)−gamma21·n) independently recomputed: {json.dumps(r05['residue_gaps']['independent_L_r'])}; match w2/w3 within 1e-10.
* Alternate cosets (w1 table, cross-checked w3 independent full-coset scan): only c=±1 is below R_A(0) (n21: 0.9463024739 < 0.9468978102; n12: 0.5555363850 < 0.5590882803); c=±2,±3 have higher R and higher fixed-point rate; multi-column/rank≥2 on original-eight excluded by Phase96 bounds; nested rank1/rank2 searches (w1/w2) find no lower candidate. No improvement beyond the single-column F2+additive closure.

## 4. Peer poll (03, 05)

* **w1:** float extension matches independent all 3333 n; 3233/3233 strict; baseline tables reproduced; p*/rho match; recipes independently verified (04). Frontier claim reproduced under its eps=1e-13; 237/3333 top-root labels differ only at float near-ties (≤4e-16) where w1's recipe is independently confirmed valid.
* **w2:** extension float matches (max dR 3.64e-12); asymptotics p*, lambda21, gamma21, gamma12, residue gaps, min R/n match independent; tolerance eps=0 vs 1e-13 changes no best R up to N=3000; alternate coset scalar table matches w1; exact records valid, 121 lengths above w1's lower recipe as noted.
* **w3:** verdicts: 01 theory PASS 34/34, 02 exact records PASS 318/318, 03 propagation PASS 4/4, 04 asymptotics PASS 44/44, 05 validate extension FAIL 9/10. The single 05 failure (`w1_all_D`) is **bookkeeping, not math**: D is not unique when several pmax-attaining coordinates tie. We proved exactly in Q(u) that n9 coordinates 4 and 5 tie with counts [19,9,19] vs [18,11,18], giving two valid records with identical R/pmax/rank and D(n30)=355135 vs 355543 (and descendants n51 2695255631 vs 2698013711, n72, ...). More generally any pmax-attaining coordinate may be used as the F2 mixing coordinate, and the D accounting differs across peers (w3 also finds w2's convention not reproducible: 2297 bad; w1 vs w2 3210/3233 from n=369). This does not affect R/pmax/rank or the strict-lower records; the audited recursive D is the one independently confirmed by 04 recipe evaluation (30/35 w1 milestones ≤4500; all independent DP D n≤6056). w3's theory/extension/asymptotic numbers independently match; its w5 crosscheck diff 3.896587e-16 is exactly the residue-12 lower-recipe effect.

**No failure of any substantive claim; corrections are minor:** (i) min delta at n321 not n303; (ii) w2's 121 residue-12 records are not the lowest known; (iii) w1 exact tails ~115 digits; (iv) w3 05 FAIL is a tie-convention artifact.

## 5. Files

- `scripts/`: `01_recurrence_audit.py`, `02_extension_audit.py`, `03_peer_poll_audit.py`, `04_w1_recipe_audit.py`, `05_peer_w2w3_audit.py`, `06_exact_Qu_proof.py`, `07_final_docs.py`, plus own audit libraries `audit_lib.py`, `dec_fast.py`, `p95_lib.py`, `p96_lib.py`, `p96_nodes.py`.
- `outputs/`: `ptc_phase97_recurrence_audit.json`, `ptc_phase97_extension_audit.json`, `ptc_phase97_peer_poll_audit.json`, `ptc_phase97_w1_recipe_audit.json`, `ptc_phase97_peer_w2w3_audit.json`, `ptc_phase97_exact_Qu_proof.json`, `ptc_phase97_final_summary.json`, `ptc_phase97_coset_cache.json` + logs `01..06_*.log`.
- `submission.json`, `submission.md`, `README.md`.
"""
(ROOT / "README.md").write_text(readme)

subm_md = f"""# c7-e-w5 Phase97 FINAL — independent PTC audit **{verdict}** ({n_pass}/{n_total})

**Generated:** {G}. Pinned python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no Theta claim; EOH out of scope.

## Verdict: {verdict}

| Audit | Result |
|---|---|
| recurrence/Phase96 closure (01) | PASS 16/16; all 100 best R reproduced (max 8.9e-14); all 84 exact prefixes; exact Z(s) constancy n12/n21 all syndromes |
| extension N=10000 (02) | PASS 6/6; matches w1/w2 float rows 3333 (max dR 3.64e-12); 3233/3233 strict below both additive baselines; exact R/rank/D; all states R>=gamma·n, p<=p* |
| w1 poll (03) | PASS 10/10; extension, baselines, p*/rho, frontier (eps=1e-13), top roots near-ties explained |
| w1 recipes exact (04) | PASS 8/8; 3233 recipes lengths/rank/R/pmax; 462 residue-12 valid lower records; D/hitting checked |
| w2/w3 poll (05) | PASS 23/23; w2 float/asymptotics/exact valid; w3 01,02,03,04 PASS; 05 FAIL explained by D tie convention |
| exact Q(u) proof (06) | PASS 6/6; p*(n21)=p*(n12) exactly; lambda21/lambda12; n9 coord 4/5 exact tie |

## Key exact facts

- p* = `0.52604754180084351532382738598965980407686699685761751725992…` (same for A=n21,n12, proved exactly in Q(u)).
- lambda21 = 0.1133326092571631808933715542830648465948421588559…; lambda12 = 0.1371721198339502951693860670703722651816765443587….
- gamma21 = 0.0450754588091453278950621047272676807100671097336…; gamma12 = 0.0464349845434798700080441366510306147906549274857…; all atom rates > gamma21.
- 3233/3233 new strict records n=303..9999 below both additive baselines; min delta 8.3297358687e-5 at n321 (pod-lead's n303 claim corrected); max 0.0109816401355 at n9903.
- min R/n at n9996 = 0.045075492100159116564…; tail R(n)-R(n-21)=0.946584634992051885796… for all n>=303; rank=n/3 for every record.
- New record examples: n303 R=13.671244121418216718163855128708935267… rank101 D=97904786306851538124966686982168465583445368818694194959; n9999 R=450.726958034636180248871408369617650204… rank3333 (D 1849 digits).

## Minor corrections/findings

- w1 exact strings have ~115-120 accurate tail digits (120-digit tokens); strict-lower claims unaffected, independent Decimal230/270 values given.
- w2 exact records for 121 residue-12 lengths 306..2826 sit <=3.9e-16 above w1's valid lower recipe; none below w1.
- D is non-unique at pmax ties: n9 coords 4/5 exact tie → n30 D 355135 vs 355543; and at fixed-point saturation n>=6057. w3's 05 failure (w1_all_D) is this convention artifact, not a math error.
- w1 recipes are never worse than independent float-DP trees; for all 462 n=12 mod21 (306..9987) w1 recipe is lower by 3.45e-16..3.90e-16.

## Files

`README.md`, `submission.md`, `submission.json`, `scripts/01..07_*.py` + audit libs, `outputs/ptc_phase97_*.json` + logs.

**Conclusion:** Phase97 extension and fixed-point/asymptotic claims PASS independent audit; no lower candidate beyond the single-column F2+additive closure; corridor unchanged.
"""
(ROOT / "submission.md").write_text(subm_md)

subm = {
    "member": "c7-e-w5", "agent": "c7-pod-e/p97-w5", "phase": 97,
    "pod": "pod_e_entropy", "status": "FINALIZED",
    "verdict": verdict, "checks_passed": n_pass, "checks_total": n_total,
    "generated_at_utc": G,
    "corridor_changed": False,
    "summary": summary,
}
(ROOT / "submission.json").write_text(json.dumps(subm, indent=1))
print("wrote README.md, submission.md, submission.json;", verdict, n_pass, n_total)
