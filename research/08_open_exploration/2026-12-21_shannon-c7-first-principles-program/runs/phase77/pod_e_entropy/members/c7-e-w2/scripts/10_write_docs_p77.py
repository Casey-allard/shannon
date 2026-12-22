#!/usr/bin/env python3
"""Build README.md, submission.json and outputs/final_summary.json for p77-w2
from the generated validation/collection JSON files."""
import json, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUT = MEMBER / "outputs"
def J(n): return json.loads((OUT / n).read_text())
val = J("validation_newbest_own_D7721.json")
base = J("01_baseline_verification.json")
peer = J("validation_peer_w1_D7015.json")
bo = J("best_overall.json")
audit = J("order_neighborhood_audit.json")
ws = J("worker_summary.json")
best = bo["best"]; K = val["K"]
rows = "\n".join("[" + ", ".join(str(x) for x in r) + "]" for r in K)
st = val["stats"]
cnt = ws["counts_total"]
summary = {
  "member": "c7-pod-e/p77-w2", "phase": 77, "pod": "pod_e_entropy",
  "timeline_tree": "tree-6be26c8968d658d3", "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
  "status": "completed finite deep multi-start search + independent exact validation; NOT a global-optimality/all-n proof; corridor unchanged",
  "baseline_verified": {"label": "preferred w1-stateK D7633 (pivots [0,1,2,3,4,5,13])",
    "validation_file": "outputs/01_baseline_verification.json", "checks": f"{base['n_pass']}/{base['n_checks']} PASS", "all_pass": base["all_pass"],
    "rank": 7, "pivots": base["pivots"], "D": base["D"], "hitting_bad": base["hit_bad_staged"],
    "R_phi": base["stats"]["R_phi"], "R2": base["stats"]["R2"], "R_J": base["stats"]["R_J"], "R_full": base["stats"]["R_full"],
    "decimal80_R_phi": base["decimal80"]["R_phi"], "decimal80_R2": base["decimal80"]["R2"]},
  "best": {"label": "phase77_w2_newbest_D7721 (identical to peer w1 outputs/newbest_candidate.json)",
    "record_file": "outputs/00_newbest_own_D7721.json", "validation_file": "outputs/validation_newbest_own_D7721.json",
    "validation_checks": f"{val['n_pass']}/{val['n_checks']} PASS", "all_pass": val["all_pass"],
    "K": K, "rank": 7, "pivots": val["pivots"], "D": val["D"],
    "hitting_bad_staged": val["hit_bad_staged"], "hitting_brute": val["hitting_brute"],
    "w3_hitting_brute": val["checks"][7]["detail"],
    "R_phi": st["R_phi"], "R2": st["R2"], "R_J": st["R_J"], "R_full": st["R_full"],
    "E_a": st["E_a"], "target": st["target"], "C_full": st["C_full"], "Z": st["Z"],
    "decimal80_R_phi": val["decimal80"]["R_phi"], "decimal80_R2": val["decimal80"]["R2"],
    "delta_R_phi_vs_brief_baseline": st["R_phi"] - 0.9594114929005704,
    "delta_R_phi_vs_w1_D7015": st["R_phi"] - peer["R_phi"],
    "delta_R2_vs_brief_baseline": st["R2"] - 0.6098371161027787,
    "delta_RJ_vs_brief_baseline": st["R_J"] - 0.43516182021390915,
    "source": "own wave3 colfull pcfA (column 6 replacement from peer w1 D7015 candidate), exact-evaluated and subsequently matched by peer w1 newbest_candidate.json (same K)"},
  "peer_best_D7015": {"validation_file": "outputs/validation_peer_w1_D7015.json", "checks": f"{peer['n_pass']}/{peer['n_checks']} PASS", "all_pass": peer["all_pass"],
    "source": "c7-e-w1/outputs/newbest_candidate.json", "K": peer["K"], "rank": 7, "pivots": peer["pivots"], "D": peer["D"],
    "R_phi": peer["R_phi"], "R2": peer["R2"], "R_J": peer["R_J"], "R_full": peer["R_full"],
    "decimal80_R_phi": peer["decimal80"]["R_phi"], "decimal80_R2": peer["decimal80"]["R2"]},
  "structural_tie_Kb": {"file": "outputs/00_tie_candidate_Kb.json", "found_by": "wave1 colsa1",
    "note": "different kernel D7633 (set symmetric difference 14188 vs baseline, 539 common, identical weight histogram) whose Decimal80 R_phi and R2 equal the baseline to all printed digits; not a strict improvement",
    "R_phi_float": 0.9594114929005704, "D": 7633},
  "wide_order_neighborhood_audit": {"file": "outputs/order_neighborhood_audit.json", "n_neighbours": audit["n_neighbours"],
    "improving_count": audit["improving_count"], "strict_local_optimum_wide": audit["strict_local_optimum_wide"],
    "note": "820 swaps/insertions/reversals at identity order of D7721; no neighbour lower by >1e-13"},
  "search": {"waves": ["wave1 02:24:23-02:28:58 11 workers 250s seed baseline", "wave2 02:30:22-02:33:38 15 workers 170s seed baseline+Kb", "wave3 02:33:57-02:36:22 13 workers 100s seed peer w1 D7015 + peer_poll"],
    "total_counts_saved_states_and_specials": cnt,
    "n_workers_states_listed": len(ws["workers"]),
    "peer_poll": {"polls_final": 1, "n_exact_evaluated_final": 330, "best_peer_R_phi": 0.9468978101681209, "best_peer_D": 7721},
    "collector": {"records_collected": bo["n_records_collected"], "unique_rref": bo["n_unique_rref"],
                  "exact_reevaluated": bo["n_exact_reevaluated"], "exact_fail": bo["n_exact_fail"]}},
  "deliverables": ["README.md", "submission.json", "scripts/", "outputs/"],
  "caveats": ["Finite stochastic search under heavy shared-machine load; no global optimality or all-n claim.", "R_phi is the primary record; R2/RJ/Rfull are reported trade-offs.", "R_phi remains positive; no R_phi<=0; corridor 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 unchanged.", "Heavy float summation-order differences ~1e-13 between C++ fast eval, stats_from_D, tensor_lib and w3 trie; exact comparisons use Decimal80 and independent zero-shared w3 code."]
}
(MEMBER / "submission.json").write_text(json.dumps(summary, indent=2) + "\n")
(OUT / "final_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
readme = f"""# c7-pod-e/p77-w2 -- Phase 77 independent deep multi-start search on n21 D7633 -> D7015 -> D7721

**Member:** `c7-pod-e/p77-w2` (parent `c7-pod-e`; pod `pod_e_entropy`; timeline tree `tree-6be26c8968d658d3`).
**Write scope:** only `runs/phase77/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed finite multi-start order + structural search + independent exact validation. NOT a global-optimality/all-n proof; corridor unchanged; no `R_phi <= 0`.

## Headline

- **Preferred w1-stateK D7633 baseline independently verified exactly: 38/38 PASS** (`outputs/01_baseline_verification.json`): canonical RREF rank **7**, pivots **[0,1,2,3,4,5,13]**, staged + int16 brute + zero-shared w3 brute hitting **bad 0 / 823542**, D **7633** (MITM = 3^14 free-variable enum = zero-shared w3 MITM, set+weights identical), `R_phi = 0.9594114929005704` (Decimal80 `{base['decimal80']['R_phi']}`), `R2 = 0.6098371161027787`, `R_J = 0.43516182021390915`, `R_full = -0.4941434901343831`, `Z = 7.832192218161072`, `E_a = 7.539485984017253`, `target = 4.43972136265206`, `C_full = 0.019340037063971798`.
- **Peer w1 new best D7015 independently audited: 31/31 PASS** (`outputs/validation_peer_w1_D7015.json`): rank **7**, pivots **[0,1,2,3,4,6,11]**, hitting **bad 0 / 823542**, `D = 7015`, `R_phi = 0.9515559318615896` (Decimal80 `{peer['decimal80']['R_phi']}`), `R2 = 0.5607088239707654`, `R_J = 0.4084557759037821`, `R_full = -0.3622493458827609`. We confirmed w1's `outputs/newbest_candidate.json` exact rows; our wave3 then lifted from it.
- **NEW VERIFIED BEST (own wave3 colfull pcfA, col 6 from D7015; identical K independently reached by peer w1):**
  **`R_phi = 0.9468978101681209`**, `R2 = 0.6035790071966929`, `R_J = 0.4161688672918826`, `R_full = -0.46817531913866617`, `D = 7721`, rank **7**, pivots **[0,1,2,3,4,7,11]**, hitting **bad 0 / 823542** (`outputs/validation_newbest_own_D7721.json`, **31/31 PASS**; `outputs/00_newbest_own_D7721.json`).
  Decimal80: `R_phi = {val['decimal80']['R_phi']}`, `R2 = {val['decimal80']['R2']}`.
  Delta vs brief baseline `-0.012513682732`; delta vs D7015 `-0.004658121693`; R2 improves by `-0.006258108906` vs baseline and R_J by `-0.018992952922`; `E_a = 7.4952505068511135`, `target = 4.4136727443008965`, `C_full = 0.019341592981391726`, `Z = 7.832192218161073`.
- **Wide order-neighborhood audit of D7721:** 820 neighbours (210 swaps + 420 insertions + 190 reversals) at identity order; **0 improving** (`outputs/order_neighborhood_audit.json`; strict local optimum under 1e-13 tolerance).
- **Structural tie code Kb** found in wave1 colsa1: single-chain edit (row2 col8 5->2, col20 3->4) gives a **different** kernel D set (`|D| = 7633`, symmetric difference 14188 vs baseline, 539 common, identical weight histogram) whose **Decimal80 R_phi and R2 equal the baseline to all 80 printed digits**. It is a tie, not a strict improvement (`outputs/00_tie_candidate_Kb.json`).
- No `R_phi <= 0`; R_phi remains the sole live positive entropy relaxation.

## Final best exact rows (`outputs/00_newbest_own_D7721.json`)

```
{rows}
```

| quantity | value |
|---|---|
| rank / pivots | 7 / `[0,1,2,3,4,7,11]` (canonical RREF, pivot identity) |
| hitting | staged 0; int16 brute and zero-shared w3 brute **bad 0 / 823542**; projective all 137257 lines covered |
| D | **7721**; MITM == 3^14 free-variable enum (set + weights, symdiff 0) == zero-shared w3 MITM |
| `R_phi` | **`{st['R_phi']!r}`** (Decimal80 `{val['decimal80']['R_phi']}`) |
| `R2` | **`{st['R2']!r}`** (Decimal80 `{val['decimal80']['R2']}`) |
| `R_J` / `R_full` | `{st['R_J']!r}` / `{st['R_full']!r}` |
| `Z` / `E_a` / `target` / `C_full` | `{st['Z']!r}` / `{st['E_a']!r}` / `{st['target']!r}` / `{st['C_full']!r}` |
| stats agreement | n21 vs tensorlib numpy maxdiff 7.0e-14; scalar ref 1.4e-12; zero-shared w3 trie 7.0e-14 |
| C++ FastOrder identity | `0.9468978101682843` vs stats `0.9468978101681209` (1.6e-13 float summation order) |

## Record chain

| step | source | R_phi | R2 | D / pivots | validation |
|---|---|---:|---:|---|---|
| 0 | preferred w1-stateK brief baseline | `0.9594114929005704` | `0.6098371161027787` | 7633 / `[0..5,13]` | `01_baseline_verification.json` 38/38 |
| 0b | structural tie Kb (wave1 colsa1) | Decimal80 tie `0.95941149290056995322...` | tie | 7633 / `[0..5,13]`, different D set | exact eval + Decimal80 compare; not strict improvement |
| 1 | peer w1 newbest | `0.9515559318615896` | `0.5607088239707654` | 7015 / `[0..4,6,11]` | `validation_peer_w1_D7015.json` 31/31 |
| 2 | own wave3 pcfA structural + order polish (same K as w1 latest) | **`0.9468978101681209`** | `0.6035790071966929` | 7721 / `[0..4,7,11]` | `validation_newbest_own_D7721.json` 31/31 |
| 2b | own wave3 structural intermediate | `0.948462341012978` | `0.5637163397503375` | 7721 / `[0..4,6,11]` | not final best; better R2, worse R_phi |

## Search design and counts

All finite workers write atomic checkpoints every 3-8 s to `outputs/states/`; exact feasible evals append to `outputs/queue/`; histories to `outputs/history/`.

- **Wave1** (02:24:23-02:28:58, 11 concurrent workers, 250 s): order ILS/full-descent (order1), long SA (order2), hybrid SA+descent (order3), order-mix anneal/ILS/evolution/beam (`02_order_mix.py` with C++ FastOrder), structural mixed SA (`anneal1`), feasible column SA (`colsa1`), structural column-replacement SA with order polish (`colorder1`), and peer poll every 8 s. Result: best remained baseline; discovered structural tie Kb; 0 strict improvements.
- **Wave2** (02:30:22-02:33:38, 15 workers, 170 s): second seeds order1b/2b/3b, order-mix anneal2/ILS2/beam2, ILS seeded from tie Kb, structural anneal2/colsa2/colorder2, exhaustive single-entry+shear sweep on wave1 best, colfull low columns cfA (`9,15,3,19,5,7,20,16`) and cfB (`2,10`), peer_order over 22 polled candidates, peer poll. Result: no strict improvement over baseline; w1 D7015 published near end and was picked up by peer poll.
- **Wave3** (02:33:57-02:36:22, 13 workers, 100 s, seeded from audited peer w1 D7015): two order workers from peer K (`order_peer1/2`), order-mix ILS/anneal/evo/beam from peer K, structural anneal_peer/colsa_peer/colorder_peer seeded from peer K, exhaustive single+shear sweep on D7015, colfull pcfA (low cols + `9,10,2,18`, completed `4,8,12,15,6,13`) and pcfB (col 0), peer poll. Result: own structural intermediate `.948462341012978` D7721, then **colfull pcfA found `.9468978101681209` D7721 from column 6**; peer poll independently saw w1 publish the same K/value.
- **Totals from saved worker states + special workers** (`outputs/worker_summary.json`): order_evals **{cnt['order_evals']:,}**, structural proposals **{cnt['proposals']:,}**, feasible evals **{cnt['feasible_evals']:,}**, accepted SA moves **{cnt['accepted']:,}**, chains **{cnt['chains']:,}**, order restarts **{cnt['order_restarts']:,}**, beam expansions **{cnt['beam_expansions']:,}** over {cnt['beam_levels']} levels, peer imports **{cnt['peer_imports']:,}**. Special workers: single_sweep 231 proposals/118 feasible/5052 order evals; colfull cfA 222 proposals (cols 9,15,3,19,5,7,20 complete, 16 partial 45/391), cfB 310/587 on col2, pcfA 115 proposals (cols 4,8,12,15,6,13 complete, 9 partial 45/97), pcfB 185/2057 on col0; peer_order 22 candidates processed, 0 improvements.
- **Collector** (`07_collect_best.py`): 7,414 records collected, 5,722 unique RREF codes, 120 exact re-evaluations, 0 failures; best exact = `.9468978101681209` D7721.
- **Peer poll**: final exact-evaluated 330 new peer matrices in wave3; best peer R_phi `.9468978101681209` D7721; our `peer_poll` also logged w1's D7015 `.9515559318615896` and w1's D7721 `.9468978101681209`.

## Reproduction

```bash
cd runs/phase77/pod_e_entropy/members/c7-e-w2
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_verify_baseline_p77.py                                   # 38/38 PASS
$PY -B -W error scripts/06_validate_candidate.py --candidate outputs/00_peer_best_latest.json --out outputs/validation_peer_w1_D7015.json   # 31/31 PASS
$PY -B -W error scripts/06_validate_candidate.py --candidate outputs/00_newbest_own_D7721.json --out outputs/validation_newbest_own_D7721.json # 31/31 PASS
bash scripts/02_run_wave1_p77.sh 250
bash scripts/02_run_wave2_p77.sh 170
bash scripts/02_run_wave3_peer_p77.sh 100
$PY -B -W error scripts/07_collect_best.py --filter 0.9615
$PY -B -W error scripts/11_order_neighborhood_audit.py
```

## Files

- `scripts/`: copied Phase74/76 evaluator stack (`n21_lib.py`, `tensor_lib.py`, `p73_lib.py`, `p74_lib.py`, `p74_order.py`, `p74_search_util.py`, `search_util.py`, `p77_lib.py`, `order_eval.cpp` + `liborder_eval.dylib`, `audit/{{own_lib,hit_lib,mitm_lib,baseline}}.py` zero-shared w3 library); phase77 scripts `01_verify_baseline_p77.py`, `02_order_mix.py`, `02_run_wave1_p77.sh`, `02_run_wave2_p77.sh`, `02_run_wave3_peer_p77.sh`, `03_search_p77.py` (with `--candidate` peer seed), `04_peer_poll.py`, `05_peer_order.py`, `06_validate_candidate.py` (`--allow-equal`, `--expected-d`), `07_collect_best.py`, `08_single_sweep.py`, `09_colfull.py`, `10_write_docs_p77.py`, `11_order_neighborhood_audit.py`.
- `outputs/`: `01_baseline_verification.json`, `validation_peer_w1_D7015.json`, `validation_newbest_own_D7721.json`, `00_baseline_candidate.json`, `00_peer_best_latest.json`, `00_newbest_own_D7721.json`, `00_tie_candidate_Kb.json`, `best_overall.json`, `best_overall_wave1.json`, `top_candidates.json`, `worker_summary.json`, `worker_summary_wave1.json`, `order_neighborhood_audit.json`, `single_sweep_results.json`, `peer_order_results.json`, `colfull_cfA.json`, `colfull_cfB.json`, `colfull_pcfA.json`, `colfull_pcfB.json`, `final_summary.json`, `peer_poll/` (`candidates.jsonl`, `top_candidates.json`, `best_peer_candidate.json`, `poll_status.json`), `queue/`, `history/`, `states/`, `logs/`, `smoke/`.

## Caveats

- Finite stochastic search under heavy shared-machine load (load average ~50); no global optimality or all-n claim. The final D7721 code was found by our own colfull pcfA and also independently reached by peer w1; exact rows are identical.
- `R_phi` is the primary record; R2/RJ/Rfull are reported trade-offs (final best improves R2 and RJ vs baseline but is worse than D7015 on R2 and RJ; R_full is less negative than baseline/D7015).
- Float64 summation order gives ~1e-13 differences between C++ FastOrder, `stats_from_D`, tensor_lib and zero-shared w3 trie; exact record comparisons use Decimal80 and the independent validator.
- `R_phi` remains positive (`0.9469...`); no `R_phi <= 0`; corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` unchanged.
"""
(MEMBER / "README.md").write_text(readme)
print("WROTE README/submission/final_summary; best", st["R_phi"], "D", val["D"], "checks", val["n_pass"], "/", val["n_checks"])
