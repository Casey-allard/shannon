# c7-pod-e/p77-w2 -- Phase 77 independent deep multi-start search on n21 D7633 -> D7015 -> D7721

**Member:** `c7-pod-e/p77-w2` (parent `c7-pod-e`; pod `pod_e_entropy`; timeline tree `tree-6be26c8968d658d3`).
**Write scope:** only `runs/phase77/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed finite multi-start order + structural search + independent exact validation. NOT a global-optimality/all-n proof; corridor unchanged; no `R_phi <= 0`.

## Headline

- **Preferred w1-stateK D7633 baseline independently verified exactly: 38/38 PASS** (`outputs/01_baseline_verification.json`): canonical RREF rank **7**, pivots **[0,1,2,3,4,5,13]**, staged + int16 brute + zero-shared w3 brute hitting **bad 0 / 823542**, D **7633** (MITM = 3^14 free-variable enum = zero-shared w3 MITM, set+weights identical), `R_phi = 0.9594114929005704` (Decimal80 `0.9594114929005699532261769820302845518244489518622456092255690806293326`), `R2 = 0.6098371161027787`, `R_J = 0.43516182021390915`, `R_full = -0.4941434901343831`, `Z = 7.832192218161072`, `E_a = 7.539485984017253`, `target = 4.43972136265206`, `C_full = 0.019340037063971798`.
- **Peer w1 new best D7015 independently audited: 31/31 PASS** (`outputs/validation_peer_w1_D7015.json`): rank **7**, pivots **[0,1,2,3,4,6,11]**, hitting **bad 0 / 823542**, `D = 7015`, `R_phi = 0.9515559318615896` (Decimal80 `0.9515559318615887906087263523610402266131137020398886915703094918888163`), `R2 = 0.5607088239707654`, `R_J = 0.4084557759037821`, `R_full = -0.3622493458827609`. We confirmed w1's `outputs/newbest_candidate.json` exact rows; our wave3 then lifted from it.
- **NEW VERIFIED BEST (own wave3 colfull pcfA, col 6 from D7015; identical K independently reached by peer w1):**
  **`R_phi = 0.9468978101681209`**, `R2 = 0.6035790071966929`, `R_J = 0.4161688672918826`, `R_full = -0.46817531913866617`, `D = 7721`, rank **7**, pivots **[0,1,2,3,4,7,11]**, hitting **bad 0 / 823542** (`outputs/validation_newbest_own_D7721.json`, **31/31 PASS**; `outputs/00_newbest_own_D7721.json`).
  Decimal80: `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624`, `R2 = 0.6035790071966915026059550303387601813681540874876171683895709524225976`.
  Delta vs brief baseline `-0.012513682732`; delta vs D7015 `-0.004658121693`; R2 improves by `-0.006258108906` vs baseline and R_J by `-0.018992952922`; `E_a = 7.4952505068511135`, `target = 4.4136727443008965`, `C_full = 0.019341592981391726`, `Z = 7.832192218161073`.
- **Wide order-neighborhood audit of D7721:** 820 neighbours (210 swaps + 420 insertions + 190 reversals) at identity order; **0 improving** (`outputs/order_neighborhood_audit.json`; strict local optimum under 1e-13 tolerance).
- **Structural tie code Kb** found in wave1 colsa1: single-chain edit (row2 col8 5->2, col20 3->4) gives a **different** kernel D set (`|D| = 7633`, symmetric difference 14188 vs baseline, 539 common, identical weight histogram) whose **Decimal80 R_phi and R2 equal the baseline to all 80 printed digits**. It is a tie, not a strict improvement (`outputs/00_tie_candidate_Kb.json`).
- No `R_phi <= 0`; R_phi remains the sole live positive entropy relaxation.

## Final best exact rows (`outputs/00_newbest_own_D7721.json`)

```
[1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2]
[0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0]
[0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5]
[0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0]
[0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0]
```

| quantity | value |
|---|---|
| rank / pivots | 7 / `[0,1,2,3,4,7,11]` (canonical RREF, pivot identity) |
| hitting | staged 0; int16 brute and zero-shared w3 brute **bad 0 / 823542**; projective all 137257 lines covered |
| D | **7721**; MITM == 3^14 free-variable enum (set + weights, symdiff 0) == zero-shared w3 MITM |
| `R_phi` | **`0.9468978101681209`** (Decimal80 `0.9468978101681192084840799038566473868923996867782800273216202237524624`) |
| `R2` | **`0.6035790071966929`** (Decimal80 `0.6035790071966915026059550303387601813681540874876171683895709524225976`) |
| `R_J` / `R_full` | `0.4161688672918826` / `-0.46817531913866617` |
| `Z` / `E_a` / `target` / `C_full` | `7.832192218161073` / `7.4952505068511135` / `4.4136727443008965` / `0.019341592981391726` |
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
- **Totals from saved worker states + special workers** (`outputs/worker_summary.json`): order_evals **619,214**, structural proposals **9,244**, feasible evals **4,516**, accepted SA moves **87**, chains **40**, order restarts **66**, beam expansions **899,453** over 227 levels, peer imports **470**. Special workers: single_sweep 231 proposals/118 feasible/5052 order evals; colfull cfA 222 proposals (cols 9,15,3,19,5,7,20 complete, 16 partial 45/391), cfB 310/587 on col2, pcfA 115 proposals (cols 4,8,12,15,6,13 complete, 9 partial 45/97), pcfB 185/2057 on col0; peer_order 22 candidates processed, 0 improvements.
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

- `scripts/`: copied Phase74/76 evaluator stack (`n21_lib.py`, `tensor_lib.py`, `p73_lib.py`, `p74_lib.py`, `p74_order.py`, `p74_search_util.py`, `search_util.py`, `p77_lib.py`, `order_eval.cpp` + `liborder_eval.dylib`, `audit/{own_lib,hit_lib,mitm_lib,baseline}.py` zero-shared w3 library); phase77 scripts `01_verify_baseline_p77.py`, `02_order_mix.py`, `02_run_wave1_p77.sh`, `02_run_wave2_p77.sh`, `02_run_wave3_peer_p77.sh`, `03_search_p77.py` (with `--candidate` peer seed), `04_peer_poll.py`, `05_peer_order.py`, `06_validate_candidate.py` (`--allow-equal`, `--expected-d`), `07_collect_best.py`, `08_single_sweep.py`, `09_colfull.py`, `10_write_docs_p77.py`, `11_order_neighborhood_audit.py`.
- `outputs/`: `01_baseline_verification.json`, `validation_peer_w1_D7015.json`, `validation_newbest_own_D7721.json`, `00_baseline_candidate.json`, `00_peer_best_latest.json`, `00_newbest_own_D7721.json`, `00_tie_candidate_Kb.json`, `best_overall.json`, `best_overall_wave1.json`, `top_candidates.json`, `worker_summary.json`, `worker_summary_wave1.json`, `order_neighborhood_audit.json`, `single_sweep_results.json`, `peer_order_results.json`, `colfull_cfA.json`, `colfull_cfB.json`, `colfull_pcfA.json`, `colfull_pcfB.json`, `final_summary.json`, `peer_poll/` (`candidates.jsonl`, `top_candidates.json`, `best_peer_candidate.json`, `poll_status.json`), `queue/`, `history/`, `states/`, `logs/`, `smoke/`.

## Caveats

- Finite stochastic search under heavy shared-machine load (load average ~50); no global optimality or all-n claim. The final D7721 code was found by our own colfull pcfA and also independently reached by peer w1; exact rows are identical.
- `R_phi` is the primary record; R2/RJ/Rfull are reported trade-offs (final best improves R2 and RJ vs baseline but is worse than D7015 on R2 and RJ; R_full is less negative than baseline/D7015).
- Float64 summation order gives ~1e-13 differences between C++ FastOrder, `stats_from_D`, tensor_lib and zero-shared w3 trie; exact record comparisons use Decimal80 and the independent validator.
- `R_phi` remains positive (`0.9469...`); no `R_phi <= 0`; corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` unchanged.
