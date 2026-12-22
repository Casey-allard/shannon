# c7-pod-e/p83-w5 — independent PTC audit, Phase 83 (FINAL)

**Scope (write):** only `runs/phase83/pod_e_entropy/members/c7-e-w5/`.
**Tree:** tree-6be26c8968d658d3 · **Parent:** c7-pod-e · **Status:** FINAL — baseline n27 D84931 **PASS**; **27** unique polled non-baseline RREFs audited: **5 exact Rφ ties** (4 full Decimal audits + 1 algebraic gauge proof), **22 clearly worse** (structural fast, all rank9/hitting bad0/D exact), **0 strictly better, 0 structural FAIL, 0 Rφ≤0, 0 R2≤0**. 19 additional late-polled candidates (all reported Rφ ≥ 1.2453930699, clearly above baseline; 4 confirmed worse by structural-fast logs) were not exhaustively audited before finalize.

## 1. Baseline n27 D84931 — independently verified PASS

K parsed verbatim from `PHASE83_BRIEF.md`. **Brief typo:** rows 0..6 are printed with 24 entries (their 3 trailing block-padding zeros omitted); rows 7..8 have 27 entries. Right-padding rows 0..6 to 27 recovers blockdiag(K21 D7721, K6best) = the canonical RREF pinned in Phase 81, rank 9, pivots `[0,1,2,3,4,7,11,21,22]`, and reproduces every brief Decimal/float claim. (w3 hit the same token failure.)

Fresh implementation `scripts/ptc83_lib.py` (own F7 RREF / hitting / MITM / trie / Decimal), `ptc83_crosscheck.py` (separate pure-Python recursive evaluator), `ptc83_fast.py` (fast branching Decimal trie with precision-keyed φ cache); no w1/w2/w3 search code.

| check | result |
|---|---|
| shape / RREF / rank / pivots | 9×27, K is canonical RREF, rank **9**, pivots `[0,1,2,3,4,7,11,21,22]` |
| hitting | exhaustive over all 7^9 = 40,353,607 coefficient words: **bad 0 / 40,353,606** nonzero words (worst word only the zero word) |
| D = ker(K) ∩ {-1,0,1}^27 | **D = 84,931** |
| D methods | full-n27 MITM at split 13/14 gives 84,931 and is **lex-equal to the block product D21 × D6**; D21=7,721 verified by six MITM splits (8–13), nullspace enumeration, dense F7^7 weight DP; D6=11 verified by MITM splits (2,3,4) + direct 3^6 brute; all lex-equal; `D_valid` (box, syndrome 0 mod 7, unique rows) true; weight histogram = convolution of factors |
| D digest (lex, whole rows) | `5c4b29b00b200967097cba4a052baa4b4766083327926c6b4c68bc8e80f03f92` |
| weight histogram | 0:1, 3:4, 4:8, 5:16, 6:26, 7:60, 8:108, 9:232, 10:446, 11:692, 12:1170, 13:1838, 14:2906, 15:4522, 16:5964, 17:7298, 18:9058, 19:11076, 20:12500, 21:11774, 22:8508, 23:4524, 24:1704, 25:428, 26:64, 27:4 |
| float64 trie | Rφ=1.2437452145095085, R2=0.7755337971463732, RJ=0.5620598867423778, Rfull=−0.4200042080598836, HminusL=2.6463117183342675, Ea=9.26564206445666, target=5.456190130130977, Z=14.101930717569084, Cfull=0.006498486846214496 |
| Decimal160 direct trie | Rφ = `1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102006966575917280508758310871179500297859875758132875267963950667716602440698`; R2 = `0.775533797146254565780901799336248914699350159111301496315863617828704290160697771331113920460052826757465078870898128006062968984689048668391839898970358688381`; RJ=0.562059886741943421220725959134254589643908866810064641105707844600618745105556384962266581690155177628022358346950201233220494027172350596750273716669592216896; Rfull=−0.420004208060121296643377001113907276698270065522888301230499162073273850028119839277275891347756024268699205266242727994475390767148298222073103556074485578537 |
| brief Decimal160 check | **98/98 printed decimals match** (prefix_match True; abs diff 5.09e-100, i.e. only beyond the printed ellipsis) |
| float brief claims | all 9 agree within 1e-12/1e-11/1e-13 (max float rendering diff 4.34e-13) |
| Phase-81 w5 Decimal120 cross-check | all 10 fields agree to ≤8e-115 (Phase-81 naive prec=120 trie rounding noise; tolerance 1e-110); this is not a discrepancy in the code |
| recursive pure-Python evaluator | agrees with numpy trie on all fields to ≤1e-11 |
| positivity | Rφ > 0, R2 > 0 |

Output: `outputs/ptc_phase83_baseline_n27_audit.json` (log `outputs/01_baseline_audit.log`), verdict **PASS**, all 21 structural checks true, wall 215.8 s.

## 2. Peer poll and candidate audit

`scripts/02_poll_peers.py` scans `runs/phase83/**` (JSON/JSONL/npy/matrix text in md/txt/log, excluding own dir). Cumulative union of all snapshots (`02b_union_polls.py`): **47 distinct RREFs = 1 baseline + 46 non-baseline** (latest single snapshot: 53 files, 34 RREFs, 33 non-baseline — workers overwrite state files). Canonical audits: `outputs/ptc_phase83_candidate_audits.json`.

**Full near-band audits (Decimal120 fast trie + exhaustive hitting + D at MITM splits 13 and 12 lex-equal + validity + float trie):**

| RREF sha16 | provenance | pivots | D | bad | Rφ Decimal120 vs baseline | verdict |
|---|---|---|---|---|---|---|
| `8647b858baed54d9` | pod_s w1 (best), w2/w4 | `[0,1,2,3,4,7,11,21,24]` | 84931 | 0 | **exact tie** Δ=2.30e-115 | PASS |
| `2479c5b85ba8dd4e` | pod_v w5 order reference (interleave) | `[0,1,2,3,4,5,6,10,16]` | 84931 | 0 | **exact tie** Δ=2.28e-115 | PASS |
| `eadeefd24f284170` | pod_v w5 order reference (n6 first) | `[0,1,6,7,8,9,10,13,17]` | 84931 | 0 | **exact tie** Δ=2.29e-115 | PASS |
| `527dda1eb425f438` | pod_v w5 order reference (block 9/11 swap) | `[0,1,2,3,4,7,9,21,22]` | 84931 | 0 | **exact Rφ tie**; R2 lower by 3.564e-4 (0.77518, still >0) | PASS |

Δ = baseline − candidate (positive = candidate lower), ~2.3e-115 = Decimal120 precision noise, far below the 1e-30 tie threshold. All four have Rφ>0, R2>0, and all 11 checks true.

**Algebraic exact tie (script `08_gauge_check_88a.py`):**

- `88a6526067632f70` (pod_e w1 smoke queue `queue_smoke_colsa.jsonl`): candidate RREF = RREF(baseline K with **coordinate 12 negated**, sign 6 mod 7), verified exactly. A signed coordinate flip preserves hitting (3↔4), |D|, weight histogram, and every prefix-trie collision probability, so `Rφ, R2, RJ, Rfull` are **identically equal** to baseline. Reported Rφ 1.2437452145094792 is float noise; exact tie. PASS (algebraic).

**Critical adjudication of the only float-lower reports.** pod_s w1 reported `baseline_Rphi_full_MITM = 1.2437452145072143` for its best K and for `K27_original` — about 2.3e-12 below the brief float. Exact Decimal120 shows `8647b858baed54d9` has Rφ = baseline through ~114 decimals (Δ=2.3e-115). The lower float is a constant offset of that evaluator, **not** an improvement. No audited candidate is strictly below exact baseline Rφ.

**Structural-fast audits (22):** exhaustive hitting bad0/40,353,606, rank9, D via full-n27 MITM split 13, `D_valid`, float trie. Every one is **worse** (Rφ float 1.2862988352 … 1.8776722375, min above baseline by 0.04255); D values 84,931–120,819; all structural PASS and consistent with reported D where given. Full table in `outputs/ptc_phase83_report.txt`.

**Late-polled, not exhaustively audited (19):** appeared in the last polls (pod_s w4 archives, pod_e w1 smoke queue) with **reported Rφ = 1.2453930699 … 1.6028846862**, all clearly above exact baseline 1.2437452145. Four were structurally fast-confirmed from retained logs before finalize: `fbdc96aaf9f6ddaf` Rφ=1.245393069936 (D=103111, bad0, PASS), `0ab8977201ee00e8` 1.270660251232 (D=86735, bad0, PASS), `e0046aad58b92294` 1.303250947798 (D=90583, bad0, PASS), `779c36ef3427b39f` 1.314388582048 (D=90583, bad0, PASS). Remaining 15 have reported Rφ ≥ 1.3032509478 (list in canonical audits `late_pending`) and cannot be new bests. They are **not** claimed exhaustively hit-verified.

**Counts (audited pool):** strictly better 0; numerically equivalent 5; worse 22; structural FAIL 0; Rφ≤0 0; R2≤0 0.

## 3. Scripts (own implementation)

- `scripts/ptc83_lib.py` — F7 RREF, exhaustive hitting, MITM (including chunked n27 split13/14), nullspace enum, dense DP, `D_valid`, lex digest, float64 & direct Decimal tries, block helper. (Copied from own Phase-81 audit library + chunked MITM addition.)
- `scripts/ptc83_crosscheck.py` — independent pure-Python recursive evaluator.
- `scripts/ptc83_fast.py` — fast branching Decimal trie (validated vs direct trie to ~1e-115; φ cache added).
- `scripts/p83_lib.py` — brief parser (right-pads rows0–6), pinned structural/float claims, Phase-81 Decimal120 reference.
- `scripts/01_audit_baseline_n27.py` — full baseline audit.
- `scripts/02_poll_peers.py`, `02b_union_polls.py` — peer poll / cumulative union.
- `scripts/03_audit_candidates.py` — candidate audit (`--nearch/--all/--non-near/--full/--shas/--shard/--out`).
- `scripts/04_merge_shards.py` — shard merge helper (superseded by 09_finalize).
- `scripts/05_final_report.py`, `06_build_submission.py` — report / submission build.
- `scripts/07_parallel_screen.py` — parallel structural screen (launched for late batch; not used in final counts).
- `scripts/08_gauge_check_88a.py` — exact sign-flip gauge proof for w1 candidate 88a6526067632f70.
- `scripts/09_finalize.py` — canonical audits merge + gauge tie + late-pending list.

## 4. Outputs

- `outputs/ptc_phase83_baseline_n27_audit.json`, `outputs/01_baseline_audit.log`
- `outputs/ptc_phase83_peer_candidates.json`, `outputs/ptc_phase83_peer_candidates_union.json`, timestamped `outputs/ptc_phase83_peer_poll_*.json` / `02_poll_*.log`
- `outputs/ptc_phase83_nearch_audits.json` (4 full ties), `outputs/ptc_phase83_shard_0..3.json` + `outputs/ptc_phase83_extra_0/1.json` (22 fast), logs `03_nearch_*.log`, `03_shard*.log`, `03_extra*.log`, `03_late_fast*.log`
- `outputs/ptc_phase83_gauge_tie_88a.json` (exact gauge proof)
- `outputs/ptc_phase83_candidate_audits.json` (27 audited + 19 late_pending)
- `outputs/ptc_phase83_report.json`, `outputs/ptc_phase83_report.txt`, `outputs/05_final_report.log`, `outputs/06_build_submission.log`
- `submission.json`, `README.md`

## 5. Verdict and caveats

**Verdict:** Baseline n27 D84931 **PASS** (rank9, bad0/40,353,606, D=84,931, exact Decimal160 Rφ/R2). **No genuine new best** below exact Rφ = 1.2437452145094772325434042297237070194669462092620277167148984092490606068025168781020069665759172805087583108711795 in audited peer outputs; 5 exact Rφ ties (4 full Decimal + 1 algebraic sign-flip gauge); 22 clearly worse; no Rφ≤0, no R2≤0, no structural FAIL. The only float-lower values are evaluator rounding.

**Caveats:** finite-n audit (n=27 only); local/stochastic searches are not global proofs; 19 late-polled clearly-worse candidates were not exhaustively audited (4 confirmed by logs, other 15 reported Rφ ≥ 1.3033); no all-n proof; certified corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954` unchanged; EOH out of scope. Brief rows0–6 right-padded to 27 for parsing (documented typo).
