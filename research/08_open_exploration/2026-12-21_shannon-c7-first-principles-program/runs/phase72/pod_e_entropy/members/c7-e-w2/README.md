# c7-e-w2 — Phase 72: n24 D22759 baseline confirmation, deep multi-start search, exact validation

**Member:** `c7-pod-e/p72-w2` (Pod E). **Timeline tree:** `tree-6be26c8968d658d3`. **Status:** FINAL (persisted on parent FINALIZE order; workers stopped/completed). **Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline

- **Independent baseline confirmation: exact.** Pinned n24 K rows (`n18 D2069 ⊕ K6min`) give canonical RREF rank **8**, pivots **[0,1,2,3,5,9,18,19]**, hitting **bad = 0 / 5764800**, signed-kernel **D = 22759**, **R_phi = 1.1169961080013726** (fast) / `1.1169961080013522` (lib66) / pinned `1.1169961080014525`, **R2 = 0.6929631464545434** (fast/lib66). Differences are float summation order (≤8.0e-14 vs pinned; fast−lib66 = 2.04e-14).
- **No new n24 record was found; no substantive improvement below the pinned baseline `1.1169961080014525` (best state is the baseline RREF rows itself; its fast-evaluator R_phi `1.1169961080013726` differs from the pinned value by 8.0e-14 only through float summation order) and no R_phi ≤ 0.** Across all 8 worker state files and every archive entry, **0 candidates** are below the pinned baseline by more than `1e-10`. The best distinct non-baseline archive entries are coordinate-order/sign gauge copies of the baseline (same D=22759, same R2, R_phi difference ≈3.5e-15 float noise, far below the `1e-12` adoption threshold).
- **Independent validation PASS** (`VALIDATION OK`): rank 8, canonical RREF, hitting bad 0 by three independent enumerations (lib66 full brute 7^8−1, full vectorized enum, pure-Python scalar pivot-reduced candidate enum), D set/weights equal to lib66 signed MITM (split 12), fast vs lib66 R_phi/R2/R_J/R_full agreement ≤1e-11, and 70-digit Decimal trie R_phi `1.116996108001386189917092215440440510720954257263294736839726795025719`.
- Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. No global optimality, no all-n proof; EOH out of scope.

## Baseline confirmation (`outputs/01_baseline.json`, `outputs/01_baseline.log`)

| check | fast `n24_lib` | independent `lib66` |
|---|---:|---:|
| rank / pivots | 8 / `[0,1,2,3,5,9,18,19]` | 8 / `[0,1,2,3,5,9,18,19]` |
| RREF equals pinned rows | yes | yes |
| hitting bad / total nonzero | `0 / 5764800` | `0 / 5764800` (full brute; full enum fast also 0; scalar-pivot also 0) |
| D | 22759 | 22759 (set + weights exactly equal) |
| R_phi | `1.1169961080013726` | `1.1169961080013522` |
| R2 | `0.6929631464545434` | `0.6929631464545434` |

Baseline exact metrics (fast): `R_phi=1.1169961080013726, R2=0.6929631464545434, R_J=0.5174412455216766, R_full=-0.3179634361563952, E_a=8.130234981800392, target=4.787591356837741, Z=10.509473441956604, C_full=0.011451575952486566, HminusL=2.3522770829636093`.
Natural-order conditional collision probabilities `EC_i` are `< 1` only for columns **`[0,1,2,3,4,5,6,7,8,18,19,20]`** (9 active columns in the K18 block + 3 in the K6min block; the other 12 are determined by these, `EC_i=1`, `Ephi_i=0`). This matches the product factorization: `R_phi(K18⊕K6min) = R_phi(K18) + R_phi(K6min) = 0.8201487036600299 + 0.296847404341... = 1.116996108001...`, since independent blocks only see within-block coordinate order.

## Best K rows (final, identical to pinned baseline)

```
[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0,0,0,0,0,0,0],
 [0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0,0,0,0,0,0,0],
 [0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0,0,0,0,0,0,0],
 [0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5,0,0,0,0,0,0],
 [0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,3,4,6,2],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,3,2,0]]
```

## Fast evaluator and search design (`scripts/n24_lib.py`, `scripts/03_search_n24.py`)

`n24_lib.py` adapts the verified phase70/71 tensor evaluators to n=24, rank=8:
- **Hitting check (~24–30 ms):** pivot-coefficient reduction. In RREF the pivot coordinates equal the 8 coefficients, so any bad codeword must have coefficients in `{0,1,2,5,6}^8 \ {0}` (390624 candidates); only non-pivot columns are tested vectorized (`float32` matmul → int mod 7). Cross-checked against full 7^8−1 enumeration on the baseline (both 0) and a third pure-Python scalar enumeration in validation.
- **Full signed kernel D (~0.15–0.22 s):** exact 12+12 signed MITM, 3^12=531441 leaves per half, base-7 syndrome keys int32, `np.intersect1d` join.
- **Exact prefix-trie stats (~0.03 s):** compact prefix-group ids per depth (avoids 7^24 int64 overflow), vectorized exact `phi7`, returns R_phi/R2/R_J/R_full/HminusL/EC/Ephi/Eneg/EH.
- **Fast order-only R_phi (~37 ms single core):** reuses fixed D/w/Z/target and vectorized `rphi_order` on a permutation.

Search ensemble (`scripts/03_search_n24.py`, 8 spawned processes, env BLAS threads=1, ~360 s budget, **total worker-seconds 2887.1**). All workers atomic-checkpoint `outputs/w<role>_state.json` every ~10 s and maintain an archive (top-60 published, dedup by K with per-(D,R_phi) cap). Shared `outputs/best_known.json` was updated atomically only on improvement; remained baseline.

| worker | role | wall s | complete | key counts | best R_phi |
|---|---|---:|---|---|---:|
| w0 | anneal low-T around best (RREF edits, shears, swaps/perms, row sparse/replace, crossover, coupling moves, repairs) | 361.8 | True | 1112 proposals, 538 valid evals, 4 chains, 51 repair attempts | baseline |
| w1 | anneal mid-T wide moves + repairs | 360.5 | True | 1368 proposals, 465 valid, 5 chains, 97 repair attempts, 2 repairs ok | baseline |
| w2 | anneal mixed-seed from archive/peers | 359.8 | True | 1376 proposals, 545 valid, 5 chains | baseline |
| w3 | evolution/archive crossover | 362.2 | True | 1596 proposals, 522 valid, 6 chains, 22+ accepted | baseline |
| w4 | coordinate order: exhaustive single swap/insert/reverse then order SA | 361.0 | True | 4324 order evals, 20 chains, 1394 accepted; exhaustive found natural order optimal | baseline |
| w5 | hitting-safe coupling-C family `K(C)=[[A,0],[C,B]]` anneal + random dense C | 362.6 | True | 514 valid evals, 506 proposals, 8 chains | baseline |
| w6 | deterministic single-entry RREF edits (full sweep attempted; timed out at 1035/1152 entries) | 359.4 | True | 1035 single-entry trials, 684 valid evals, 351 hitting fails, 0 shears reached | baseline |
| w7 | peer poller + factor lifts + wide-kick random restarts with bad-count repair + SA polish | 359.9 | True | 262 polls/trials, 262 bad-count evals, 257 repair attempts, 5 random hits (all worse, best wide hit R_phi≈1.46–1.47), 116 valid evals | baseline |

Aggregated counts (`outputs/final_summary.json`): **proposals 6993** (direct/anneal/wide/coupling), **valid exact evaluations 3384**, hitting failures 3659 (+22 cached), rank failures 156, cache hits 89, accepted moves 491, repairs attempted 543 (4 succeeded), repair steps 5961; order evaluations 4324; single-entry deterministic trials 1035; wide random trials 262 (5 hitting hits, all worse). Feasible move tags include single 309, double 228, triple 106, multi 123, shear 331, multi_shear 117, swap 150, perm 60, row_sparse_add 283, row_replace 32, crossover 212, couple_single 148, couple_multi 60, single_entry 684. `peer_recs_seen`(106205) counts raw record reads including duplicates across repeated state/archive polls, not unique candidates; w7 polled sibling outputs and found no new n18/n21/n15/n12/n6 factor record to lift (siblings had only baseline verification JSON at poll time).

### Structure notes discovered

- **Order:** for the product baseline the active coordinates are 12; any interleaving of the two independent blocks that preserves each block's internal order yields exactly the same R_phi (conditional laws are independent across blocks). Random reshuffles raise R_phi (e.g. best of 30 random active orders ≈1.272). Exhaustive single transposition/insertion/reversal neighborhood (1104 orders) and 20 SA chains over all 24 coordinates found the natural order optimal (4324 evals, best = baseline).
- **Coupling family:** `K(C)=[[A,0],[C,B]]` with `A=K18`, `B=K6min`, `C` 2×12 free entries on the non-pivot columns of `A` is hitting-safe for every `C` (codewords with `b≠0` hit in the last 6 via `bB`; `b=0` reduces to `aA`). Every single-entry C edit probed raised R_phi (1.156–1.226) and random dense C gave ~1.28–1.30 with D≈30k–31.6k vs 22759; anneal found C=0 best. So cross-block coupling did not help.
- **Wide kicks:** random multi-entry RREF kicks occasionally remain hitting (5/262) but are far worse (D≥24k, R_phi≈1.46–1.63). Single-entry edits were often hitting-feasible (684/1035 in the partial sweep), all worse than baseline.
- **Deterministic polish status:** single-entry sweep reached i=5 (1035/1152) before the 360 s deadline; no shear trials were reached by w6. Stochastic roles sampled 331 feasible single shears without improvement. Archive top-60 (`outputs/final_archive_top.json`) holds only baseline/gauge copies and worse states.

## Independent validation (`outputs/05_validation.json`, `outputs/05_validation.log`)

All 13 checks true: `rank8`, `rref_canonical`, `rref_equal_lib66`, `hitting_bad0_lib66` (lib66 full brute 0/5764800), `hitting_bad0_full_enum_fast` (0), `hitting_bad0_python_scalar_pivot` (0, 0.87 s), `D_set_equal` (22759=22759), `weights_equal`, `fast_matches_lib66_Rphi_1e-11` (diff 2.04e-14), `fast_matches_lib66_R2_1e-11`, `fast_matches_lib66_RJ_1e-11`, `fast_matches_lib66_Rfull_1e-11`, `decimal_matches_fast_Rphi_1e-12` (fast−Decimal70 = 1.35e-14).
Timings: independent pass 10.42 s (lib66 D 2.19 s, scalar trie 0.62 s), Decimal70 over the 12 active coordinates 27.21 s.
Decimal70 R_phi: `1.116996108001386189917092215440440510720954257263294736839726795025719`.

## Artifacts

- `submission.json` — concise machine-readable final submission (baseline, search counts, best, validation, artifacts).
- `README.md` — this report.
- `scripts/`: `n24_lib.py` (fast evaluator), `baseline_payload.py` (pinned K rows), `01_verify_baseline.py`, `03_search_n24.py` (8-role driver, also supports `--profile wave2` for shorter higher-T chains), `05_validate_candidate.py`, `06_finalize.py`, `07_build_submission.py`.
- `outputs/`: `01_baseline.json/.log`, `03_run.log`, `03_search_summary.json`, `05_validation.json/.log`, `06_finalize.log`, `final_summary.json`, `final_best.json`, `final_archive_top.json`, `final.md`, `best_known.json`, `baseline_best_known.json`, `w0–w7.log`, `w0–w7_state.json`.

### Honest scope

Finite stochastic/deterministic search over ~360 s × 8 workers (3384 valid exact evaluations, 4324 order evaluations, 1035 single-entry polish trials, 262 wide kicks) found **no new n24 record** below `1.1169961080014525` and no `R_phi <= 0`. This is not a proof of optimality; no improvement below the pinned baseline exists in the explored archive/gauge classes, and no global/all-n claim is made. The corridor is unchanged.
