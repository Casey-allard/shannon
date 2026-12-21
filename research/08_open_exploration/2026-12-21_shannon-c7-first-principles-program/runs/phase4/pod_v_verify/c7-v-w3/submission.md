# c7-v-w3 — Phase-4 independent adversarial audit of Pod T (sparse Q~, hard candidates, Krawczyk64, spectra)

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-71`
**Target:** `runs/phase4/pod_t_tensor/` lead `c7-pod-t` + `c7-t-w1..w5`
**Write scope:** `runs/phase4/pod_v_verify/c7-v-w3/` only; phases 0–3 read-only.
**Env:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
**Ledger:** [`submission.json`](submission.json) (7 candidates, 10 errata/scope notes).

> ## FINAL ANSWER
> **No complete proof exists in Pod T phase 4.** No `Q(T)=3` witness, no certified `Q~(T)<theta`, no admissible `H(T)<theta`, no new tensor/geometric spectral point, **corridor unchanged**:
> `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
>
> **Positive exact advance (lower bounds only):** I independently verified with **exact-rational interval Krawczyk** on all 64 equations that **four hard 77-support escape tensors** have real maps `(A⊗B⊗C)T=D4`, hence `Q(T)>=4` over R/C and `H(T)>=Q~(T)>=Q(T)>=4>theta` for every admissible M1–M3 H:
> - `E77_9_rank(7,7,7)_sz33`: exact min margin `9.556791401077e-11` (R=1e-10)
> - `E77_20_rank(7,7,6)_sz34`: `9.989350788936e-11`
> - `E77_8_rank(7,7,6)_sz34`: `9.984913894810e-11` (R=1e-10)
> - `E77_30_rank(7,7,6)_sz34`: `9.991614683106e-11`
> Each is a strict Krawczyk inclusion over a rational box using exact Fraction intervals (no float trust). Also verified all **nine** persisted exact P3 certificates (`rec0,1,5,7,12,14` coordinate; `rec2,3,4` A=B block).
>
> **Erratum:** w2's phase-4 "exhaustive A=B block partition scan: no certificate" is **INVALID** (software bug: `eval_M` loops over 0/1 row entries instead of vertex indices); its negatives for P3rec2/3 are **false** (w3 persisted exact block certs verify). Retract w2 block-scan claims; coordinate/LS results stand.

## 1. Deliverables audited
Root `PHASE4_RESULTS.md` (14:44 rev), `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`; lead and w1–w5 `README.md`, `submission.json`, `scripts/`, `outputs/`. Poll log `outputs/phase4_pods_poll.log`.

## 2. Per-candidate verdicts

| id | claim | verdict |
|---|---|---|
| P4-T1 | E77_9, E77_20, E77_8, E77_30 hard 77 escapes have rank64 solutions and Krawczyk64 PASS ⇒ real D4 restriction ⇒ `Q>=4` | **VALID / EXACT COMPUTER-ASSISTED PROOF (4 tensors)**. E77_9/20: reproduced w3 numeric points (seed31, residuals 7.69e-15/2.10e-16, rank64; free/fixed match), independent exact Fraction interval Krawczyk on all64 equations, margins 9.556791401077e-11 / 9.989350788936e-11. E77_8/30: audited persisted xstar/free/fixed, exact Jsel rank [64,64] mod two primes, margins 9.984913894810e-11 / 9.991614683106e-11. w1 exact-rational audits and Pod V c7-v-w1 agree (larger margins at their wider radius1e-6). Receipts `audit_krawczyk64_E77_9/20`, `audit_krawczyk64_persisted`. |
| P4-T2 | w3 persisted exact D4 certificates for 9 P3 candidates: coordinate rec0,1,5,7,12,14; block A=B rec2,3,4; rec6,8,9,10,11,13,15 numeric-only. w2 coordinate screen: exactly P3rec0/1 among 26 hard | **VALID / EXACT (9 P3 certs)**. Independently reconstructed each T and checked over Q: all 9 exact True; Ws rec0[1,3,4,6], rec1[1,3,5,6], rec5[1,3,4,6], rec7[0,2,4,6], rec12[1,2,4,6], rec14[0,2,4,6]; block partitions rec2[[0,2],[1],[3,4,6],[5]], rec3[[0,1,2,4],[3],[5],[6]], rec4[[0,4],[1,2],[3,6],[5]] with rational C rows. Maps now persisted (fixes phase2 rec2/3/4 unpersisted). Rec6,8,9,10,11,13,15 open numeric. Receipt `audit_p4_p3_certs`. |
| P4-T3 | w2 exhaustive 8400 A=B block scan + 60 random general AB pairs: no block/random cert for P3rec0,1,2,3,6 | **REFUTED / SOFTWARE BUG (false negatives)**. `screen_phase4.py eval_M` iterates `for x in sa: for y in sb` over rows returned by `blocks_to_rows` (0/1 vectors), not block vertex indices; matrix M wrong. Direct counterexample: rec2/3 have verified exact A=B block certs (w3 maps). Retract all w2 block-scan negative claims. Coordinate screen (rec0/1 verified) and LS residuals remain valid. Root PHASE4_RESULTS item6 repeats invalid claim; correct it. |
| P4-T4 | w4: 420-candidate numeric D4-failure screen zero flags; Renyi entropies fail M1; 30+30 size7 coordinate-blocking supports; Koszul LB7; new hard coordblock_p3_23_ones; no Q=3/new H | **VALID NEGATIVE/DIAGNOSTIC**. Renyi H_alpha(T)<H_alpha(X) for alpha2,3,5,inf on explicit restriction → M1 violation; numeric screen only (no Q=3 proof); Koszul LB border rank not subrank; new coordinate-blocking supports exact by construction (not all 60/A=B certs re-audited by me); coordblock_p3_23_ones numeric-only, no cert. No new admissible H. |
| P4-T5 | w5 Theorem: min coordinate-blocking set=7 over 56 P3/70 F357 offdiag triples ⇒ every sound P3/77 tensor with ≤6 nonzero offdiag (support≤13) is coordinate-sealed, `Q(T)≥4` all T with nonzero diag; sharp at7 (O7) | **VALID / CONDITIONAL ON REPORTED MILP min7 (logic verified)**. If O has ≤6 triples and hits all35 W, it is a blocking set of size≤6 contradicting min7; hence some W unhit, T|_{W^3} diagonal nonzero, coordinate projection + row scaling gives D4 for every T. I did NOT independently rerun the HiGHS MILP; w4 found size7 blockers/O7 blocks35 in earlier audit. Conditional on min7 theorem valid; no claim for ≥7. |
| P4-T6 | O34 F567 numeric-only; hard77 E77_0,2,6,7,10,11,13,16,17,24,28 numeric; hard P3 rec6,8,9,10,11,13,15 numeric; ranks<64 | **OPEN / NUMERIC-ONLY**. F567 general max rank58–59 (sym37–39), no rank64/exact cert. E77 rank5/6/7 remaining max ranks56–59; P3 hard ranks51–59; residual~1e-16 only. No Q(T)=3 evidence, no proof Q≥4. |
| P4-T7 | Overall no corridor move; no Q=3, no Q~<theta, no H<theta; new exact Q≥4 on hard sparse 77 tensors E77_9,E77_20 (+E77_8,E77_30 pending in 14:44 root) | **OPEN / CORRECT NEGATIVE OVERALL STATUS**. New seals are lower bounds only: four hard77 (E77_9,E77_20,E77_8,E77_30) + nine P3 exact certs; no H<theta; corridor unchanged. |

## 3. Receipts in `outputs/`
- `audit_krawczyk64_E77_9.{json,out}`, `audit_krawczyk64_E77_20.{json,out}` — exact rational Krawczyk from reproduced numeric xstar.
- `audit_krawczyk64_persisted.{json,out}` — exact rational Krawczyk for all four persisted certificates E77_8,E77_30,E77_9,E77_20; `_all_four_exact_pass: true`; margins above.
- `audit_p4_p3_certs.{json,out}` — 9 exact P3 certificates verified over Q; method/W/blocks/A_rows.
- `phase4_pods_poll.log`.

## 4. Errata / scope notes
1. **w2 block-scan bug** (above): retract block/random-AB negative results; false negatives rec2,3; root item6 must be corrected. Coordinate screen and LS residuals stand.
2. **Root 14:44 statuses**: E77_8/E77_30 were "pending audit" (§0.2b) and still listed numeric-only (§0.5); our exact rational audit (and w1 exact audit) now ACCEPTS both. Final: four hard77 sealed (E77_9,E77_20,E77_8,E77_30); remaining 11 numeric-only E77_0,2,6,7,10,11,13,16,17,24,28.
3. **w5 threshold MILP**: min7 reported by w5, not rerun by me; theorem logic valid conditional on min7. Sharp: O7 blocks all35 with7; some size7 supports have exact block certs, not all size7 sealed.
4. **Different valid boxes**: my R=1e-10 margins~9.5e-11; w1/Pod V at R=1e-6 margins~3e-7; same inclusion/no contradiction.
5. **Koszul border-rank LBs** do not lower-bound subrank Q~; no seal follows.
6. **w4 420-candidate D4-failure screen** is numeric diagnostic only; zero flags does not prove Q≥4 or rule out Q=3 rigorously.
7. **No omitted-row or symmetry gap** in Krawczyk64: all64 equations,64 free vars,20 fixed at exact rational centers; exact Fraction intervals prove K(X)⊂int(X) ⇒ real zero ⇒ real maps.

## 5. Bottom line
**No complete proof, no equality, no strict all-n/tensor upper bound below theta, no new H.** New exact/computer-assisted **Q(T)≥4 seals**: four hard 77-support escape tensors E77_9/E77_20/E77_8/E77_30, nine P3 candidates rec0,1,2,3,4,5,7,12,14, plus prior O34 F357/F367, O7, 11 coordinate-sealed strata, w1 special points, etc. Remaining open: O34 F567, 7 hard P3, 11 hard 77, coordblock_p3_23_ones; no Q(T)=3, no Q~<theta, no H<theta. Corridor unchanged.
