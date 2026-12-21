# c7-v-w3 — Phase-4 independent adversarial audit of Pod T (sparse Q~, hard candidates, Krawczyk64)

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-71`.
**Write scope:** `runs/phase4/pod_v_verify/c7-v-w3/` only (phase0–3 read-only).
**Env:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Final status
Audited Pod T phase-4 root `PHASE4_RESULTS.md` (14:44 rev), `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, lead/w1–w5 submissions and outputs. Poll log `outputs/phase4_pods_poll.log`.

**Verdict: no complete proof exists. No Q(T)=3, no certified Q~(T)<theta, no admissible H(T)<theta, no new geometric spectral point; Theta(C7) corridor unchanged.**

**New exact result (lower bounds only):** four hard 77-support escape tensors sealed at `Q(T)>=4` by full 64-equation rank-64 Krawczyk64, independently verified with **exact-rational Fraction interval arithmetic**:
- E77_9_rank(7,7,7)_sz33: min exact margin 9.556791401077e-11 (R=1e-10)
- E77_20_rank(7,7,6)_sz34: 9.989350788936e-11
- E77_8_rank(7,7,6)_sz34: 9.984913894810e-11
- E77_30_rank(7,7,6)_sz34: 9.991614683106e-11
⇒ real maps (A⊗B⊗C)T=D4 ⇒ Q(T)≥4 over R/C ⇒ H(T)≥4 for every admissible M1–M3 H. w1/Pod V exact audits agree (wider R=1e-6 boxes, margins ~3e-7).

**Also verified:** all nine persisted exact P3 D4 certificates — coordinate rec0,1,5,7,12,14; block A=B rec2,3,4 (maps now persisted; resolves phase2 rec2/3/4 unpersisted errata). Remaining hard P3 rec6,8,9,10,11,13,15 numeric-only. O34_allones F567 numeric-only (general max rank58–59, no rank64); remaining 11 hard77 numeric-only (E77_0,2,6,7,10,11,13,16,17,24,28).

## Erratum (major)
w2 phase4 `screen_phase4.py eval_M` loops over the 0/1 entries of `blocks_to_rows` rows instead of block vertex indices, so its M matrix is wrong. Its "exhaustive A=B 8400-block scan / random AB: no certificate for P3rec0,1,2,3,6" is **invalid**; rec2/3 actually have verified exact block certs (w3 maps). Retract w2 block/random-AB negative claims; coordinate screen and LS residuals remain valid. Root PHASE4_RESULTS item6 must be corrected.

## Deliverables
- `submission.json` — 7 candidate verdicts, 10 errata/scope notes.
- `submission.md` — full report.
- `scripts/` — `audit_krawczyk64_E77_9.py`, `audit_krawczyk64_E77_20.py`, `audit_krawczyk64_persisted.py`, `audit_p4_p3_certs.py`, `build_submission.py`.
- `outputs/` — `audit_krawczyk64_E77_9.{json,out}`, `audit_krawczyk64_E77_20.{json,out}`, `audit_krawczyk64_persisted.{json,out}` (ALL FOUR exact pass), `audit_p4_p3_certs.{json,out}`, `phase4_pods_poll.log`.

## Errata / scope summary
1. w2 block-scan bug → false negatives; retract; root item6 invalid.
2. Root 14:44 statuses: E77_8/E77_30 pending → now ACCEPTED exact by my rational audit + w1; four sealed, 11 remaining numeric-only. E77_20 accepted; E77_9 accepted.
3. w5 threshold theorem (≤6 nonzero offdiag ⇒ coordinate-sealed, Q≥4 all T with nonzero diag): logic valid; min blocking set7 reported by w5 MILP, not independently rerun by me. Sharp at7; not all size7 supports sealed.
4. w4: 420-candidate D4-failure screen numeric diagnostic only; Rényi flattening entropies fail M1; Koszul LB border-rank not subrank; new coordblock_p3_23_ones numeric-only. No Q=3/new H.
5. Krawczyk64 proofs: 64 equations,64 free vars,20 fixed at exact rational centers, exact Fraction intervals, strict K(X)⊂int(X); no symmetry/omitted-row gap.

**Bottom line:** no Q(T)=3, no Q~<theta, no H<theta, no new spectral point, no corridor movement. New exact Q≥4 seals on four hard 77 tensors and nine P3 candidates; O34 F567, 7 hard P3, 11 hard 77 and new coordblock_p3_23_ones remain open. ML-P4 unresolved.
