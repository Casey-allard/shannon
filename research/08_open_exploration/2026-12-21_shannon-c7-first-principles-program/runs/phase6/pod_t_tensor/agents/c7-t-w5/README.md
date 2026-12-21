# c7-t-w5 — Phase 6: symmetry audit, symmetric Krawczyk40 exact certificates, reconciliation

Phase-6 worker of Pod T (`c7-pod-t`, task-82). Writes only here; phases 0–5 read-only.
Pinned Python 3.15 `-B -W error`, `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`;
no installs/git/network/pycache/binaries/.npy/.npz.

## Deliverables
- `OBSTRUCTION_P6.md` — full report.
- `CLAIM_LEDGER_P6.md` — claim ledger.
- `submission.json` — machine-readable status/evidence.
- `scripts/{reproduce_symmetries.py, exact_audit_symK40.py, lib_exact.py}`.
- `outputs/` — symmetry reproduction, exact audits E77_0/10/11, F2 slice evidence, logs.

## Headline results
1. **Symmetries independently reproduced for all 9 remaining candidates:** E77_0,6,10,11,13,
   16,24,28 invariant under swap modes 0↔1; F567_O34 under swap 1↔2; identity+transposition
   are exactly the S3 mode automorphisms; vertex dihedral autos 2; 64 target equations have
   exactly 40 orbits under the swap (16 fixed +24 pairs; 24 duplicates). Evidence
   `outputs/symmetry_reproduction.json`.
2. **Exact-rational Fraction audit of w3 symmetric Krawczyk40: E77_0, E77_10, E77_11 ACCEPT.**
   For each: full J40 rank mod 1000003 & 1000033 = [40,40]; selected 40×40 J rank [40,40];
   exact Krawczyk inclusion on all 40 distinct symmetric equations at radius 1/1e10, exact
   min margins: E77_0 `9.99991200956174e-11`, E77_10 `9.998524162627578e-11`, E77_11
   `9.999934214022232e-11`. Covers all 64 target rows by exact swap symmetry ⇒ real
   `(A⊗B⊗C)T=D4` ⇒ `Q(T)>=4` computer-assisted exact; every admissible H gives ≥4. (w1 corrected
   audit agrees; earlier w1 E77_0 negative-margin log was buggy/superseded.)
   Caveat: symmetric 40-row existence does not imply full 84-var maps-only rank64; no generic
   stratum dominance claimed from it.
3. **Updated remaining certificate-less set = 6:** E77_6, E77_13, E77_16, E77_24, E77_28,
   F567_O34_allones. (E77_0,10,11 now sealed; previously 9.) E77_6 w3 reports
   NO_RANK40_SYMMETRIC_POINT (record max_rank ambiguous 39/40; no accepted pass). E77_13,16,24,
   28,F567 pending at finalisation; all numeric-only (general maps ranks 56–60; F567 O34 max
   58–59, symmetric 37–39).
4. **Pod V Phase-5 note (a) substantiated (F2 only):** `outputs/F2_slice_strata_evidence.json`:
   exhaustive over all 2^14=16384 F2 matrices with diagonal 1 and offdiag only cycle-neighbour
   edges gives rank distribution {4:49,5:2226,6:9235,7:4874}, min 4; hence all-T Q≥4 over F2
   for size-21 slice strata rel(0,±1) (and rel(±1,0) by permutation). Valid F2 only; no
   other-field claim. Note (b) w3 README/screens stale statuses superseded; (c) no
   .npy/.npz/.pyc/__pycache__ anywhere in phase6 Pod T tree.
5. **Structural status:** mode-swap symmetry reduces 64 equations to 40; Krawczyk40 seals 3
   more; remaining 6 open. All-T threshold still ≤6 offdiag (support ≤13); no proof beyond;
   size-7 blocking arbitrary coefficients numerically D4-solvable but fixed block ansatz not
   universal. Errata carried/reconciled in OBSTRUCTION_P6 §4.

Reproduce:
```bash
cd runs/phase6/pod_t_tensor/agents/c7-t-w5
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/reproduce_symmetries.py > outputs/symmetry_reproduction.log 2>&1
for nm in E77_0 E77_10 E77_11; do $PY -B -W error scripts/exact_audit_symK40.py $nm > outputs/exact_audit_sym40_$nm.log 2>&1; done
```
