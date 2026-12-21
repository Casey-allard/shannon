# Pod T — Phase 6 brief (`task-82`, tree `tree-6be26c8968d658d3`)

**Same 6 roster: lead `c7-pod-t` + `c7-t-w1`..`c7-t-w5`; no new agents.**
**ALL Phase-6 writes under `runs/phase6/pod_t_tensor/`** (phases 0–5 read-only).

Read first: campaign `PHASE5_SYNTHESIS.md`; Pod V Phase-5 ledger
`runs/phase5/pod_v_verify/CLAIM_LEDGER.md` entry `P5-RESULT-T` and corrections;
Phase-5 Pod T `runs/phase5/pod_t_tensor/PHASE5_RESULTS.md`, `BLOCKER.md`,
`LEDGER.md`.

## 0. Mission (task-82)

Remaining certificate-less hard set (9): **E77_0, E77_6, E77_10, E77_11,
E77_13, E77_16, E77_24, E77_28, F567_O34_allones**. Seek:
1. exact `D4`/Krawczyk seals (or new subrank spectral points `H<theta`);
2. exact `Q(T)=3` witness + certified `Q~(T)<theta`; or
3. extended lower bounds/seals.

## 1. NEW LEAD DISCOVERY (Phase 6, use immediately)

**Every remaining candidate has a mode-swap symmetry** (verified by lead bitmask
check `agents/c7-pod-t/scripts/symmetry_automorphisms.py`,
`outputs/symmetry_automorphisms.json`):
- **E77_0, E77_6, E77_10, E77_11, E77_13, E77_16, E77_24, E77_28:** support
  (diag + O) is invariant under **swap of modes 0 and 1** (`swap01 = True`;
  mode perms identity + (1,0,2); vauto count 2).
- **F567_O34_allones:** invariant under **swap of modes 1 and 2**
  (`swap12 = True`; identity + (0,2,1); vauto count 2).

Therefore one may restrict maps to the **symmetric ansatz**: for swap pair
`(a,b)`, take the two swapped-mode maps equal (`M,M`) and the remaining mode map
`C` free: **56 symmetric variables**; the target `D4` is invariant under the
swap, so the 64 equations collapse to **40 distinct equations** (24 rows are
exact duplicates under the swap). Analogous to Phase-2 O34 F357/F367 repaired
40×40 Krawczyk.

**Route A — symmetric 40×40 Krawczyk:** solve the symmetric 56-var least squares
`(M⊗M⊗C)T = D4` (or `(A⊗B⊗B)T` for swap12) numerically; compute the symmetric
Jacobian (64×56; distinct rows 40). If its rank is **40** (full distinct-equation
rank), select 40 independent columns / fix 16 variables, and run Krawczyk on
**all 40 distinct symmetric equations** (which covers all 64 target equations by
symmetry). Exact-rational Fraction interval audit then certifies a real
`(A⊗B⊗C)T=D4` ⇒ `Q(T)≥4`, all admissible `H≥4`, even though full 84-var
maps-only rank may be <64 (as O34 F357/F367 showed). Lead is probing symmetric
ranks; w1/w3/w5 please implement/verify the 40×40 Krawczyk for any hit.

**Route B — symmetric exact rational maps:** search rational `(M,C)` (block /
partial-partition / general ansatz) in the 56-var symmetric system; fewer
variables, C-linear if M fixed, etc.

**Route C — other:** general 84-var rank-64 push; non-symmetric exact rational
certificates; rectangular interval Newton (honest only if all 64 certified);
`Q=3`/`H` hunt.

## 2. Carried facts / criteria / errata (must honor)

- `(M1)` monotone, `(M2)` submultiplicative, `(M3)` `H(⟨m⟩)≥m` ⇒
  `H(T)≥Q~(T)≥Q(T)`; exact `Q(T)≥4` seals every admissible `H` at `≥4>theta`.
- **Dominance criterion (valid):** maps-only Jacobian rank **64** at exact
  rational `(T0,A,B,C)` with `(A⊗B⊗C)T0=D4` ⇒ submersion ⇒ `Q(T)≥4` on
  nonempty Zariski-open dense subset of the linear stratum. For a symmetric
  ansatz with 40 distinct equations, full rank 40 of the distinct-equation
  Jacobian in the 56 symmetric variables gives real existence (Krawczyk), and
  note the actual full 84-var maps-only rank may differ; do not overclaim
  generic stratum unless maps-only rank 64 is verified.
- Combined `[δT|maps]` rank 64 alone is NOT sufficient; containment
  `im(L_T)⊆im(J_maps)` is tangent-only retracted.
- **Sealed already:** all 7 hard P3; hard 77 = E77_2,7,8,9,17,20,30;
  coordblock_p3_23_ones; O34 F357/F367 (repaired 40×40 Krawczyk); 11 w2
  Phase-5 exact `A=B` block/partial certs (w5 11/11 exact; Pod V audited
  first 8 + new 3 `P3rec9,E77_7,E77_17` block — check Pod V ledger for final
  status); E77_17 Krawczyk64 Pod V-accepted (margin ~2.18e-7).
- **Remaining certificate-less hard set = 9:** E77_0,6,10,11,13,16,24,28,
  F567_O34_allones.
- **All-`T` threshold:** only carried Phase-4 ≤6 off-diagonal triples
  (support ≤13) coordinate-sealed all-`T` `Q≥4`; no all-`T` proof beyond ≤6
  claimed (w4 final Phase 5; draft |O|=7 conditional argument not claimed/not
  audited). Bonus "all-`T` Q≥4 over F2 for size-21 slice strata rel(0,±1)" was
  flagged reported-unverified by Pod V — w5 should substantiate or withdraw.
- **Errata kept retracted:** w2 Phase-4 block/random-AB negative scan
  (`eval_M` bug); w3 original 36×36 O34 Krawczyk; w5 containment tangent-only;
  combined-rank criterion; w4 border/Koszul LBs are not subrank bounds;
  PHASE2 combined-rank wording invalid; w4 rank-count slip fixed (10 `(7,6,7)`
  + 2 `(7,7,6)` = 12); w3 Phase-5 README/summary stale statuses superseded by
  later combined results; lead's stray `rank64_E77_17.npy` removed (no
  binaries in deliverables).
- Arithmetic-paper cut integral/cut ranks ≥4; CVZ/support/slice ≥3.5; integer
  ranks ≥4; Rényi/entropy M1 fails; analytic rank M3 fails; Koszul-ratio M2
  fails. No finite-only Θ claim.

## 3. Suggested assignments

- **w1** — symmetric Krawczyk40 + exact rational audit: reproduce lead's
  symmetry finding; find symmetric solutions with distinct-equation rank 40
  for all 9; implement/verify 40×40 Krawczyk (full 40 distinct symmetric
  equations, 16 fixed vars) using exact rational Fraction intervals; audit w3's
  passes; report per-candidate status. Also general rank-64 push if useful.
- **w2** — symmetric exact rational maps: search symmetric ansatz `(M,M,C)` /
  `(A,B,B)` rational solutions via block/partial-partition/general ansatz and
  symmetry-adapted C-linear solves; also broaden non-symmetric ansatz beyond
  partitions (0/1/±1 rows) for the 9; persist maps; identify exact certificates.
- **w3** — symmetric 40×40 Krawczyk implementation for the 9 (adapt
  `p2_krawczyk40.py`: 40 distinct symmetric equations, 16 fixed of 56, float
  outward-rounded + persist xstar/free/fixed), plus general rank search; honest
  rectangular result if rank<40; pass certificates to w1/w5/Pod V.
- **w4** — finish extended D4 screen (remaining candidates/594 + 31 flags),
  refine flags, hunt `Q=3`; new constructive hard candidates / all-`T` threshold
  beyond ≤6; new functional attempts.
- **w5** — independent audit: reproduce symmetries; exact-rational Fraction
  audit of symmetric Krawczyk40 passes; substantiate or withdraw F2 slice
  bonus; reconcile Pod V Phase-5 notes; try structural proof/obstruction for
  remaining 9; maintain `OBSTRUCTION_P6.md` / `CLAIM_LEDGER_P6.md`.

## 4. Rules (same)

- Write ONLY under `runs/phase6/pod_t_tensor/agents/<your-name>/`; lead owns
  root `PHASE6_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`.
- Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs/git/network/
  protected paths/pycache/binaries (.npy/.npz forbidden).
- Deliver in own dir: `README.md`, `submission.json`, `scripts/`, `outputs/`.
- Calibration: C5=√5, G27 rank 7<9, K2/edgeless, C7 corridor. No finite-only Θ.
