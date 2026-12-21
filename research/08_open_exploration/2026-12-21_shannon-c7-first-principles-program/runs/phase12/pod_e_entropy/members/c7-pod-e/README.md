# c7-pod-e — Phase 12 lead (Fourier-width lemma refuted at every n)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-104` · **Phase:** 12 (goal round 11)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-104; read `WILDCARD_IDEAS_2026-12-21.md`; created phase-12 dir +
   `PHASE12_BRIEF.md`; reactivated same five workers.
2. Computed DFT `q`/`H₂(q)` for known exact u1 minimizers and found the
   wildcard Fourier-width lemma `H₂(q)≤(n/3)ln7` false already at `p1` n=1
   (`.78615230>.64863672`), `p2` n=2 (`1.80688767>1.29727343`), and n=3
   (`p1³ 2.35845689>ln7`, `p1⊗p2 2.59303997>ln7`); hyperplane H equality ln7.
3. Verified Rényi-2 uncertainty and true collision bound still hold at all
   these points; identified FW as sufficient but not necessary, with slack
   identity `M_p=S−E_q`. Documented no corrected q-only linear width can imply
   collision (p1^{⊗n} forces C≥.7861523 > ln7/3=.648637); cone C2 not generated
   by C1 tensors.
4. Synthesized `PHASE12_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase12_summary.json`.

## Outcome

- **Fourier-width route dead as stated** (false every n≥1; lower quartic
  inequality false; n3 LP vertices all fail width max H₂(q)=2.98210298;
  hyperplane cosets equality).
- **True collision/entropy floors, weak TRMI remain open/unrefuted**; all tested
  points pass true collision and Rényi-2 uncertainty; no certified counterexample;
  no solution. w5 PTC PASS 7/7.

## Files

`README.md`, `submission.json`, `outputs/lead_phase12_summary.json`.
Root deliverables: `PHASE12_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `PHASE12_BRIEF.md`.
