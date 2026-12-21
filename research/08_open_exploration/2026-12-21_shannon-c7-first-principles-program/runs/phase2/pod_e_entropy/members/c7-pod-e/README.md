# c7-pod-e — Phase 2 lead (TRMI(1/8) proof / certified-GLOBAL counterexample)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-60` · **Phase:** 2
**Roster:** unchanged 6 (`c7-pod-e` + `c7-e-w1..w5`); no new agents.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
No finite-only Theta claim; EOH out of scope (locally refuted), not revived.

## What the lead did in Phase 2

1. Read `PHASE1_SYNTHESIS.md`; claimed task-60; created
   `runs/phase2/pod_e_entropy/` with `PHASE2_BRIEF.md`; reactivated the same five
   workers in one batch.
2. Focused the pod exclusively on TRMI(1/8): all-n proof via spectral / log-Sobolev /
   HGR / correlation inequalities, or certified-GLOBAL counterexample at n=3/4 via
   branch-and-bound/copositivity. EOH excluded.
3. Synthesized worker results into root `PHASE2_RESULTS.md/json`, updated
   `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`.
4. Lead summary script `scripts/lead_phase2_summary.py` ->
   `outputs/lead_phase2_summary.json` compiles/checks key phase-2 numbers:
   - S8 spectral sufficient ratios (p* `.143224`, n2 `.161060`, n1 `.304738`,
     S62 `.124248 < 1/8` fail); S8 is global-only.
   - RENYI(3/2) sufficient candidate ratios: window min `1.153203` at p*; S62
     `1.004390` and S65 `1.081989` survive; crystals `.490878/.492454` fail;
     S62 alpha threshold `1.693414985`.
   - K1 n=2 values agree between w2 and w4 to `~1e-8`: s=.56/.58/.60
     `.09108036/.09195460/.09276517`; rational LDL^T certificate
     `m_K1 >= 92765173/1000000000 = .092765173`, gap to candidate `.000491897`
     (0.527%); K1 n=3 SCS incomplete, no bound.
   - certified-global crystal s=.70-.95 EOH ratios `.3019-.3095` (reference);
     TRMI ratios `.0607-.0616` from phase 1/w1/w5.

## Outcome

- **No all-n proof of TRMI(1/8).** **No certified-GLOBAL counterexample inside
  `[u1,3/5]` at n=3/4**; only certified-global TRMI failures are outside the window
  (n=2 crystals s>=.70 ratios `.0607-.0616`; s=1 crystals).
- **New proved spectral identities/inequalities:** trace identities
  `Tr K=1/m`, `Tr M^2=1+chi^2`, `q_x=m sum d_x^2`, `Tr M^2>=q_x/m`; Schur–Horn
  `nDelta>=H(pi)-L_n>=0`; spectral sufficient S8 (global-only; fails S62); new
  RENYI(3/2) sufficient candidate (survives S62/S65; unproved).
- **Obstructions:** K reducible/zero spectral gap on candidates; no MTP2 ordering
  (0/5040) so FKG/HGR/Griffiths lattice route unavailable; Rényi-2/collision,
  stronger-H, water-filling, cap+collision and linear bounds fail; product
  induction cannot start; non-crystallinity route closed.
- **Global certification:** DNN exact `vartheta^{-n}`; K1 n=2 lower bound plus
  rational LDL^T cert strictly below candidate; KKT-MILP incomplete; K1 n=3
  incomplete; n=2 s<1, n=3 p*, n=4 global OPEN.
- **Conditional Theta value** `<=3.3093664483` remains conditional only.

## Files

- `scripts/lead_phase2_summary.py`, `outputs/lead_phase2_summary.json`.
- `submission.json`.
