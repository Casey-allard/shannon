# c7-pod-e — Phase 27 lead (lead n6 crystal verified R_full<0; K* refutes R_J positivity on P6; R2/Rphi still positive)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-149` · **Phase:** 27 (goal round 26)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-149; created phase-27 dir + `PHASE27_BRIEF.md`; reactivated
   same five workers to verify lead n6 hitting-plane crystal and scan n6/n9.
2. Verified lead K exactly (basis v1=(1,1,2,4,6,4), v2=(5,3,2,1,5,6); K size49
   hitting{3,4}; K∩D6={0}; K⊥2401; Fourier support K; W^⊗6p=θ^-6 1 residual
   7.59e−19; exact u1 P6 minimizer): R_full=−.065347000818<0, R_J=.1056487669,
   R2=.1902534730, R_phi=.3288200506, H−L=.58806927074 (brief typo 4.47989
   corrected; 2401=7^4).
3. w2 found and w5 independently verified K* basis (4,2,1,4,3,0),
   (4,3,1,1,0,2): another exact u1 P6 minimizer with R_J=−.02039811996<0,
   R2=+.03074710797, R_phi=.32819457847, R_full=.04817111108, H−L=.58806927>0.
   Refutes R_J positivity on P6 relaxation only, not H−L/TRMI; R_J≤R2 holds.
4. w2 scan 647 subspaces: 96 R_full<0; min R_J K*; min R2/Rphi positive; no
   R2/Rphi≤0. w4 n9 limited 13 direct-sum constructions all positive; not
   exhaustive 3D. w5 PTC PASS5/5. All member docs present.
5. Synthesized `PHASE27_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase27_summary.json`.

## Outcome

- **Lead K verified exact; R_full<0 at lead K, R_J<0 at K*; both are u1 P6
  global minimizers; actual H−L positive. R_J/R_full positivity on face dead
  as proof routes; R2/Rphi remain positive at all tested incl K,K*; no
  R2/Rphi counterexample.**
- Missing all-n proof `R2≥c n` or `R_phi≥c n` (or true gap); no invalid
  support-E L; no unconditional Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase27_summary.json`.
Root: `PHASE27_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE27_BRIEF.md`.
