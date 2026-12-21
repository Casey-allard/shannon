# c7-pod-e — Phase 23 lead (n2 P2 p2 exact/best sampled; no below-p2/negative; B1 positive P2 samples; global proof open)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-138` · **Phase:** 23 (goal round 22)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-138; created phase-23 dir + `PHASE23_BRIEF.md`; reactivated
   same five workers to attack R_J/B2 positivity on n2 u1 face P2 (dim24).
2. Compiled exact p2 in Q(u1) (`W^⊗2p2=θ^{-2}1` all49 states exact, support21
   nonlinear vertex; EC formulas; 70-digit R_J `.23469653145681188`, B2
   `.22611466941223177`), p1² `.4099998068/.3890568830`, uniform n2
   `1.4071988216/1.0602493856`.
3. Workers searched P2: w1 1200 unique random LP vertices p2 min, next support24
   .27105/.25214; w4 150 LP vertices p2=LPvertex108 min, mixtures/rays above,
   B1 positive all250 P2 samples min vertex .17877708; w3 100 LP min
   .278396/.253438, 199 segments concave-like 199/199 no proof; w2 340 points
   min p2, SLSQP/Powell return p2, slopes at p2 positive R_J1.1038–1.5574,
   B2 1.0205–1.4337. No below-p2/negative.
4. B1 observation: `B1=Σ(1−EC)−target≤B2≤R_J`; positive on P2 samples but
   fails H/H×H; if B1≥0 proved on P2 then B2/R_J>0; unproved.
5. Synthesized `PHASE23_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase23_summary.json`.

## Outcome

- **p2 exact in Q(u1) and best sampled/optimized P2 point; no below-p2 or
  negative R_J/B2; no certified counterexample.** No exact global P2 proof,
  SOS or interval certificate; concavity-like behaviour unproved; B1≥0 on P2
  is a possibly simpler unproved target. Even n2 min alone not all-n/window.
- w5 PTC PASS 5/5. If uniform R_J≥c n (or B2/B1) proved ⇒ positive weak TRMI
  and conditional Θ<θ; no unconditional Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase23_summary.json`.
Root: `PHASE23_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE23_BRIEF.md`.
