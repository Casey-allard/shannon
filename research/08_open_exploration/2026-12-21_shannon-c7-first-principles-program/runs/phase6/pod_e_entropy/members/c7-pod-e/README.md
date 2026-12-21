# c7-pod-e — Phase 6 lead (boundary KKT and s=u1 face: two exact refutations)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-78` · **Phase:** 6 (goal round 5)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
EOH out of scope; no finite-only Theta claim.

## What the lead did

1. Claimed task-78; read PHASE5_SYNTHESIS; created phase-6 dir and
   `PHASE6_BRIEF.md`; reactivated same five workers focused on boundary KKT and
   the s=u1 face.
2. Independently verified (numpy) and coordinated the exact global counterexample
   at n=3, s=u1 found by w2: `H={x in F7^3: x0+2x1+3x2=0 mod7}`, `p=1/49`
   uniform on H; `W_{u1}^{⊗3}p=theta^{-3}1`; `p in ker R_3∩Δ=Argmin_3(u1)`.
   Exact stats: `H=ln49=3.891820298`, `Δ=.0980115451`, `Λ=.2547493210`,
   `I_q=3.1477486157`, **TRMI ratio `.0934110919 < 1/8`**; RENYI(3/2)
   `D=3.2740858587`, ratio `.718453084<1`; face floors fail. w5 rigorous
   intervals confirm.
3. Verified the further KKT deformation (w1/w3): same `p_H` is boundary KKT with
   strict SOSC for all `s∈[u1,.6]`, `m_H(s)=(1+2s^3)/49`; at s=3/5 exact
   `m=179/6125`, on-support `Wp=m`, off-support min `192/6125` (slack
   `13/6125`), TRMI ratio `.116944948<1/8`, RENYI `.903173<1`. Hence the
   all-KKT/SOSC strengthening is also refuted for `s>u1`; remaining open target
   is global minimizers only on `(u1,3/5]`.
4. Wrote `PHASE6_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
   `POD_REPORT.md/json`; ensured worker corrections (w1/w3/w4 READMEs updated;
   w5 audit 10/10 PASS).

## Outcome

- **Global-minimizer TRMI(1/8) REFUTED on closed `[u1,3/5]`** at n=3,s=u1
  (exact global counterexample); RENYI(3/2), RENYI-LP, S8, u1-face floors fail
  there. Conditional `Theta<=3.3093664483` not assertable on closed window.
- **All-KKT/SOSC TRMI(1/8)/RENYI(3/2)/RENYI-LP REFUTED for `s>u1`** by the same
  hyperplane `p_H` (exact rational at s=3/5; TRMI `.116944948<1/8`, strict SOSC);
  KKT-universal constant `<=.11694495` at s=.6 (and `<=.0934110919` uniformly on
  `(u1,3/5]` via limit s→u1+).
- **Remaining open:** global-minimizer TRMI/RENYI only on `(u1,3/5]` (or
  weakened beta at u1); all known global candidates pass (p* `.145288` at .6);
  no global counterexample s>u1 found. Global certification unchanged (K1 n=2
  lower `.092765173`, gap `.000491897`, .52746%).
- Other results: exhaustive n=1 and extensive n=2/n=3 exact rational KKT searches
  found no other violations; independent-set Δ=0 KKT barrier proven (no such KKT
  n≤3); u1 face Fourier/zero-mode structure and dimension correction.

## Files

`README.md`, `submission.json`, `outputs/lead_phase6_summary.json`.
Root deliverables: `PHASE6_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `PHASE6_BRIEF.md`.
