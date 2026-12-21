# c7-pod-e — Phase 15 lead (support-size lower-bound step INVALID; empirical only)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-115` · **Phase:** 15 (goal round 14)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What happened

1. Claimed task-115; created phase-15 dir + `PHASE15_BRIEF.md`; reactivated same
   five workers on the support-size bound `H(Y|X)>=E[log C(n,a)+a ln2]` and
   lower bounds on Λ.
2. Computed empirical Sgap/Λ tables (w1/w2/w4): Sgap positive everywhere
   (min p1 n1 u1 +.0244143935; H u1 .07969927; p* .38322823; S62 .34361177;
   S65 .35872441; etc.); min known Λ=p* .129620369; no Λ→0 found.
3. **Pod V audit found the support-size step INVALID:** `H(Y|X)>=H(Y|X,a)` is
   true, but support size `C(n,a)2^a` gives the UPPER bound
   `H(Y|X,a)<=E[L(a)]`, not a lower bound on H(Y|X). Counterexample: X constant,
   a uniform on {0,1,2}, Y deterministic given a: H(Y|X)=ln3=1.0986 <
   E L=1.4256. w5 also found explicit window-global refutation: H×H n6 u1
   E L=2.19696479 > H(Y|X)=1.48814336 (excess .70882143), Sgap=1.29689070 >
   actual gap H−L=.58806927.
4. **Retracted all claims that Sgap is a lower bound or proof route.** Sgap,
   κ=ln2−ln1/u1=.1042845748, Sgap≥κμ are empirical/heuristic diagnostics only,
   not bounds on H(Y|X)/H−L. Empirical tables retained as diagnostics only.
5. Corrected `PHASE15_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
   `POD_REPORT.md/json`; recorded valid Phase-14 lower bounds Rphi (min
   +.15249066 at H u1) and R2 (min +.08125121 at H u1) remain positive/tested
   but unproved uniformly. No valid new H(Y|X) lower bound obtained; no
   certified-global counterexample; no solution. w3 docs present and corrected (independently confirmed support-size step invalid).

## Files

`README.md`, `submission.json`, `outputs/lead_phase15_summary.json`.
Root deliverables: `PHASE15_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `PHASE15_BRIEF.md`.
