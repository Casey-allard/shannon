# LEDGER (Phase 15) — Pod E, task-115

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `invalid`, `empirical`, `proved`, `unproved`, `conditional`, `open`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-15 results | Status |
| :--- | :--- | :--- | :--- |
| X1 | **Support-size lower bound** | POD V AUDIT: H(Y|X)>=E[L(a)], L=logC(n,a)+a ln2, is INVALID. H(Y|X)>=H(Y|X,a) true, but support size gives H(Y|X,a)<=E[L(a)] (upper bound). Counterexample X constant, a uniform{0,1,2}, Y deterministic given a: H(Y|X)=ln3=1.0986 < E L=1.4256. Sgap=E L−μln(1/s) is EMPIRICAL ONLY, not a lower bound; Sgap≥κμ heuristic algebra only; all bound claims retracted | **invalid/retracted** |
| E1 | **Empirical Sgap values** | All positive as diagnostics only: p1 .0244143935 (min; EL .16227489,μ=Λ .23411318,target .13786050); BranchA s=.6 .04192639; uniform n1 .05485864; H u1 .07969927; Hdef .16500610; n2 S20 .18884449; p2 .19382736; S62 .34361177; S65-original .35872441; S65-search .35282904; p* .38322823; uniform n2/n3 .45535031/.98629901. w2 80/w4 23/w1 27 empirically positive; not bounds | **empirical only** |
| E2 | **Empirical Λ/μ** | Min known Λ=p* n3 s=.6 .129620369; next n2 S20 .14990438, S62 .16823648, S65 .17519844, p2² .19403411, p1 .234113, H .254749, Hdef .301676, uniform .526048. u1-face sampled min per n .234113/.194034/.207394/.194034; no Λ→0 found. No lower bound proved; s=1 codes Λ=0 global there; even uniform Λ bound would not fix invalid Sgap step | **empirical/open** |
| V1 | **Valid remaining lower bounds** | Phase-14 valid: chain H(Y|X)=ΣE H(q_i) exact; H(q_i)≥φ(C_i) ⇒ H−L≥Rphi=ΣEφ(C_i)−nΛln(1/s) valid; R2 via φ≥−lnC valid. Rphi min +.15249066 H u1; R2 min +.08125121 H u1; all tested positive; unproved uniformly. No valid new H(Y|X) lower bound obtained this phase; H(Y|X,a)≤E L(a) is upper bound, not useful | **proved bounds; unproved uniform** |
| K1 | **κ algebra** | κ=ln2−ln(1/u1)=ln(2u1)=.1042845748; Sgap_heuristic≥κμ, equality a∈{0,n},s=u1; only heuristic algebra, not H(Y|X) bound | **heuristic only** |
| O1 | **Open/missing** | prove Rphi≥c n>0 or R2≥c n>0 (or any H−L≥c n); or certified-global counterexample; support-size heuristic dead as proof | **open** |
| A1 | **Audit** | Pod V identified support-size direction error; lead retracted root Sgap bound claims; empirical tables retained as diagnostics only; w5/w3 status see member dirs; no counterexample | **corrected** |

## Verdict

- **Support-size lower bound step is INVALID** (Pod V): support gives upper bound
  `H(Y|X,a)<=E L(a)`; counterexample H(Y|X)=ln3<E L=1.4256. Sgap/κμ are empirical
  diagnostics only; all Phase-15 "lower bound" claims retracted. No uniform Λ
  lower bound proved either.
- **Valid Phase-14 lower bounds Rphi (min +.15249066) and R2 (min +.08125121)
  remain positive at tested points but unproved uniformly.** No valid new proof
  this phase; no certified-global counterexample; no solution. Corridor
  unchanged; no unconditional Theta bound; EOH out of scope.
