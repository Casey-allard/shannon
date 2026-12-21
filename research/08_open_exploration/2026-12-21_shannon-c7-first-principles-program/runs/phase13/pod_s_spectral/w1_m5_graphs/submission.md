# Phase 13 submission — `c7-s-w1`: m=5 independent-line quotients `Q_H=C7^{⊠5}/H`

**Scope:** Phase 13, Pod S, task-110. Write scope only this directory.
**Status:** structural data and lift implication delivered; no Θ(C7) bound. Independent w1 computation completed enumeration/orbits all14 and graph/spectra/inertia/theta for first11 reps; remaining three structural values quoted from read-only w3/w2 at wrap. No `__pycache__`; no finite-only `Theta(C7)` claim.

## 1. Line/orbit classification (independently verified)

- Projective lines in F7^5: `(7^5−1)/(7−1)=2801`.
- `D5={0,±1}^5` size243. Admissible `H=span(v)` with `H∩D5={0}` (no nonzero multiple of v in D5): **2680**.
- Signed coordinate permutation group order `2^5·5!=3840`: **14 orbits**, sizes
  `40,80,80,80,120,120,160,160,160,160,240,320,480,480` summing **2680**.
- Reps match lead `m5_line_orbits.json` (R00..R13 order below); note rep for size480 is `(0,1,1,2,3)` (not `(0,1,1,2,4)`).

## 2. Quotient graphs `Q_H=Cay(F7^5/H, S)`, `S=π(D5\{0})` distinct cosets

- N=2401=7^4 vertices; H line size7. H∩D5={0} ⇒ no loops (`0∉S`); S symmetric; simple normal Cayley graph; vertex-transitive; all 14 connected.
- **π is not injective on D5 generally**; `degree=|S|` varies 188–242 (not 242 always). `edges=N·deg/2`. Collisions also create zero eigenvalues for R05 (96) and R09 (144).
- Spectrum via characters of `G=F7^5/H`: `H^⊥={k∈F7^5:k·H=0}` has 2401 elements; `λ_k=Σ_{s∈S} exp(2πi k·s/7)` over distinct S (real since S=-S). For w1-computed reps, formula inertia/distinct counts agree with w3; full table below.

| id | rep | orbit | degree | edges | inertia (+,-,0) | distinct eig | θ(Q_H) | theta-tight |
| :--- | :--- | ---: | ---: | ---: | :--- | ---: | ---: | :--- |
| R00 | (0,0,0,1,2) | 40 | 188 | 225694 | (185,2216,0) | 21 | 36.517283269 | no |
| R01 | (0,0,1,2,3) | 80 | 242 | 290521 | (819,1582,0) | 56 | 57.420379786 | yes |
| R02 | (1,1,1,1,2) | 80 | 226 | 271313 | (787,1614,0) | 86 | 57.420379786 | yes |
| R03 | (1,1,1,1,3) | 80 | 240 | 288120 | (845,1556,0) | 86 | 57.420379786 | yes |
| R04 | (0,0,1,1,2) | 120 | 206 | 247303 | (827,1574,0) | 107 | 57.420379786 | yes |
| R05 | (0,0,1,1,3) | 120 | 224 | 268912 | (833,1472,96) | 108 | 54.996518237 | no |
| R06 | (0,1,1,1,2) | 160 | 218 | 261709 | (925,1476,0) | 118 | 57.420379786 | yes |
| R07 | (0,1,1,1,3) | 160 | 236 | 283318 | (867,1534,0) | 133 | 57.420379786 | yes |
| R08 | (1,1,1,2,2) | 160 | 234 | 280917 | (899,1502,0) | 116 | 57.420379786 | yes |
| R09 | (1,1,1,3,3) | 160 | 238 | 285719 | (865,1392,144) | 114 | 57.420379786 | yes |
| R10 | (0,1,1,2,2) | 240 | 230 | 276115 | (803,1598,0) | 174 | 57.420379786 | yes |
| R11 | (1,1,1,2,3) | 320 | 242 | 290521 | (831,1570,0) | 53 | 57.420379786 | yes |
| R12 | (0,1,1,2,3) | 480 | 242 | 290521 | (827,1574,0) | 56 | 57.420379786 | yes |
| R13 | (1,1,2,2,3) | 480 | 242 | 290521 | (837,1564,0) | 53 | 57.420379786 | yes |

Target `θ^5/7=401.94265850107035/7=57.42037978586719`.

**Nonisomorphism:** the pairs `(inertia, distinct eigenvalue count)` are all distinct across 14 reps. R04 and R12 share inertia `(827,1574,0)` but have 107 vs56 distinct eigenvalues; all other inertia signatures differ. Hence no two orbit reps are isomorphic from these invariants; no extra GL(2,7)/other merging found.

**w1 verification boundary:** enumeration/orbits independently verified all14; graph degree/connectivity/spectrum/inertia/theta LP computed independently for first11 reps before wrap (matching w2/w3 values). Remaining three reps R11 `(1,1,1,2,3)`, R09 `(1,1,1,3,3)`, R13 `(1,1,2,2,3)` structural rows and all-14 theta values are from read-only w2/w3 outputs; w2 completed theta all14. No claim that w1 independently recomputed those three.

## 3. Theta-tight candidates (w2 complete; w1 agrees first11)

- **12 theta-tight reps:** all except R00 `(0,0,0,1,2)` with `θ=36.517283269=θ^3`, and R05 `(0,0,1,1,3)` with `θ=54.996518237`. Theta-tight list: R01,R02,R03,R04,R06,R07,R08,R09,R10,R11,R12,R13.
- w1's independent theta LP for first11 gave the same values (including 36.517283269 for R00, 54.996518237 for R05, target for other nine among first11); remaining three are tight per w2.

## 4. Lift equality and implication (no injectivity/covering needed)

Even though π is not injective on D5 for m=5 (many collapsed round edges), for every n:
```
α^H(C7^{5n}) = 7^n α(Q_H^n),   H a line of size7, Q_H simple quotient Cayley with S=π(D5\{0}).
```
Proof:
- If A independent in `Q_H^n`, preimage `π^{-n}(A)` has size `7^n|A|`. If two preimage points were adjacent in `C7^{5n}`, their cosets would be adjacent in `Q_H^n` (strong-product adjacency blockwise), contradiction. So `α^H≥7^nα`.
- If I is `H^n`-invariant and independent in `C7^{5n}`, its image A in `Q_H^n` is independent: if two image cosets were adjacent, there exist representatives u∈C,v∈C' with difference in `(D5\{0})^n`; H^n-invariance puts all points of C,C' in I, so u,v∈I adjacent, contradiction. Thus `α^H≤7^nα`.
Hence `Θ(C7)^5 ≥7 Θ(Q_H)`, and `Θ(Q_H)≤Θ(C7)^5/7≤θ^5/7`. Also `Θ(Q_H)≤θ(Q_H)`. Therefore **if ANY ONE of the 12 theta-tight reps satisfies `Θ(Q_H)=θ(Q_H)=θ^5/7`, then `θ^5/7=Θ(Q_H)≤Θ(C7)^5/7≤θ^5/7`, so `Θ(C7)^5=θ^5` and `Θ(C7)=θ`.** Existence of any single theta-tight Q_H suffices; non-tight reps R00,R05 have `θ(Q_H)<θ^5/7` and cannot force equality. Conversely Θ(C7)=θ does not force any Q_H theta-tight (one-way implication). Theta-tightness remains open for all12.

## 5. Comparison m=4 vs m=5

m=4 (Phase12): N=343, 8 signed-perm orbits, degrees62–80, six theta-tight target `θ^4/7=17.307456172184565`; non-tight `0012=11.006915699=θ^2`, `0113=16.576864043`; lift `α^H(C7^{4n})=7^nα(Q_H^n)` same proof.
m=5: N=2401, 14 orbits, degrees188–242, twelve theta-tight target `θ^5/7=57.420379785867`; non-tight R00 `θ^3`, R05. Both normal abelian Cayley quotients on `F7^{m−1}`; m=5 has more D5 collisions, variable degrees, and zero eigenvalues in R05/R09. w3 ILS alpha lower sizes (context only): 28,37,37,36,38,36,37,36,38,36,36,37,37,37 for R00..R13.

## 6. Files

- `scripts/01_m5_lines_graphs_theta.py` — full enumeration/orbits, graph/spectrum/inertia/theta code; run for 11 reps before wrap.
- `outputs/01_m5_summary.json` — consolidated table and verification status.
- `README.md`, `submission.md`.

No Θ(C7) bound claimed; theta-tightness open. No files outside scope; no git/installs/`__pycache__`.
