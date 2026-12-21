# c7-pod-l — Phase 12 lead member: exact/certified α of m=4 quotient graphs

> **CORRECTION (Phase 13, P12-CORR-ALPHA108):** `alpha(C7^4)=108` is only a lower bound; authoritative record is `108 <= alpha(C7^4) <= 112` (Lean upper 114). Any upper `alpha(Q_H)<=15` derived from exact108 in this Phase-12 report is **RETRACTED**. Correct lift upper is 16. Phase 13 replaces intervals by direct MILP/B&B certificates without alpha(C7^4) input: alpha=15 exact for (1,1,1,3),(1,1,1,2); alpha=14 exact for (0,1,2,3),(1,1,2,2),(0,1,1,3); 14<=alpha<=15 for (0,1,1,2); no16-set.


**Role:** lead `c7-pod-l` (same 6 roster: lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-106` (`solve-p12-l`).
**Phase-12 dir:** `runs/phase12/pod_l_lower/`.

## Object

`C7^⊠4` (2401 vertices); independent line `H≤F7^4` (`H∩D4^×=∅`,
`D4={0,±1}^4`); quotient `Q_H=Cay(F7^4/H,S_H)` on343 vertices
(`S_H=` image of `D4\{0}`), degree `|S_H|` 62–80. Quotient Cayley graph on
`Z7^3`.

## Key structural finding (six vs five)

- 400 projective lines in F7^4; **360 independent**.
- Full linear Aut(D4^×)=B4 (signed perms) order384; 360 independent lines
  form **8 orbits** (sizes24,48,48,32,32,32,48,96) with reps
  `(0,0,1,2),(0,1,1,2),(0,1,1,3),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3)`.
- Abelian-Cayley theta LP (Fourier nonneg tχ, x(s)=0 edges; validated C5
  √5 and C7 θ): **Lovász θ=θ(C7)^4/7=17.307456172184565 for SIX orbits**:
  `(0,1,1,2)` deg68, `(1,1,2,3)` deg80, `(0,1,2,3)` deg80, `(1,1,2,2)`
  deg76, `(1,1,1,3)` deg78, `(1,1,1,2)` deg72.
  Other two are not tight: `(0,0,1,2)` deg62 θ=11.006915699;
  `(0,1,1,3)` deg74 θ=16.576864043.
- **Schrijver θ′ is tight for FIVE** (not deg68: θ′=17.180196<θ; θ′ deg74
  =15.367025). Wildcard's "five Delsarte theta-tight" = θ′ count; Lovász
  θ (the quantity in the equality theorem) tight for **six**.
- Lead independently recomputed θ via transcription LP (C5/C7 calibrated);
  w2 independently reconciled six/five.

## Alpha results (six Lovász-tight graphs)

Upper bound: every independent m-set in Q_H lifts to a 7m-word code in
C7^4 (union of cosets; H independent); retained exact **α(C7^4)=108**
implies 7m≤108 ⇒ **m≤15** for every Q_H (stronger than θ upper17.307).
A 16/17-set would contradict α(C7^4)=108.

| rep H | deg | θ Lovász | θ′ Schrijver | certified α | evidence |
|---|---:|---:|---:|---|---|
| (1,1,2,3) | 80 | 17.307456 | 17.307456 | **15 exact** | w3 HiGHS MILP `kOptimal`15, 78.3s; w1/w5 verified15-sets |
| (1,1,1,3) | 78 | 17.307456 | 17.307456 | **15 exact** | w1 verified15-set; lead re-verified pairops vs w1 graph S (0 conflicts); w5/w2 lower; upper15 lift |
| (1,1,1,2) | 72 | 17.307456 | 17.307456 | **15 exact** | w1 & w5 verified15-sets; w4 MILP incumbent15; upper15 lift |
| (0,1,2,3) | 80 | 17.307456 | 17.307456 | **14–15** | w1/w4/w5 verified14-sets; upper15 lift; 15 not found |
| (1,1,2,2) | 76 | 17.307456 | 17.307456 | **14–15** | w1/w5 verified14-sets; upper15 lift; 15 not found |
| (0,1,1,2) | 68 | 17.307456 | 17.180196 | **14–15** | w4 verified14-set; lead re-verified pairops vs own graph (0 conflicts); upper15 lift; 15 not found |

Exact15 for three graphs; open {14,15} for three graphs (deg80 rep0123,
deg76, deg68). No 16/17 exists (lift+α(C7⁴)=108). w5 found verified15-sets
also for deg80 rep1123 and deg72; w1 found deg78,deg80rep1123,deg72.

Lifts: size15 ⇒ 105-word code in C7^4, rate `105^{1/4}=3.201085873`;
size14 ⇒98 words, rate3.146346284; both below certified3.2588407547. No
improvement to Θ lower. `Q_H²` not attempted (no 16/17 witness; no theta-rate
signal).

## Theta-tightness status

Open: `Θ(Q_H)=θ(Q_H)=17.307456` unproved for all six; finite exact α=15
(or bracket14–15) is a finite gap only. If `Θ(Q_H)=θ(Q_H)` then lifting
α(C7^{4n})≥7^n α(Q_H^n) gives Θ(C7)^4=7θ(Q_H)=θ(C7)^4 ⇒ Θ(C7)=θ(C7)
(conditional, one-way). No finite-only Θ claim; corridor unchanged
`3.2588407547461085≤Θ(C7)≤3.3176672073940954`.

## Files

`scripts/{aut_d4.cpp,qgraph_m4.cpp}` (sources; binaries deleted),
`outputs/{aut_d4_orbits.txt,aut_d4_log.txt,heur_all8.txt,...}`. Worker
outputs under `members/c7-l-w1..w5`.
