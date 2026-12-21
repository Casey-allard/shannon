# Pod L — PHASE 5 BLOCKER: exact α(Q²)∈{21,22}; theta-tightness/H3 open

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-73`.
**Status:** rigorous **`21 ≤ α(Q²) ≤ 22`** unchanged (`α(G′)∈[20,21]`);
exact open in `{21,22}`. No 22-set found; no proof of `α≤21` (exhaustive
size-22 orbit enumeration partial: 75 distinct `Aut(Q)`-orbits all lifts
UNSAT, enumeration not exhausted). Theta-tightness open; no finite-only Θ claim.

## 1. Remaining lemma(s)

> **Q★-finite.** Decide `α(Q²)∈{21,22}`. Equivalent: show one of the
> untested `Aut(Q)`-orbits of size-22 row-fibre patterns `m∈{0,1,2}^{49}`,
> `Σm=22`, clique constraints, lifts to a 22-code (hom `H_m→complement(Q)`),
> or prove all remaining orbits have no lift.

> **Q★-asymptotic.** Decide `Θ(Q)=θ(Q)=5.216754752740535`. Positive ⇒
> `Θ(C7)=θ(C7)` (one-way only); negative via H3 or another multiplicative
> upper `<θ(Q)`.

> **H3.** Prove/refute `ρ₂(G⊠H)≤C ρ₂(G)ρ₂(H)`; `C<θ(Q)/4=1.3041887` would
> give `F₂(Q)≤4C≤5<θ(Q)`, refuting equality route for Q (not C7 upper).
> `C=1` false; `C≥5/4` forced; observed sup ratio 1.25.

## 2. Established (Phase 4 rigorous + Phase 5)

| id | statement | evidence |
|---|---|---|
| P4 | `21≤α(Q²)≤22`; upper22 via row-fibre ILP max23 → all size-23 solutions 0/1 → one Aut orbit147 → no hom `Q[S0]→complement(Q)` | Phase4 report; PodV accepted |
| P5-1 | size-22 row-fibre patterns satisfy `m_x∈{0,1,2}`, at least one 1, WLOG `m_0=1` | w1/w3/w4 ILP+transitivity |
| P5-2 | all 23 deletions of representative size-23 support have hom UNSAT | lead `test22_subsets.txt` |
| P5-3 | non-extendable size-22 binary supports exist (lead example), hom UNSAT; removals of size-23 supports are NOT exhaustive | lead/w4/w5 |
| P5-4 | w3 exhaustive orbit enum partial: 67 orbits (61 binary,6 with m=2), all lifts UNSAT, max nodes27,953 no limit hit, `completed=false` | w3 `m22_enumerate.json` |
| P5-5 | w1 independent: 44 orbits, union75 distinct with w3 (intersection36), all lifts UNSAT; audited all67 w3 orbits UNSAT | w1 `compare_orbits.json`, `audit_w3_orbits.json` |
| P5-6 | w4 audit: formulation sound/complete conditional on completion; expanded-domain lift CSP implemented; 36 reps retested UNSAT | w4 `w3_enum_audit.json` |
| P5-7 | w5: 12 removal orbits +22 extra random binary orbits +11 `m_x≥2` patterns no lift (heuristic; not certificates) | w5 outputs |
| P5-8 | theta: no multiplicative upper `<θ(Q)`; θ=θ′=Delsarte LP; fractional Haemers `√21≤Θ(Q)≤H_f≤6.125`; no d/s<5.21675; `θ(G′)` unsolved `[20,27.21453]` | w2 README |
| P5-9 | H3 conditional open: `C<1.3041887 ⇒ Θ(Q)≤F₂(Q)≤4C≤5<θ(Q)`; C=1 false, C≥5/4 forced, ratio1.25 | Pod S Phase4; w2/w5 |

## 3. Blockers / next steps

1. **Finish exhaustive size-22 orbit enumeration** (resumable w3
   `scripts/enumerate_m22.py`; 67/unknown done, remaining unclassified;
   w1 independent 44). All remaining lifts UNSAT ⇒ `α≤21` ⇒ exact21; any SAT
   ⇒ verified22-set (lift 1078-word C7⁶ code rate 1078^{1/6}). Faster C++
   lift tests (w1 ~0.15–0.4s/orbit) and parallel orbit enumeration needed;
   orbit count unknown; 75 distinct tested so far all UNSAT.
2. **Theta-tightness:** prove/refute H3; fractional Haemers d/s<5.21675;
   `θ(G′)` 27-block SDP; theta-rate family.
3. **Uniform Fourier-defect gap** analytic obligation.
4. **Caveat:** finite `α(Q²)≤22<27.2145=θ(Q²)` is not asymptotic; α not
   submultiplicative.

**Bottom line.** Phase 5 completed substantial partial exhaustive coverage
(75 distinct orbits, all UNSAT) but did not settle `α(Q²)∈{21,22}`; no
22-set; theta-tightness open; no finite-only Θ claim.
