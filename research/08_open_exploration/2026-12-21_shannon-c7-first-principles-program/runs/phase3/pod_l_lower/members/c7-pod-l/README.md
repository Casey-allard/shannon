# c7-pod-l — Phase 3 lead member: exact alpha(Q²), bounds, retraction

**Role:** lead `c7-pod-l` (same 6 roster: lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-64` (`solve-p3-l`).
**Phase-3 dir:** `runs/phase3/pod_l_lower/`.

## Objective

Determine `α(Q²)` exactly (Phase-2 interval `[20,27]`; `Q=Q_{⟨(1,2,3)⟩}`,
`θ(Q)=θ(C7)³/7=5.216754752740535`, `θ(Q²)=θ(Q)²=27.214530150240957`),
seek a theta-rate code family or a multiplicative upper bound below `θ(Q)`,
or a structural obstruction to tightness.

## Lead results / checks

1. **Certified interval: `21 ≤ α(Q²) ≤ 23`** (updates Phase 2 `[20,27]`).
   - **Lower 21:** w1's verified 21-point independent set
     (`members/c7-l-w1/outputs/q2_ils_cpp.json`, re-verified by lead, w4 and
     Pod V: 210 pairs, 0 conflicts). It lifts to a verified **1029-word code
     in `C7^6`**, rate `1029^{1/6}=3.177380524`; `α(Q³)≥84`
     (rate `84^{1/3}=4.379519`); all-n `Θ(Q)≥√21=4.582575695`.
   - **Upper 24 (w3, audited by lead/w4/Pod V):** row-fibre lemma: for every
     clique `C` of `Q`, row fibres `S_x={y:(x,y)∈S}` are pairwise disjoint
     (if `x~x'` and common `y`, `(x,y)~(x',y)`), and their union is
     independent in `Q`, so `Σ_{x∈C}|S_x|≤α(Q)=4`. Averaging the 294 affine
     automorphic images of an 8-clique (49 distinct cliques, coverage48)
     gives `|S|≤294·4/48=24.5 ⇒ ≤24`.
   - **Upper 23 (Pod V `c7-v-w5` row-fibre integer relaxation; reproduced by
     lead):** for all **1379 maximal cliques** of `Q` (49 size8 + 1330 size7),
     any code gives integers `m_x=|S_x|∈[0,4]` with `Σ_{x∈C}m_x≤4`. The LP
     maximum is `24.5`; the integer maximum is **23** (HiGHS optimal; lead
     independent Bron–Kerbosch + MILP reproduction, `m` is 0/1 with 23 ones).
2. **Invalid lead artifact retracted.** `scripts/exact_alpha_q2_milp.py`
   included only 98 row/column fibre inequalities (no pairwise `Q²` conflict
   edges); the reported "24-set" has 76 exact conflicts and objective 24 is
   only the fibre relaxation. Pod V `c7-v-w1` flagged it; files
   `outputs/exact_alpha_q2_milp.{json,txt}` are overwritten with
   `RETRACTED` notices and `outputs/exact_alpha_q2_milp.RETRACTED.txt`.
   Not cited anywhere as an exact value.
3. **Scratch LP/MILP checks (not used for certified bounds):**
   structural MILP with all 444,588 free conflict edges + 5,159 row/col/
   product clique inequalities has LP optimum **24.0** (total incl. fixed0);
   MILP did not finish; 2D fibre LP did not finish. Parity-strengthened
   Delsarte inner-distribution integer feasibility: `M=26` feasible,
   `M=27` time limit (not decisive; not used).
4. **No strict multiplicative upper bound below `θ(Q)` and no theta-rate
   family found** (w2 fractional Haemers survey: `Θ(Q)≤H_f≤H≤6.125`; no
   `n/d<5.21675` presentation; `θ,θ′`, Delsarte LP equal `θ(Q)`).

## Files

`scripts/structural_milp_q2.py` (LP bound24 record; MILP stopped),
`scripts/fibre2_lp_q2.py` (stopped), `scripts/delsarte_integer_Q2*b.py`
(scratch integrality tests), `scripts/qh_basic.py`/`qh2_fast.py` (Phase-2
copies not needed), `outputs/` incl. `structural_milp_q2.txt` (LP=24),
`exact_alpha_q2_milp.RETRACTED.txt`, `bonus_lp_status.txt`,
`delsarte_integer_Q2*.txt`.

## Status

Phase 3 complete: rigorous `21 ≤ α(Q²) ≤ 23`; exact `α(Q²)` open in
`{21,22,23}`. Conditional retained: `Θ(Q)=θ(Q)` ⇒ `Θ(C7)=θ(C7)` (given the
coset weighted lift); contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; converse not
established; no finite-only Θ claim.
