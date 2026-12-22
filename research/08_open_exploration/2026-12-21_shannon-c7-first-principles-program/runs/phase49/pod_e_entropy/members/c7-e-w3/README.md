# c7-e-w3 — Phase 49: KKT/support-shape finite-state closure criteria, per-type `R_phi` contributions, cycle weights

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-215`) |
| Phase-49 target | theory KKT/support shapes finite-state closure criteria; relation to per-type Rphi contributions/cycle weights; closure yes/no implications; missing transitions; no overclaim |
| Status | `partial` — **theory only**. Phase35 names four normalized conditional support shapes: singleton, adjacent pair (distance1 on C7), gap-2 pair (distance2), triple (size3); exact triple/coordinate geometry requires w1/w2/w4 extraction. Formal closure criteria defined: support closure over reachable states, probability-pattern/collision closure, KKT boundary compatibility, per-type contribution formula `Rphi=Σ_t W_t−target`, closed transition matrix/cycle weights. **No minimizer extraction or closure yes/no decision in this theory member** (w1/w2/w4 extract supports/probabilities/transitions for n6,n9,n12,n15,n18,n21). A single reachable transition to a support outside the four shapes refutes support closure; missing shapes must be added to the state set, not assumed absent; closure failure is an obstruction to finite-state DP/type accounting, not a counterexample to Rphi positivity. KKT local optimality is compatible with closure failure. **Correction to Phase48 w3:** the reported uniform-q `R2=Rphi=14.725263806` assumed iid uniform coordinate conditionals; wrong. For q uniform, p is uniform on G but the row kernel is still `W_d/Z_full` with strong-product coordinate dependence, so sequential conditionals are not uniform7; Phase48 synthesis correct values are `R2=6.332395, Rphi=6.659396` (target2.787927536). The δ0/crystal convention and coset row law remain valid. No new values/negative/Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Definitions and the four shapes (`scripts/01_closure_theory.py` → `outputs/01_closure_theory.json`)

Phase35 synthesis: every conditional support at the n9 baseline is one of four normalized shapes — `S` singleton (size1), `A` adjacent pair (size2, cyclic distance1), `G` gap-2 pair (size2, distance2 on C7), `T` triple (size3) — with collision `C` constant within each of 20 `(level,type)` groups for that crystal. Exact normalization/geometry of `T` and all observed probability patterns must be extracted by w1/w2/w4; theory does not assume more.

A **prefix state** is `(i, prefix x, conditional law of next symbol Y_i|prefix)`. Its support shape/type and probability pattern/collision determine its contribution. A **transition** extends a prefix/symbol with positive conditional probability to the next conditional law/state (possibly aggregated over x).

---

## 2. Closure criteria

1. **Reachable states only.** Closure is tested over positive-probability states of the chosen crystal `p` and ordered coordinate chain. A transition from an unreachable formal state does not refute closure of that minimizer; one reachable transition to an outside support **does** refute support closure.
2. **Support closure.** Let `N(state)=supp(law(Y_i|prefix))`. Support-closed iff every reachable `N(state)⊆{S,A,G,T}`. A 4-symbol support, distance3+ pair, or new triple geometry is an explicit missing shape/transition counterexample; add it and iterate to a fixed point.
3. **Probability/collision closure.** Even if supports stay in four shapes, conditional probabilities may depend continuously on prefix `x`/level. For finite-state DP/type aggregation one needs finitely many probability patterns or collision values `C(state)` and transition weights determined by them. If `C_i` varies within a shape group, grouping by support shape alone is insufficient; refine by level and `C`/prob pattern (Phase35's 20 `(level,type)` groups did this for n9 baseline; constancy is empirical, not automatic). Collision `C` determines `phi(C)` and `R2/Rphi`; probability pattern determines transitions.
4. **KKT compatibility.** KKT for `Rphi(p)` on a fixed support stratum constrains derivatives w.r.t. positive masses; boundary symbols have `q(y)=0` active inequalities. KKT does **not** forbid a new support shape on another stratum/edge. Proving the four-shape restriction would require KKT reduced-cost inequalities showing omitted states/symbols cannot lower objective, plus coverage of all minimizers; no such proof known. Local KKT optimality is compatible with closure failure.

---

## 3. Per-type contributions and cycle weights

For reachable states with prefix probability `weight(s)` (including x/prefix averaging), group by refined type `t`:
```
Rphi(p) = Σ_s weight(s) φ(C(s)) − target = Σ_t W_t − target,
W_t = Σ_{s:type(s)=t} weight(s) φ(C(s)),
```
and at level `i`, `W_{i,t}=E[1_{type=t}φ(C_i)]`; `R2` is analogous with `−ln C`, and `Rphi−R2=Σ_s weight(s)[φ(C(s))+ln C(s)]≥0`.

If the transitions form a **closed** finite type/state Markov chain with row-stochastic matrix `T` and per-state reward `r_t` (weighted average `φ(C)`), then type weights evolve `w_{i}=w_0T^i` (or state vector `π_i=π_0T^i`) and total contribution `Σ_{i=1}^n w_{i-1}·r`. Long-`n`/cycle behavior is governed by stationary distribution `π=πT` and cycle mean rewards; high-visit/high-`φ` types dominate, while extreme-collision types (`C=1` gives `φ=0`, `C=1/7` gives `φ=ln7`) have distinct contribution. Only under closure can finite type/cycle sums exactly account for `Rphi`.

---

## 4. Closure yes/no implications; missing transitions

- **Closure yes (support + probability + KKT consistency):** finite-state DP/type aggregation is exact for that family; one can compute per-type contributions/cycle weights and attempt an inductive/cycle-average bound (`φ(C)≥` invariant average) to prove positivity or track target. Closure alone does **not** prove global all-n optimality or `Rphi>0`; target and all states must be bounded; product/crystal cycles give additive finite-n values only.
- **Closure no:** there is a reachable state/transition with support outside `{S,A,G,T}` or probability pattern not determined by the four types. Then (i) any per-type accounting restricted to four shapes misses that contribution; (ii) the finite-state proof fails at that edge; add the missing shape/pattern and iterate; (iii) a missing transition may be low-weight/numerically harmless or may carry positive `phi` penalty raising Rphi—its sign/magnitude must be computed, not assumed; (iv) closure failure does not refute `Rphi>0` or any crystal value, only the four-shape ansatz; (v) it does not contradict KKT/local optimality.
- Phase35 prior evidence: n9 baseline and six tested product/order crystals (n9/n12/n15/n18) showed only the same four support shapes; that is finite-n empirical evidence, not a proof of closure under all prefix transitions for all minimizers/all-n. w1/w2/w4 Phase49 must produce actual transition tables/counterexamples; theory does not pre-judge.

---

## 5. Correction to Phase48 uniform-q number

Phase48 w3 computed `R2=Rphi=14.725263806` for q=uniform by assuming `C_i=1/7` iid at every coordinate. That is wrong: q=uniform makes `p` uniform on all `F7^9`, but the row kernel is `K_x(x+d)=W_d/Z_full` with strong-product coordinate dependence (not independent uniform digits), so sequential conditional collisions are not all `1/7`. Phase48 synthesis corrected values: **`R2=6.332395`, `Rphi=6.659396`** (target `2.787927536`). The Phase48 δ0=crystal convention, face proof, coset row law and KKT/bounds remain valid; only the uniform-q R2/Rphi estimate was wrong. Recorded here to prevent reuse of `14.725263806`.

---

## 6. Artifacts

Under `runs/phase49/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_closure_theory.py` → `outputs/01_closure_theory.json`, `outputs/01_run.log` | formal definitions, closure criteria, per-type/cycle formulas, yes/no implications, KKT compatibility, extraction status, Phase48 uniform-q correction |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase35 synthesis (four shapes), phase48 synthesis, phase49 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 7. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Four candidate shapes S/A/G/T from Phase35; exact T geometry/normalization must come from w1/w2/w4 | prior definition | §1 |
| Closure criteria: reachable support closure, probability/collision closure, KKT compatibility; one reachable outside support refutes closure; KKT does not imply closure | theory | §2 |
| Per-type formula `Rphi=Σ_tW_t−target`; closed transition matrix/cycle stationary weights; only under closure exact finite aggregation | derivation | §3 |
| Closure yes gives DP/type/cycle accounting but not global positivity proof; closure no means missing shape/pattern, undercounts, no contradiction to Rphi>0; missing transition sign/magnitude unknown | theory | §4 |
| Actual extraction/transition graphs and closure yes/no for n6–n21 minimizers | **OPEN**, w1/w2/w4 | §4; blocker |
| Phase48 uniform-q 14.725263806 wrong; correct 6.332395/6.659396 (strong-product dependence); δ0/coset law unaffected | correction | §5 |
| Any Θ(C7) corridor movement | none | — |
