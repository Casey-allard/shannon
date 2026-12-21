# Pod L — PHASE 4 BLOCKER: exact α(Q²)∈{21,22} and theta-tightness of Q

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-66`.
**Status:** rigorous **`21 ≤ α(Q²) ≤ 22`** (was `[21,23]`; exact open in
`{21,22}`; `α(G′)∈[20,21]`). No theta-rate family and no multiplicative upper
bound below `θ(Q)=5.216754752740535`; `Θ(Q)=θ(Q)` open. No finite-only Θ claim.

## 1. Remaining lemma(s)

> **Q★-finite.** Decide `α(Q²)∈{21,22}` (`Q=Q_{⟨(1,2,3)⟩}`,
> `θ(Q²)=θ(Q)²=27.214530150240957`). Equivalently `α(G′)∈{20,21}` for
> `G′=Q²[N̄(0)]` (1672 vertices, 444,588 edges). Only need a verified 22-set
> or a proof `α(Q²)≤21`.

> **Q★-asymptotic.** Decide `Θ(Q)=θ(Q)=5.216754752740535`. Positive ⇒
> `Θ(C7)=θ(C7)` via `Θ(C7)≥(7Θ(Q))^{1/3}` (one-way only; converse not
> established). Negative ⇒ refutes this equality target.

> **Q★-upper.** Find a multiplicative upper bound `<θ(Q)`: fractional
> Haemers representation with `d/s<5.21675475`, or another functional.
> Current `√21=4.582575695 ≤ Θ(Q) ≤ H_f(Q) ≤ 6.125` and `≤θ(Q)`.

## 2. New Phase-4 results (rigorous)

| id | statement | evidence |
|---|---|---|
| P4-1 | Row-fibre relaxation over all 1379 maximal cliques (49 size8+1330 size7): integer max 23 (LP 24.5) | Pod V `qh_fibre_ilp`; lead/w3/w4/w5 reproduction |
| P4-2 | Every size-23 relaxation solution is 0/1: `m_0≥2` gives max22 (transitivity); w3 binary `2z_x≤m_x` optimum0 | lead MILP; w3 `supports_and_hom.json` |
| P4-3 | All 0/1 size-23 supports = one `Aut(Q)`-orbit of size147 (stabilizer2; 69 contain0); no-good cuts for all147 + binary sum23 + clique constraints → HiGHS infeasible | lead `verify_support_orbit.json`; w3; w1 |
| P4-4 | No support lifts to a 23-code: a 0/1 lift is a graph homomorphism `Q[S0]→complement(Q)` (edges to allowed 22 nonedge differences; `H=Q[S0]`: 23 vertices,128 edges,degrees `(12^8,11^10,10^5)`,204 triangles,101 K4s). Exhaustive AC+MRV backtracking infeasible: lead C++/Python1128 nodes, w3 23 nodes, w1 24 nodes | lead `csp_hom_result.txt`; w3; w1 `csp_fast_rep.txt` |
| P4-5 | **`21≤α(Q²)≤22`**; exact open in {21,22}; `α(G′)∈[20,21]` | this report |
| P4-6 | finite defect `δ₂≥1−22/27.21453015=0.1916083108`, `φ₂≥0.00421115351` (finite only) | w3 README |
| P4-7 | `G′` order-72 isotypic bases exact: 27 irreps (12×1d+15×2d), 1672 orthonormal columns, `max|BᴴB−I|=6.36e−14`, `Σd·m=1672`, `Σm²=42816`; 6759 edge orbits; matrix-free theta barrier stalled at y≈1915; no `θ(G′)` value; bounds `20≤α(G′)≤θ(G′)≤27.21453` | w2 README/outputs |
| P4-8 | no multiplicative upper `<θ(Q)`: θ,θ′,Delsarte LP=θ(Q); fractional Haemers `√21≤Θ(Q)≤H_f≤H≤6.125`, no `d/s<5.21675` | w2/w5 |
| P4-9 | no 22-set found: w5 26 supports min-conflicts/forward checking no hom; w1/w5 ILS no22; support MILP timed out; exact remains {21,22} | w1/w5 outputs |
| P4-10 | one-way conditional `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)`; contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; converse not established | Phase3/4 |
| P4-11 | Phase-3 retraction retained: lead `exact_alpha_q2_milp` invalid (fibre relaxation only, 24-set 76 conflicts) — not cited; Pod V note w1 `qh_rowlp.json` `lp_bound=23` was MILP value (true LP24.5, ILP23), corrected | `exact_alpha_q2_milp.RETRACTED.txt`; w1 |

## 3. Blockers / next

1. **Exact `α(Q²)`:** a 22-code cannot have row support size23 (excluded);
   enumerate/classify size-22 row-fibre solutions (0/1 or with 2s/3s/4s) and
   test lifts; or exact max-clique/MILP/B&B on `G′` (1672 vertices).
2. **Theta-tightness:** `θ(G′)` 27-block SDP unsolved (42,816 variables);
   fractional Haemers no presentation; no new multiplicative functional.
3. **Finite gap only:** `α(Q²)≤22<27.21453015=θ(Q²)` does not prove
   `Θ(Q)<θ(Q)` or `Θ(C7)<θ(C7)` (α not submultiplicative).
4. **Uniform Fourier-defect gap** remains analytic obligation.

**Bottom line.** New rigorous upper `α(Q²)≤22` via complete finite proof
chain; lower21 verified; exact `{21,22}` open; theta-tightness open; no
finite-only Θ claim.
