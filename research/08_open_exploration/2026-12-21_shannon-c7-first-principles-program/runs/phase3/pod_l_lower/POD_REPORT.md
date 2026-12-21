# Pod L — PHASE 3 POD REPORT

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-64` (`solve-p3-l`).
**Phase-3 dir:** `runs/phase3/pod_l_lower/`.
**Full report:** `PHASE3_RESULTS.md`; blockers: `BLOCKER.md`; ledger:
`LEDGER.md`; roster: `ROSTER.json`; machine report: `POD_REPORT.json`.

---

## Executive verdict

`Θ(C7)` remains open; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Phase 3 improved the finite bracket for the 49-vertex quotient square to
**`21 ≤ α(Q²) ≤ 23`** (was `[20,27]`): exact `α(Q²) ∈ {21,22,23}` open.
No theta-rate code family and **no multiplicative upper bound below
`θ(Q)=5.216754752740535`** were found; `Θ(Q)=θ(Q)` remains open.

## Key results

1. **New verified lower bound `α(Q²)≥21`** (w1; lead/w4/Pod V verified):
   21-point independent set in `Q²` (210 pairs, 0 conflicts), non-product;
   lifts to a verified **1029-word code in `C7^6`**, rate
   `1029^{1/6}=3.177380524`; `α(Q³)≥84` (rate `4.379519`); all-n
   `Θ(Q)≥√21=4.582575695` (improves `√20=4.472136`).
2. **Upper bound `α(Q²)≤24`** (w3): row-fibre lemma — for every clique `C`
   of `Q`, `Σ_{x∈C}|S_x|≤α(Q)=4`; averaging the 294 affine images of an
   8-clique (49 distinct cliques, coverage48, weight1/48) gives
   `|S|≤24.5 ⇒ ≤24`. Audited by lead/w4/Pod V.
3. **Improved upper bound `α(Q²)≤23`** (Pod V `c7-v-w5`, reproduced by
   lead): integer row-fibre relaxation over all **1379 maximal cliques**
   (`49` size8 + `1330` size7): integers `m_x∈[0,4]`,
   `Σ_{x∈C}m_x≤4`; LP max24.5, **integer max23**. Hence
   **`21≤α(Q²)≤23`** — strict finite gap below `θ(Q²)=27.21453015`.
4. **Reduced graph `G′=Q²[N̄(0)]`:** 1672 vertices, 444,588 edges,
   complement 952,368, degrees 215..648, spectrum −117.33588..543.40682,
   inertia (557,1115,0); stabilizer order72, 45 vertex orbits, 42,816
   ordered-pair orbits; irreps 12×1d+15×2d; `ω(G′)=64`, fractional
   clique-cover lower bound 26.125>26; `θ(G′)` symmetry-reduced SDP
   (27 PSD blocks, 42,816 vars) set up but **not solved**. `α(G′)∈[20,22]`.
5. **No strict multiplicative upper bound below `θ(Q)`:** θ, θ′, Delsarte
   LP equal `θ(Q)`; fractional Haemers bounds
   `√21 ≤ Θ(Q) ≤ H_f(Q) ≤ H(Q) ≤ χ_f(complement Q)=49/8=6.125`; no
   `(s,d)` representation with `d/s<5.21675475` found.
6. **All-n families:** linear lines 0 in Q, 112/400 in Q² (rate
   `7^{1/4}=1.6266`); `C7²→Q` homomorphisms give pullback only
   (`Θ(Q)≤Θ(C7)²`); pure product `√21` best; no theta-rate construction.
   Thresholds: `B³/7≈4.9438` to beat certified C7 checkpoint, `θ(Q)` for
   equality.
7. **Retraction / audit:** lead `exact_alpha_q2_milp.{json,txt}` was invalid
   (only 98 fibre inequalities, no `Q²` conflict edges; reported 24-set has
   76 conflicts; objective24 is fibre relaxation only). Pod V `c7-v-w1`
   flagged; files overwritten `RETRACTED`; not cited. Scratch LPs: structural
   MILP with all 444,588 free conflict edges + clique cuts has LP optimum
   24.0 (MILP timeout); parity Delsarte inner-distribution M=26 feasible,
   M=27 timeout (necessary only; not used). w4 final `[21,24]` superseded by
   Pod V `≤23`; w5 README updated to `[21,23]`.
8. **Conditional (only ⇒ established):** `Θ(Q)=θ(Q)` ⇒ `Θ(C7)=θ(C7)` via
   `Θ(C7)≥(7Θ(Q))^{1/3}`; contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; converse
   not established.

## Status

Phase 3 complete. **Open:** exact `α(Q²)∈{21,22,23}`; `Θ(Q)=θ(Q)`;
fractional Haemers `<θ(Q)` / new multiplicative functional; `θ(G′)` SDP;
theta-rate construction; uniform Fourier-defect gap. `task-64` delivered;
no finite-only Θ claim. All runs CPU-only (`CUDA_VISIBLE_DEVICES=""`,
pinned python), no installs/git/protected writes; only
`runs/phase3/pod_l_lower/` written.
