# Pod L — PHASE 3 BLOCKER: exact α(Q²) in {21,22,23} and theta-tightness of Q

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-64` (`solve-p3-l`).
**Status:** rigorous **`21 ≤ α(Q²) ≤ 23`** (updated from Phase-2 `[20,27]`);
exact `α(Q²)` open in `{21,22,23}`; `Θ(Q)=θ(Q)` open. No strict
multiplicative upper bound below `θ(Q)` and no theta-rate family found.
No finite-only Θ claim.

---

## 1. Remaining lemma(s)

> **Q★-finite.** Decide whether `α(Q²)` is 21, 22 or 23
> (`Q=Q_{⟨(1,2,3)⟩}`, `θ(Q²)=θ(Q)²=27.214530150240957`).
> Equivalently `α(G′)∈{20,21,22}` for `G′=Q²[N̄(0)]` (1672 vertices).

> **Q★-asymptotic.** Decide whether `Θ(Q)=θ(Q)=5.216754752740535`
> (`Q` 49 vertices, `θ(Q)=θ(C7)³/7`, `α(Q)=4`). Positive ⇒ `Θ(C7)=θ(C7)`
> via `Θ(C7)≥(7Θ(Q))^{1/3}`. Negative ⇒ refutes this equality target only.

> **Q★-upper.** Find a multiplicative upper-bound functional `<θ(Q)`:
> fractional Haemers `(s,d)`-representation with `d/s<5.21675475`, or
> another monotone multiplicative invariant. Current bounds:
> `4.582575695=√21 ≤ Θ(Q) ≤ H_f(Q) ≤ 6.125` and `≤θ(Q)`.

---

## 2. Established in Phase 3 (rigorous)

| id | statement | evidence |
|---|---|---|
| P3-1 | **`α(Q²)≥21`**: verified 21-point independent set (210 pairs, 0 exact conflicts); non-product/non-coset; lift 1029-word `C7^6` code (rate 3.177380524); `α(Q³)≥84`; `Θ(Q)≥√21=4.582575695` | w1 `q2_ils_cpp.json`, `verify_q2_21.txt`; lead/w4/Pod V verified |
| P3-2 | **`α(Q²)≤24`** via row-fibre lemma + 8-clique orbit averaging (49 distinct cliques, coverage48, weight1/48; LP bound24.5) | w3 `fiber_bound_and_20set.json`; lead/w4/Pod V audit |
| P3-3 | **`α(Q²)≤23`** via integer row-fibre relaxation over all 1379 maximal cliques (49 size8 + 1330 size7): `m_x∈[0,4]`, `Σ_{x∈C}m_x≤4`; LP max24.5, integer max23 | Pod V `runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt`; lead independent Bron–Kerbosch + HiGHS reproduction `outputs/structural_milp_q2.txt` |
| P3-4 | Combined **`21≤α(Q²)≤23`**, strictly below `θ(Q²)=27.214530150240957`; exact in `{21,22,23}` | this report |
| P3-5 | `G′`: 1672 vertices, 444,588 edges, complement 952,368, degrees 215..648, spectrum −117.33588..543.40682, inertia (557,1115,0); stabilizer order72, 45 vertex orbits, 42,816 ordered-pair orbits; irreps 12×1d+15×2d; `ω(G′)=64`, fractional clique cover lower bound 26.125>26; `θ(G′)` SDP reduction built but unsolved | w2 `gprime_structure.json`; w3 `gprime_structure.json`; w4 |
| P3-6 | No strict multiplicative upper bound below `θ(Q)`: θ, θ′, Delsarte LP all equal θ(Q); fractional Haemers `Θ(Q)≤H_f≤H≤49/8=6.125`, no `d/s<5.21675` found | w2 README |
| P3-7 | No all-n theta-rate family; best `√21=4.582575695`; thresholds `B³/7≈4.9438` (beat certified C7 checkpoint) and `θ(Q)` (equality) | w1/w5 |
| P3-8 | **Retraction:** lead `exact_alpha_q2_milp` used only 98 fibre inequalities, no conflict edges; reported 24-set has 76 conflicts; not a proof/value; overwritten `RETRACTED` | Pod V `c7-v-w1` flag; lead `exact_alpha_q2_milp.RETRACTED.txt` |
| P3-9 | Scratch (not bounds): structural MILP with all conflict edges + clique cuts LP optimum 24.0, MILP timeout; 2D fibre LP timeout; parity Delsarte integer feasibility M26 feasible/M27 timeout (necessary only) | lead `outputs/structural_milp_q2.txt`, `bonus_lp_status.txt`, `delsarte_integer_Q2b.txt` |

---

## 3. What is missing / blockers

1. **Exact `α(Q²)`:** no 22/23-set found (ILS 721k iters, long runs); exact
   B&B/edge-ILPs timed out; row-fibre integer relaxation gives upper23
   (LP24.5), full-edge structural LP gives 24.0. Need a valid certificate for
   upper ≤22/21 or a verified 22/23-set. Search space: 1672 free vertices,
   444,588 conflict edges.
2. **Theta-tightness:** no all-n code family, no multiplicative upper <θ(Q).
   - `θ(G′)` symmetry-reduced SDP (27 PSD blocks, 42,816 vars) unsolved.
   - fractional Haemers: no representation with `d/s<5.21675` found;
     `H_f≤6.125` is weaker than `θ(Q)`.
   - `ω(G′)=64` blocks clique-cover bounds `<26` for `θ(G′)`.
3. **Finite-gap caveat:** `α(Q²)≤23<27.2145=θ(Q²)` is a strict finite gap
   only; `α` is not submultiplicative and this does not prove
   `Θ(Q)<θ(Q)` or `Θ(C7)<θ(C7)`.
4. **No all-n construction:** best product rate `√21=4.5826`; no algebraic /
   coset / hom family exceeds it; no theta-rate code.
5. **Computational:** SDP/LP values numerical (~1e−12); `θ(G′)` too large
   for direct SDP; exact `α(Q²)` search hard; w2 isotypic basis only 1-d
   parts completed.
6. **Data/audit:** w1 21-set, w3 upper24, Pod V upper23 verified; w5 old
   README updated; w4 final `[21,24]` superseded by Pod V `≤23`; lead
   retracted invalid 24-MILP. No invalid values cited.

---

## 4. Next steps

- Close `α(Q²)∈{21,22,23}`: symmetry-reduced MILP with row-fibre integer
  cuts + all conflict edges; enumerate 0/1 size-23 patterns of the
  row-fibre relaxation and test realizability; exact max-clique B&B with
  stronger coloring / parallelization.
- Prove or refute `Θ(Q)=θ(Q)`: construct theta-rate codes or a
  multiplicative functional `<θ(Q)` (fractional Haemers, new spectral
  point), or a structural obstruction.
- Solve `θ(G′)` via the order-72 block SDP (`27` PSD blocks) if a solver
  for the 42,816-variable SDP is built; or find combinatorial upper `<θ(G′)`.
- Uniform umbrella/Fourier-defect gap remains the analytic obligation.

**Bottom line.** Phase 3 certifies `21≤α(Q²)≤23` (new 21-set, new 1029-word
`C7^6` code, retraction of one invalid lead artifact). Exact `α(Q²)` and
`Θ(Q)=θ(Q)` remain open; no finite-only Θ claim.
