# p1b-w2 — Order/product feasibility in Vrana's asymptotic spectrum and the graph-side "flat vs contracting" audit

**Agent:** `p1b-w2` · **Pod:** `pod1_transplant` · **Subteam:** `algebraic_geometry`
**Status:** computer-assisted (exact arithmetic) for graph invariants, explicit maps, and the rational feasible point; **killed** for the deformation family that passed the stale v1 gate but fails shared gate v5 and current v6; the flat-vs-contracting transplant is **not established** (analogy only).

## 1. Exact computations (all reproduced by `script.py` → `output.json`)

### 1.1 Order relations (`G <= H` iff there is a graph homomorphism `Ḡ → H̄`)

* `C7 → C5` map `(0,1,2,3,4,5,6) ↦ (0,1,2,3,4,3,4)` preserves all 7 edges of `C7`
  (images `01,12,23,34,43,34,40`), all edges of `C5`; hence the co-homomorphism
  `Cbar7 <= C5` and `φ(Cbar7) <= φ(C5)`.
* `C5 <= C7`: explicit homomorphism `\bar C5 = C5 → \bar C7 = Cbar7`,
  `(0,1,2,3,4) ↦ (0,6,2,3,4)`, verified on all 5 edges.
* 25 order relations among `{Cbar7, C5, C7, C9, Pet, C5sq, C7sq, C7xCbar7}` were found
  by exact backtracking off-line and are re-verified at runtime from explicit maps
  (`order_relations_verified` in `output.json`). They include the chain
  `Cbar7 <= C5 <= C7 <= {C9, Pet} <= C5sq <= C7sq` and
  `C7 <= C7sq`, `C7 <= C7xCbar7`, `C5sq <= C7sq`, etc.
* Exact invariants (branch-and-bound, witnesses included in `output.json`):
  `α(C5)=2, α(C7)=3, α(Cbar7)=2, α(C5²)=5, α(C7²)=10, α(C7×Cbar7)=7, α(C9)=4, α(Pet)=4`;
  `ω(C5)=2, ω(C7)=2, ω(Cbar7)=3, ω(C5²)=4, ω(C7²)=4, ω(C7×Cbar7)=6, ω(C9)=2, ω(Pet)=2`.
* `θ(C7) = 3.317667207394096…` is the unique root in `(7/3, ∞)` of
  `p(x)=x³+7x²−49x+49` (`p'(x)=3(x−7/3)(x+7)>0` there); exact rational certificate
  `p(329/100) = −830011/1000000 < 0 < 1112/15625 = p(83/25)`, so
  `3.29 < θ(C7) < 3.32` is exact, and `θ(Cbar7)=7/θ(C7)=2.109916264174742…`.

### 1.2 The order/product constraint polytope does **not** exclude `φ(C7) < θ(C7)`

Variables `(C5,C7,Cbar7,C7×Cbar7,C5²,C7²,C9,Pet)`. Encoded constraints: exact `α/Θ` lower bounds
(`φ(C5)²≥5`, `φ(C7)²≥10`, `φ(C7)⁵≥367`, `φ(C7×Cbar7)≥7`, `φ(C5²)≥5`, `φ(C7²)≥10`,
`φ(C7²)²≥108`, `φ(C9)≥4`, `φ(Pet)≥4`, etc. as listed), fractional-clique-cover upper bounds
`φ(C5)≤5/2, φ(C7)≤7/2, φ(Cbar7)≤7/3, φ(C7×Cbar7)≤49/6, φ(C5²)≤25/4, φ(C7²)≤49/4,
φ(C9)≤9/2, φ(Pet)≤5`, all 25 co-homomorphism inequalities, strong-product
submultiplicativity, and complement duality `φ(C7)φ(Cbar7)≥7`. **48 exact rational
inequalities; all hold** for the strict-interior point

| graph | C5 | C7 | Cbar7 | C7×Cbar7 | C5² | C7² | C9 | Pet |
|---|---|---|---|---|---|---|---|---|
| exact value | 9/4 | 329/100 | 11/5 | 36/5 | 101/20 | 107/10 | 22/5 | 43/10 |

This lies strictly inside the gate wedge: `φ(C7)=3.29 < θ(C7)≈3.317667`,
`φ(Cbar7)=2.2 > θ(Cbar7)≈2.109916`, `φ(C5)=2.25 > √5≈2.236068`,
`φ(C7)φ(Cbar7)=7.238>7`; the exp90 squeeze gives
`φ(Cbar7) ∈ [7/3.29, min(2.25,2.5)] = [2.127659…, 2.25]`.

Even the **stronger equality-multiplicativity** system
`φ(G⊠H)=φ(G)φ(H)` has the rational feasible point
`(C5,C7,Cbar7,C7×Cbar7,C5²,C7²)=(9/4, 329/100, 11/5, 3619/500, 81/16, 108241/10000)`
(with `C9=22/5, Pet=43/10`), all 48 constraints holding. In fact with `a=9/4, c=11/5`
fixed, every rational `b` in `[163/50, 331/100]` (with `d=bc, e=a², f=b²`) is feasible:
the vertical slice `{b : φ(C7)<θ(C7)}` of the polytope has positive length.
**Conclusion: no pure order-theoretic / product contradiction exists; any proof of
`φ(C7)≥θ(C7)` must use genuinely new information (e.g. non-order, non-multiplicative
positivity/geometry or a specific spectral-point classification).**

### 1.3 Exact 7th-vertex curvature asymmetry (exp90 signature, recomputed)

* `θ`: jumps `+0.145206677` bits on `C7` and `+0.077185744` bits on `Cbar7` (sum
  `log₂(7/6)=0.222392421`).
* `barχ_f` and `H_f`: `+0.222392421` bits on both (`C7: log₂(3.5/3)`, `Cbar7: log₂((7/3)/2)`).
* At `φ(C7)=3.29`: `C7` jump `+0.133125083 < 0.145206677`; `Cbar7=2.2` jump
  `+0.137503524 > 0.077185744` (and `≥ 0.089267338`, the complement-duality lower bound
  at `φ(C7)=3.29`). So the rational witness has the required curvature signature.
* At `φ(C7)=3.25884`: `C7` jump `+0.119396…`; `Cbar7` lower jump
  `log₂((7/3.25884)/2)=+0.102996…`, capped at `log₂(√5/2)=+0.160964…` if `φ(C5)=√5`.

### 1.4 Known spectral points and vertex-transitive log-convex hull

`θ` values: `C5=√5=2.2360679775`, `C7=3.3176672074`, `Cbar7=2.1099162642`,
`C5²=5`, `C7²=11.0069156990`, `C7×Cbar7=7`, `C9=4.3600895814`, `Pet=4`.
`barχ_f = H_f` on the gate graphs: `C5=5/2, C7=7/2, Cbar7=7/3, C5²=25/4,
C7²=49/4, C7×Cbar7=49/6, C9=9/2, Pet=5`.
Componentwise `θ ≤ barχ_f` on every graph in the bank. By Vrana probabilistic
refinement / Thm 34-T2.1 and B23.2b (vertex-transitive collapse), any log-convex
interpolation between known points is the straight segment
`θ(G)^{1-t} barχ_f(G)^t`, which satisfies `φ_t(C7) ≥ θ(C7)` and
`φ_t(Cbar7) ≥ θ(Cbar7)` for all `t∈[0,1]`; the hull cannot enter
`W_strict = {ln φ(C7) < ln θ(C7), ln φ(C7)+ln φ(Cbar7) ≥ ln 7, φ(Cbar7) ≤ 7/3}`
(or its `φ(C5)≤5/2` cap). Explicit points at `t=0,.25,.5,.75,1` are in `output.json`.
Note `barχ_f(C7)=3.5>θ7` and `barχ_f(Cbar7)=7/3>θbar7`, so both endpoints move
upward; no interpolation of known points beats `θ`.

## 2. Deformation family `φ_t(G)=θ(G)^{1-t} χ_f(G)^t` (χ_f = fractional chromatic number) — passed stale v1 gate, **fails v5 and current v6, killed**

At `t=1/100` (evaluator in `candidate_chif_mix_t001/`):

| key | value | gate check |
|---|---|---|
| Kbar_2,3,4 | 2, 3, 4 | validity ok |
| C5 | 2.2385641905 | `≥√5=2.2360679775` (+0.002496) |
| C7 | 3.3060107376 | `<θ7=3.3176672074` (−0.011656) |
| Cbar7 | 2.1206219293 | `>θbar7=2.1099162642` (+0.010706) |
| C5² | 5.0 | `≤φ(C5)²=5.0111696351` |
| C7² | 10.9181974658 | `≤φ(C7)²=10.9297069972` |
| C7×Cbar7 | 7.0 | `≤φ(C7)φ(Cbar7)=7.0107988687`; product `≥7` |
| P3 | 2.0 | `≥α(P3)=2`; θ=χ_f=2 |
| C4 | 2.0 | `≥α(C4)=2`; θ=χ_f=2 |
| P6 | 2.9878606738 | **`< α(P6)=3` FAILS**; θ(P6)=3 but χ_f(P6)=2 (bipartite with an edge) |
| C9 | 4.3313400715 | `≥α(C9)=4` |
| Pet | 3.9812439664 | **`< α(Pet)=4` FAILS**; θ(Pet)=4, χ_f(Pet)=5/2 |

Gate history: the candidate passed the **stale v1 nine-graph gate** (`output.json` of
the original run had `passed: true`). Shared gate **v5** (`GATE_VERSION 2026-12-20-v5`, 14 required keys with P3,C4,P6,C9,Pet
alpha anchors and strict Gate-3 margin `1e-9`) returned **`passed: false`**; the lead
re-ran the same manifest under current **v6** (`GATE_VERSION 2026-12-20-v6`, which adds
co-homomorphism monotonicity `Cbar7<=C5<=C7` and relative Gate-3 margins; the candidate
passes those: 2.12062<=2.23856<=3.30601) with the same verdict **`passed: false`** and the same
`failed_checks = ["gate0.known_lower_bound.P6", "gate0.known_lower_bound.Pet"]`
(see `candidate_chif_mix_t001/gate_result.json`). Note: on P6, θ=α=3 but fractional
chromatic number χ_f(P6)=2 (every bipartite graph with an edge has χ_f=2); the value 3
is α=θ=barχ_f, not χ_f. Since this family is defined with χ_f, φ_t(P6)=3^0.99·2^0.01
=2.9878606738<3. P3: χ_f(P3)=2 (not |V|/α=1.5), θ=α=2; C4: χ_f=2. **It is killed
both by the v5/v6 gate and as a Vrana spectral point:**
1. **Multiplicativity fails** on `C5²,C7²,C7×Cbar7` for every `t>0`: defects
   `φ(C5)²−φ(C5²)=+0.01117`, `φ(C7)²−φ(C7²)=+0.01151`,
   `φ(C7)φ(Cbar7)−φ(C7×Cbar7)=+0.01080` at `t=1/100` (strict submultiplicativity).
   `χ_f` itself is not multiplicative: `χ_f(C7×Cbar7)=7 < (7/3)(7/2)=49/6`.
2. **Co-homomorphism monotonicity fails** for `t>t*=0.1471847298…`:
   `φ_t(Cbar7) ≤ φ_t(C5)` holds iff `t ≤ t* = ln(√5/θbar7)/[ln(3.5/2.5)+ln(√5/θbar7)]`.
   At `t=1` (χ_f itself), `φ(Cbar7)=3.5 > 2.5=φ(C5)`.
3. At `t=1/100`, **`φ(Pet)=3.9812439664 < 4 = α(Pet)`** and
   **`φ(P6)=2.9878606738 < 3 = α(P6)`**, violating the universal spectral-point lower
   bound `φ ≥ Θ ≥ α`. (`χ_f(Pet)=5/2<4`, `χ_f(P6)=2<3`.)
4. Endpoint `t=1` (χ_f) even **passed the stale nine-graph gate** yet lies far below
   `Θ(C7)`: `φ(C7)=7/3=2.3333 < √10=3.1623 < 367^{1/5}=3.25884`. The v1 gate only
   checked `φ(C5)≥√5` and the listed submultiplicativity/window inequalities; it did
   not check `φ(C7)≥Θ(C7)` or `α(Pet)`; v5 now adds the Pet/P6/P3/C4/C9 alpha anchors
   and catches both Pet and P6. **Gate-passing is necessary, not sufficient.**

So the only functional found that ever passed the stale gate is a spurious asymmetric
deformation, retained as a failed/killed candidate record; it is **not** a candidate
in the shared pool under v5/v6 (`gate_passed: false`, `is_candidate: false`).

## 3. Flat vs contracting: what is proved vs. analogy

**Primary-source status.** The claimed Nov 2026 VP≠VNP "flat vs contracting
spectral-point dichotomy" is **not verified** here. The lead reports that the actual
primary hinge in `VP/VNP Paper.tex` is a **strict-shortening dichotomy** (no strict
shortening ⇒ direct expander/hub lower bound; strict shortening exists ⇒ stretch
theorem), not a spectral-point dichotomy. Any graph-side "analogue" below is therefore
an analogy to the repo's paraphrase (`seminar1/algebra_complexity_pos1.md` §1), not a
transplant of a verified theorem.

* **Graph "flat" object:** the Lovász `θ` point / Hilbert-space PSD spectral points
  (Bucket 3), plus Euclidean mean-width type bounds. `θ(C7)` is the optimal
  Hilbert/PSD vertex-transitive value; `θ` is complement-tight on all VT graphs, and
  all known points are `≥θ` componentwise.
* **Graph "contracting" object:** any genuinely new `φ∈Δ(𝒢)` with
  `φ(C7)<θ(C7)`; complement duality/squeeze forces
  `7/φ(C7) ≤ φ(Cbar7) ≤ φ(C5) ≤ 5/2` and the exp90 curvature asymmetry
  (smaller C7 jump, larger Cbar7 jump). The explicit rational point shows the
  order/product axioms alone leave this region nonempty; Vrana log-convexity gives
  convexity of the log-spectrum image and vertex-transitive collapse kills all
  interpolations of known points; Thm 34-T2.1(3) obstructs two-sided smooth
  deformations through `θ` (a beating point must be a one-sided kink).
* **What is *not* proved / what fails to transplant:** There is no graph analogue of
  the tensor-text wire-shortening/network-compression identity, no graph "ports" or
  mean-width/CAT(0) spectral space, and convex duality only gives the tautological
  alternative: either some `φ∈Δ(𝒢)` lies in `W_strict`, or the vertical line
  `x=ln θ(C7)` supports `log K(C7,Cbar7)` (⇔ `Θ(C7)=θ(C7)`). Hence a theorem
  "either a non-flat spectral point beats θ(C7), or `<algebraic compression identity on C7>` holds"
  is **not established**; the strict-shortening dichotomy does not transplant verbatim,
  and the graph-side facts are consistent with but do not support it. The exp90
  curvature/asymmetry signature is necessary but not sufficient (the killed χ_f-mixture
  satisfies it for small `t`).

## 4. Closed-bucket check

Closest buckets: **3** (Hilbert/PSD/Lovász), **4** (Banach/operator extensions),
**7** (entropic/chain-rule), **16** (fractional Haemers), **24** (non-self-dual/scalar
functors). This work is a negative/structural audit, not a new upper-bound engine.
The only functional that passed the stale v1 gate mixes `θ` (Bucket 3) with fractional
chromatic number (Buckets 1/7); it is killed by shared gate v5/v6 (P6 and Pet alpha
anchors), by Vrana multiplicativity/monotonicity, and by `α(Pet)>φ(Pet)`,
`α(P6)>φ(P6)`; it breaks no closed-bucket obstruction in the direction of a valid bound.

## 5. Files

* `script.py` — self-contained pure-Python exact script (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`), prints one JSON object, <1 s.
* `output.json` — exact captured stdout.
* `submission.json` — machine-readable claim/status/falsifier/closed-bucket check.
* `candidate_chif_mix_t001/` — `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`
  (shared verifier v5, re-run under v6: `passed: false`, failed checks `gate0.known_lower_bound.P6`,
  `gate0.known_lower_bound.Pet`; retained as a failed/killed spurious candidate).
