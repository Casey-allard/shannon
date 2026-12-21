# Pod S BLOCKER — the single most important open lemma / falsifier

Pod: `c7-pod-s` / task-46 / tree-6be26c8968d658d3. All references below are
evidence-linked; exact numbers and certificates are in `CALIBRATION.md` and the
worker directories.

---

## A. Program-level audit (most important before any further work on the weighted-C5 route)

**Claim under audit:** "Prove `C(C5,P)<λ(C5,P)` for one full-support `P` (equivalently
`Θ_w(C5,P)<θ_w(C5,P)`); then `Θ(C7)<θ(C7)`." This is stated in
`DIAGNOSIS.md` §2 and is the basis of "Bridge A" in
`research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md:89–93`,
`spectral_synth/README.md:120`, `construct_synth/README.md:81`.

**Audit result (worker c7-s-w1, checked against the Step-19 primary text; lead
re-checked the Step-19 lines; root acknowledged):**

- The Step-19 source (`research/06_socratic_steps/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md`)
  states:
  - line 59: *"Letter inequality [PROVED; red-team confirmed from raw C7^5
    words]: `Θ(C7)^5 ≥ Θ_w(H6)`."* — a **lower** bound on `Θ(C7)^5`;
  - lines 132–135 (Thm D2, pentagon sandwich): *"`Θ_w(P*) ≤ Θ_w(H6) ≤ 322+Θ_w(Q)`"*,
    with `P*=C5[359,19,8,8,348]` obtained from `H6` by merging `N` into `D`.
- Both inequalities place the weighted-pentagon capacity on the **lower-bound
  side** of `Θ(C7)^5`. An upper bound `Θ_w(P*)<θ_w(P*)` (or even
  `Θ_w(H6)<322+Θ_w(Q)`) therefore does **not** upper-bound `Θ(C7)`; it only
  says the letter-route lower bound is sub-optimal. The synthesis lines
  claiming the opposite direction (and dropping the fifth power / reversing
  `≤`) are a non sequitur.
- No other proof of "strict weighted-C5 fixed-type gap ⇒ `Θ(C7)<θ`" was found
  in the archive (`grep` for fixed-type / weighted-pentagon / `C(C_5` together
  with `Θ(C7)`); the only occurrences are the asserted synthesis lines.

**What would repair it (new lemma needed):** a genuine reduction from a
weighted-pentagon upper bound to a `C7` upper bound — e.g. an inequality
`Θ(C7) ≤ Ψ(Θ_w(C5[q]))` with `Ψ(θ_w)<θ(C7)`, or a proved construction taking a
strict fixed-type gap at `C5` to a spectral point / refinement giving
`f(C7)<θ` (Vrana's refinement theorems only apply to already-multiplicative
spectral points, and the actual Shannon-capacity point is not known to be a
spectral point). **Until then, treat `C(C5,P)<λ(C5,P)` as an independent open
weighted-pentagon problem, not as a recorded route to `Θ(C7)<θ`.** The
weighted-pentagon question itself is not refuted; the letter-route literature
statements (lower bounds / construction side) remain valid.

**Falsifier of any purported repair:** an explicit counterexample to the
reduction inequality, or a proof that `Θ(C7)=θ(C7)` while some weighted
pentagon has `Θ_w<θ_w` (i.e. the two statements are logically independent).

---

## B. Missing lemmas for the Pod S candidates

### B.1 Main candidate `F_2` (asymptotic-spectrum closure of level-2 Lasserre `ρ_2`) — single most important *mathematical* blocker

**Exact missing lemma (ML-F2).** Let `ρ_2` be the level-2 Lasserre / degree-4
SOS upper bound on `α` (`w2_graphlimit_corner/submission.md` §3.1). Prove (or
refute) that:

1. **(H2)** `G ≤_c H ⇒ ρ_2(G) ≤ ρ_2(H)` (cohomomorphism monotonicity) for all
   finite graphs (empirically verified on all 201 ordered cohom-comparable pairs
   of graphs ≤5 vertices; no proof);
2. **(H3)** `∃ C≥1` with `ρ_2(G⊠H) ≤ C ρ_2(G) ρ_2(H)` for all finite graphs
   (constant `C` is forced to satisfy `C ≥ ρ_2(C5^2)/ρ_2(C5)^2 ≥ 5/4 = 1.25`
   using exact `α(C5^2)=5` and `ρ_2(C5)=2`);
3. **asymptotic strict drop:** `liminf_{n→∞} ρ_2(C7^{⊠n})^{1/n} < θ(C7)` with
   enough margin to beat `C^{1/n}`, equivalently there is an explicit
   `n` with `C ρ_2(C7^{⊠n}) < θ(C7)^n`.

By the Closure Theorem (`OBJECT.md` §1.1), (H1)+(H4) are standard, and
(ML-F2) implies `Θ(C7) ≤ F_2(C7) < θ(C7)`; if `F_2` is additive under disjoint
union it is a new spectral point, otherwise Zuiddam duality already gives one
with value `≤F_2(C7)`.

**Quantitative warning (why finite-level data do not suffice):** with
`C≥1.25`, `n=1` gives `F_2(C7) ≤ 3C ≥3.75>θ`; the recorded level-2 `+` value
at `C7^4` (`≥114.630277`, root `3.272087`) gives
`1.25^{1/4}·3.272087 ≈3.4598>θ`; `n=4` would need a root `<3.137656`, `n=8`
`<3.226406`, `n=10` `<3.244455` (w2). Only genuine asymptotic control of the
Lasserre rate can certify the window.

**Falsifiers:** any `n` with `ρ_2(C7^{⊠n}) > θ^n/C` (for the proven constant), or
a proof that the level-2 Fekete rate equals `θ(C7)` (prior record's
constant-degree SOS ceiling makes this the plausible outcome — `F_2(C7)=θ`),
or a pair `G,H` violating (H2)/(H3) for every `C` compatible with C5²
(possible if `ρ_2(C5^2)>25/4` in fact, which would raise the forced `C`).

### B.2 Typed-pin candidate `F_pin` (weighted-C5) — secondary

**Missing lemma (E).** There exists a full-support `P` on `C5` with
`F_{H_f^{F2}}(C5,P) < λ(C5,P)` (candidate `p*`), where
`F_{H_f^{F2}}(C5,P)=lim_n (1/n) log H_f^{F2}(C5^{⊠n}[T^n_{P_n}])` is the
type-adaptive fractional-Haemers refinement; for the reported C23 margin one
needs a gap `≥1.066e-4` nats at `p*` (w1). At the weighted blow-up
`q=(359,19,8,8,348)`, `H_f(C5[q])=371` and the rough G-join value
`log 371 − p*·log q ≈0.151 > λ(p*)=0.1417522586`, so the natural finite
gadget does not give the required drop. Additionally, tensor subadditivity for
the pointwise-min `F_pin` is unproved. Even if (E) is proved, **by W32.3 any
functional with `f≤θ` pointwise has `f(C7)=θ(C7)`**, and the Bridge-A audit
(§A) blocks the implication to `Θ(C7)<θ`; so `F_pin` is not the `C7` engine.

**Falsifier:** proof that `C(C5,P)=λ(C5,P)` for all full-support `P` (or that
the fractional-Haemers refinement is `≥λ` at every type).

### B.3 Conditional even-power box-rank lead (worker w4; belongs to Pod A's PSD sign-rank track)

**Lemma (CB):** `1 + r_+(C7^{⊠2k}) ≤ 11^k` for all `k≥1`. If true,
`Θ(C7) ≤ √11 = 3.3166247903554 < θ(C7)`. Verified only at `k=1` (exact
integer rank-10 Gram certificate, `Φ_Box(C7^2)∈[10,11]`); no all-n engine;
`Φ_Box(C7^2)≥10>9=Φ_Box(C7)^2` is an exact nonmultiplicativity witness.
Falsifier: any `k≥2` with `1+r_+(C7^{2k})>11^k` (first test `C7^4`).

---

## C. The one-line blocker to carry forward

> **Can a new, genuinely non-θ-dominated monotone submultiplicative functional
> be exhibited whose Fekete/tensor-power rate on `C7` is certified `<3.317667...`
> — and, separately, is any valid reduction from a weighted-C5 fixed-type gap
> to `Θ(C7)<θ` actually provable?** The present candidates give either a
> θ-dominated typed bound (`F_pin`, blocked by W32.3 + missing (E)), a
> θ-plausible closure (`F_2`, blocked by (H2)+(H3)+asymptotic drop), or a
> conditional nonmultiplicative PSD-box inequality (`CB`, no all-n proof).
