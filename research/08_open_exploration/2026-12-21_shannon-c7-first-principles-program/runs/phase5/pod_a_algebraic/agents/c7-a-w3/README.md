# c7-a-w3 Phase 5 — small-p asymptotics and dual/variational inequalities for G_p(C7)

**Worker:** `c7-a-w3` (Pod A, algebraic); parent `c7-pod-a`; tree-6be26c8968d658d3; task-75.
**Write scope:** `runs/phase5/pod_a_algebraic/agents/c7-a-w3/`.
**Scope:** `G_p(C7)` for `0<p<0.6162986961` only (block-identity gives `G_p≥7^p`;
lead pinching DP gives `≥θ` for `p≥0.123818`).

**Verdict (one paragraph).** No proof closes `p<0.123818`, and `G_p(C7)≥H_f=3.5`
remains open. We prove/record: `limsup_{p→0+}G_p(C7) ≤ 7/2` (clique witness
`N_7`: `(7/2)2^p→7/2`); `liminf_{p→0+}G_p(C7) ≥ 7/2` is equivalent to the open
small-p `G_p≥H_f` statement and is not proved (counterexample absent; fixed-`M`
limits are `rank(M)/d≥H_f`). The concave-tangent variational formula
`x^p=min_{t>0}[p t^{p-1}x+(1-p)t^p]` gives **upper** bounds on `Σσ_i^p` for
fixed tangent points (and similarly for `q=p/2` on `σ²`), not lower bounds; no
new closure follows. Monotonicity of `G_p(C7)` is not proved; single-matrix
profiles are nonmonotone (explicit valid d=2 representation decreasing from
p=.02 to p=.5), and simple power-mean/log-convex interpolation does not close the
window. We add a new numerically supported conjecture: for every d-representation
`M` of C7, the product of the top `⌈7d/2⌉` singular values is `≥1`; if proved it
implies `G_p(C7)≥7/2` for **all** `p>0` (via AM-GM), hence `G_p(C7)>θ` for all p,
`G_p≥H_f`, and `lim_{p→0}G_p=7/2`.

---

## 0. Known state used

`G_p(G)=inf_{d≥1,M d-rep} ||M||_p^p/d`, `||M||_p^p=Σσ_i(M)^p`;
C7: `n=7`, `α=3`, `H_f(C7)=7/2`, `θ(C7)=3.3176672073940954`,
`Θ(C7)≥3.2588407547461085`; upper witness `N_7` (d=2, σ=2 mult7) gives
`G_p(C7)≤(7/2)·2^p` for all p>0.
Block-identity Schatten lemma (Phase 4): `Σσ_i(M)^p ≥ d n^p` for every
`d`-representation ⇒ `G_p(C7)≥7^p`; `7^p≥θ` for `p≥p_θ=log_7θ=0.6162986961`.
Lead Phase-5 pinching DP: `G_p(C7)≥θ` for `p≥0.123818359375`.
Remaining open window `p<0.123818359375`; `G_p≥H_f=7/2` open for all p.

---

## 1. (a) The p→0 limit of G_p(C7)

### 1.1 Proved upper limit

For the d=2 clique witness `N_7` (`N_7²=2N_7`, σ=2 with multiplicity 7, 0 with
multiplicity 7), `||N_7||_p^p/d = (7/2)·2^p`. Therefore
`G_p(C7)≤(7/2)2^p` for all p>0 and
\[
\limsup_{p\to0^+}G_p(C7)\le \frac72=H_f(C7).
\]
Also for every fixed d-representation `M`,
`lim_{p→0+}Σσ_i(M)^p = rank(M) ≥ H_f(C7)·d = (7/2)d`; the only issue is
uniformity in `d` (d-representations with rank/d→7/2 and singular values
concentrating could in principle lower the limit).

### 1.2 What is proved for liminf

`liminf_{p→0+}G_p(C7) ≥ max(7^p→1, 3, Θ_lo=3.2588407547461085, DP limit)`.
The pinching DP as `p→0` approaches only ~3 (lead DP values 3.002 at p=.001,
3.010 at .005). Thus no proof of `liminf≥7/2` is obtained:
**proving `liminf_{p→0}G_p≥7/2` is exactly the open `G_p≥H_f` problem in the
small-p limit** (the reverse inequality `limsup≤7/2` is proved above).
No counterexample/sequence with limit `<7/2` found.

### 1.3 Variational dual and its direction

For `0<p<1`, `x↦x^p` is concave and
\[
x^p=\min_{t>0}\bigl[p\,t^{p-1}x+(1-p)t^p\bigr]
\]
(derivative in t vanishes at t=x; value x^p). Summing over singular values:
\[
\sum_i σ_i^p=\min_{t_i>0}\sum_i\bigl[p\,t_i^{p-1}σ_i+(1-p)t_i^p\bigr].
\]
For **any fixed** `t_i>0`, the bracket is an **upper bound** on `Σσ_i^p`;
therefore inserting trace/rank/Frobenius constraints into the bracket yields
**upper bounds on G_p**, not lower bounds. To get a lower bound one must show
the bracket is `≥L` for *all* `t_i`, which requires per-singular-value structure.
With `y=σ²`, `q=p/2`: `(σ²)^q=min_t[(p/2)t^{p/2-1}σ²+(1-p/2)t^{p/2}]`, the same
tangent (upper) direction. Numerical check of the identity is in
`outputs/phase5_smallp.json` (`variational_dual_check`). No new closure results
from this dual alone; it explains why trace/rank/Frobenius constraints could
only yield upper bounds.

### 1.4 New conjecture closing the limit (numerical evidence only)

**Conjecture (top-singular-product).** For every d-representation `M` of C7,
\[
\prod_{i=1}^{\lceil 7d/2\rceil}\sigma_i(M)\ \ge\ 1 .
\]
*Implication if proved:* by AM-GM on the top `k=⌈7d/2⌉` singular values,
`Σ_i σ_i^p ≥ k` for every `p>0`, hence `Σσ_i^p/d ≥ k/d → 7/2` as d→∞;
therefore `G_p(C7)≥7/2` for all p>0, `G_p(C7)>θ` for all p (the G_p lead cannot
beat θ), `G_p≥H_f`, and `lim_{p→0}G_p=7/2`.
*Numerical evidence* (`scripts/phase5_product_topk.py` →
`outputs/phase5_product_topk.json`):
- d=1 (k=4): 60 random 7×7 fitting matrices per scale; min product top-4
  `1.0238` (scale .01), `1.280` (.1), `3.863` (.5); L-BFGS-B minimization over
  all 28 real edge parameters min log-product = `2.6e-14` at the identity
  (product `1.000000`). No product <1.
- d=2 (k=7): 60 random fittings per scale: min product `1.0827` (.01),
  2.515 (.1), 97.33 (.5); separate 3-start optimization over 112 real
  parameters gave min product `1.00000000000005` at identity (other local
  minima 1.0012, 1.0047).
- d=3 (k=11): 60 random fittings per scale: min product `1.207` (.01), 7.104
  (.1), 10033 (.5).
The minimum appears attained only at the identity (product=1). This is a
conjecture, not a proof; no completed determinant/exterior-power argument yet.
Note: the product of *all* nonzero singular values can be <1 (Phase-2 edge-block
example `t=1.1`: σ=(2.1,2.1,0.1,0.1,1×10), product 0.0441), so a proof must
genuinely use the top `⌈7d/2⌉` cutoff.

---

## 2. (b) Lower bounds for p<0.1238: attempts and obstructions

* Known rigorous: `G_p(C7)≥max(7^p, 3, Θ_lo=3.2588407547461085, DP_pinching(p))`;
  DP reaches θ at `p=0.123818` (lead). For `p<0.1238` the best certified
  uniform bound in this window is `max(7^p,3.25884)`.
* **Abstract singular-value profiles** satisfying trace=7d, rank≥3.5d,
  Fan `σ_1..σ_{3d}≥1`, Frobenius≥7d, block-identity `Σσ^p≥d 7^p` still allow
  values `<3.5` for small p (Phase 2 d=2 `(9,1,1,1,1,1,ε)` and d=10 profile;
  `(1/d)Σσ^p≈3` limit); hence these constraints alone cannot close p<0.1238.
* The concave-tangent dual + trace/rank/Frobenius gives upper bounds, not lower
  (Section 1.3).
* The monotone/Fan/interpolation inequalities give only `3` or `7^p`.
* The new top-product conjecture (Section 1.4) would close everything for all p
  if proved; no proof obtained. Sharp missing lemma: prove
  `∏_{i=1}^{⌈7d/2⌉}σ_i(M)≥1` for all d-representations of C7 (or directly
  `Σσ_i^p ≥ (7/2)d` for p∈(0,0.1238)).

---

## 3. (c) Monotonicity / log-convexity / interpolation

* For a fixed matrix `M`, `S_M(p)=Σσ_i(M)^p=Σe^{p lnσ_i}` is **log-convex** in p
  (log-sum-exp of linear functions). It is generally **not monotone nor log-concave**;
  the valid d=2 representation with one cyclic edge block `tI_2`, t=1.1 has
  singular values `(2.1,2.1,0.1,0.1,1×10)` and `S_M(p)/2`: 6.97 (p=.02), 6.765
  (p=.5) — decreasing. (Source: `outputs/phase5_smallp.json`.)
* `G_p(C7)=inf_M S_M(p)/d`; infimum of log-convex functions need not be
  log-convex/monotone, and no proof of monotonicity of `G_p(C7)` in p was found.
* Power-mean/ℓ_p interpolation: `||σ||_p` is decreasing in p. For `p<q`,
  `Σσ^p ≥ (Σσ^q)^{p/q}`, but after dividing by d the lower bound from
  `G_q≥L` is `L^p d^{p/q-1}` which vanishes as `d→∞` for p<q. So interpolation
  from the DP point `p*=0.123818` (where `G_{p*}≥θ`) gives no uniform lower
  bound for smaller p.
* If `log G_p` were convex (log-convex) with `G_0=3.5` and `G_{p*}=θ`, the chord
  lies **below**?/ log-convex lies below the chord between endpoint logs, so it
  would give `G_p ≤ exp(chord) ∈(θ,3.5)` — an upper bound >θ, not a lower
  bound ≥θ; thus it would **not** close the window. Concavity/log-concavity
  would be needed and is not known/false for fixed M. No closure by
  monotonicity/interpolation.

---

## 4. Status / missing lemmas

| statement | status |
|---|---|
| `limsup_{p→0}G_p(C7)≤7/2` | proved (clique witness N7) |
| `liminf_{p→0}G_p(C7)≥7/2` | open = small-p G_p≥H_f |
| `G_p(C7)≥H_f` for all p>0 | open (no proof, no counterexample) |
| `G_p(C7)≥θ` for p≥0.123818 | proved (lead DP; block-identity for ≥0.6163) |
| `p<0.123818` closure | open; no new bound beyond max(7^p,Θ_lo) |
| concave-tangent dual yields lower bounds | false direction (yields upper bounds) |
| monotonicity / log-convexity of G_p(C7) | not proved; fixed-M profiles nonmonotone; interpolation insufficient |
| top-singular-product `∏_{1}^{⌈7d/2⌉}σ_i≥1` | new conjecture; numerical evidence d=1,2,3; proves all-p G_p≥7/2 if true |

**Missing lemma:** prove `∏_{i=1}^{⌈7d/2⌉}σ_i(M)≥1` for every d-representation of
C7 (equivalently `||∧^{⌈7d/2⌉}M||≥1`), which by AM-GM gives
`Σσ_i^p≥⌈7d/2⌉` for all p>0 and closes the entire G_p question (G_p≥7/2>θ);
otherwise find a representation with product<1 (would refute the conjecture and
could allow G_p<θ at small p).

---

## 5. Reproduce / artifacts

```
cd scripts
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase5_smallp.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase5_product_topk.py
```

Artifacts: `outputs/phase5_smallp.json`, `outputs/phase5_smallp.run.log`,
`outputs/phase5_product_topk.json`, `outputs/phase5_product_topk.run.log`.
No finite-level or conjecture value is claimed as a Θ(C7) bound.
