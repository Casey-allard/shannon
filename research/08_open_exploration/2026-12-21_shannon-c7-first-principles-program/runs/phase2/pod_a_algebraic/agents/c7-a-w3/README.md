# c7-a-w3 Phase 2 — G_p(C7) dual/trace lower bounds

**Worker:** `c7-a-w3` (Pod A, algebraic); parent `c7-pod-a`; tree-6be26c8968d658d3; task-62.
**Write scope:** `runs/phase2/pod_a_algebraic/agents/c7-a-w3/`.
**Focus:** `G_p(C7)` lower bounds only (no Theta_box).

**Verdict (one paragraph).** No standard dual/trace/singular-value inequality yields
`G_p(C7) ≥ θ(C7)=3.3176672073940954` for all `d,p`, and no counterexample to
`G_p(C7) ≥ H_f(C7)=7/2` was found. We record rigorous lower bounds (best uniform:
`max(3, sup_m α(C7^m)^{1/m}) = 3.2588407547461085`; plus PSD-subclass-only
`7·3^{p−1}`) and prove why the standard families stop there by exhibiting explicit
singular-value profiles satisfying all of them with values `< θ` (and, for the
tensor hierarchy through `m=4`, a profile with value `< θ`). A `d=2` analytic proof
was not completed; numerical optimization (general non-Hermitian 2×2 blocks) at
`p∈{0.02,0.1,0.3,0.5,0.8}` converges exactly to the clique-witness profile
`G_p ≤ (7/2)2^p`, and we show two elementary proof routes fail: `σ_7` can drop to
`0.617<1`, and the product of nonzero singular values can be `<1`. `G_p ≥ H_f`
remains open; `G_p(C7) ∈ [3.2588407547461085, (7/2)2^p]` is all that is certified.

---

## 1. Definition and exact laws (re-verified from Phase 0/1)

For a graph `G` on `n` vertices and `p>0`:
```
M is a d-representation of G  iff M ∈ C^{nd×nd},  M_vv = I_d,  M_uv = 0_d for ordered non-edges u≠v.
G_p(G) = inf_{d≥1} inf_{M d-rep} ||M||_p^p / d,     ||M||_p^p = Σ_i σ_i(M)^p.
```
For C7: `n=7`, `α=3`, `H_f(C7)=7/2` (all fields), `α(C7^m)=3,10,33,108` for `m=1..4`,
certified `Θ(C7) ≥ 3.2588407547461085`, `θ(C7)=3.3176672073940954`.

| law | statement |
|---|---|
| normalization | `G_p(G) ≥ α(G)` (principal `I_{αd}` block + Schatten-monotonicity/Lidskii) |
| submultiplicativity | `G_p(G⊠H) ≤ G_p(G)G_p(H)` (`M⊗N`, Schatten norm multiplicative) |
| p≥1 collapse | `G_p(G)=n` for all `p≥1` (trace `=nd`, power mean, identity attains) |
| p→0+ | `limsup_{p→0+} G_p ≤ H_f(G)`; for C7 the upper clique witness gives `≤7/2` |
| elementary | `G_p(G)^m ≥ α(G^{⊠m})`, so `G_p(C7) ≥ sup_m α(C7^m)^{1/m} ≥ Θ(C7) ≥ 3.2588407547461085` |
| upper witness | `N_7` (d=2): `N_7^2=2N_7`, `tr=14`, eigenvalues `2` (mult 7), `0` (mult 7); `G_p(C7) ≤ (7/2)·2^p` |

---

## 2. (a) Valid lower bounds on `||M||_p^p/d` and why none reaches θ

For any `d`-representation `M` of `C7`, let `σ_1≥…≥σ_{7d}` be its singular values,
`r=rank(M)`.

| # | inequality | consequence | proven? |
|---|---|---|---|
| I1 | `tr M = 7d`; nuclear `Σσ_i ≥ 7d` | `0<p<1`: concavity `Σσ_i^p ≥ (Σσ_i)^p ≥ (7d)^p` ⇒ fixed-`d` bound `7^p d^{p−1}` (→0 as d→∞); `p≥1`: `Σσ_i^p ≥ (7d)^p/(7d)^{p−1}=7d` ⇒ `G_p≥7`, attained ⇒ `G_p=7` | proved |
| I2 | fractional Haemers `r ≥ H_f(C7)d = 3.5d` | rank constraint only; for `p<1` concavity allows concentration, so no uniform lower bound | proved (prior H_f) |
| I3 | independent set size 3: `M_{II}=I_{3d}`; singular-value interlacing ⇒ `σ_i(M) ≥ 1` for `i=1..3d` (`product top 3d ≥1`; Fan) | `Σσ_i^p ≥ 3d` ⇒ `G_p(C7) ≥ 3`; no θ | proved |
| I4 | Frobenius: `Σσ_i^2 = ||M||_F^2 ≥ 7d` (diagonal entries `1`) | `p<2`: `Σσ_i^p ≥ (Σσ_i^2)^{p/2}` ⇒ fixed-`d` `7^{p/2}d^{p/2−1}` (→0 for p<2) | proved |
| I5 | tensor-power hierarchy: `M^{⊗m}` is a `d^m`-representation of `C7^m`; with `I_m` independent of size `α_m`, its top `α_m d^m` singular values are `≥1`; singular values of `M^{⊗m}` are m-fold products | combining with laws gives `G_p(C7) ≥ sup_m α(C7^m)^{1/m}`: certified values `3, 10^{1/2}=3.1623, 33^{1/3}=3.2075, 108^{1/4}=3.2237, 3.2588407547461085` (last from certified Θ lower bound) | proved (hierarchy); tensor-interlacing version verified structurally |
| I6 | PSD/Hermitian subclass only: `λ_i≥0`, `Σλ_i=7d`; block PSD ⇒ `||M_uv||≤1` for all blocks, block Gershgorin ⇒ `λ_i≤3`; concavity on `[0,3]` ⇒ extreme point minimum `Σλ_i^p ≥ (7d/3)3^p` | PSD-subclass bound `≈ 7·3^{p−1}` (exact `≥(7−2/d)3^{p−1}`); **NOT** a lower bound for general `G_p` (PSD is a subclass) | proved for PSD subclass |
| I7 | power-mean/interpolation/Fan/rank/H_f/determinant/submajorization | no further uniform bound; interpolation `ℓ_p` norms only gives upper bounds in the needed direction (`||x||_p ≤ r^{1/p−1/q}||x||_q`), and `x^p` concavity allows concentrated spectra | proved to be insufficient (below) |

### 2.1 Thresholds / numerical table (`outputs/gp_lower_bounds_screen.json`)

Run `scripts/gp_lower_bounds_screen.py`.

* `7^p` (d=1 trace) exceeds θ only for `p ≥ log_7 θ = 0.6163`; for `d→∞` it vanishes for every `p<1`.
* The `d=1` Frobenius bound `7^{p/2}` never reaches θ on `0<p<1`.
* The PSD-subclass bound `7·3^{p−1}` reaches θ only for `p ≥ 1 + ln(θ/7)/ln 3 = 0.3204`, and does not constrain general `G_p`.
* `α`-hierarchy gives only `3.25884 < θ`; `θ`, not `H_f`, is the target.

### 2.2 Explicit profiles showing the standard constraints are insufficient

These are singular-value vectors satisfying I1–I4 (and, for the last, the I5
tuple-count constraints for `m=1..4`), with objective `(1/d)Σσ_i^p < θ`:

* **d=2**: `σ=(9,1,1,1,1,1,ε,0,…,0)` (ε=1e−6): sum=14, top6 product=9≥1,
  Frobenius²=86≥14, rank 7. `(1/2)Σσ^p = (9^p+5)/2`, which is `< θ` for
  `p ≤ 0.22` (e.g. `p=0.02`: 3.022; `p=0.1`: 3.09). This matches the lead's
  spectral-relaxation diagnostic (trace/Fan/rank alone admit sub-θ values).
* **d=10**: `σ=(41, 1×29, ε×5, 0×35)`: sum=70, top30 values ≥1 (product=41),
  rank 35=3.5d, Frobenius²=1686≥70. `(1/10)Σσ^p`: 3.008 (p=.02), 3.020 (p=.05),
  3.045 (p=.1), 3.11 (p=.2), 3.205 (p=.3), 3.54 (p=.5) — `<θ` for `p≤~0.36`.
* **d=20, tensor hierarchy m≤4**: `k=ceil(108^{1/4}·20)=65` values `≥1`, one of them
  `B=76`, 5 tiny (rank 70), rest 0. Tuple counts for `m=1..4`: `65^m ≥ α_m 20^m`
  (`α_m=3,10,33,108`). Values: 3.427 (p=.02), 3.317 (p=.1), 3.325 (p=.2) — `<θ`
  for `p` around `.05–.15` (minimum 3.3167 at p=.1). Thus even I1–I5 through `α_4`
  cannot prove θ. Taking `k≈Θ d` with all certified `α_m` limits to the Θ lower
  bound, not θ. A separate `d=2` constraint-only relaxation profile based on
  `σ_1..σ_6≥1`, rank7, sum14 is `(9^p+5)/2` as above.

**Conclusion (a):** every standard dual/trace/eigenvalue inequality considered is
valid, but none gives `≥θ` for all d,p; the best uniform rigorous lower bound
remains `3.2588407547461085` (plus `G_p≥3` from Fan/interlacing and `G_p=7` for
`p≥1`).

---

## 3. (b) d=2: numerical evidence and failed proof routes

`scripts/d2_probe.py` (L-BFGS-B on 112 real parameters: 14 complex 2×2 edge blocks,
`M_{i,i}=I_2`, `M_{i,i+1}=F_i`, `M_{i+1,i}=R_i`, all non-edges zero),
`outputs/d2_probe.json` + `d2_probe_analysis.json` (threshold `τ=1e−10` because
numerical zero singular values ~1e−16 would otherwise contribute to `σ^p` for
small p):

| p | thresholded best `Σσ^p/2` | clique value `(7/2)2^p` | diff |
|---:|---:|---:|---:|
| 0.02 | 3.548858179265 | 3.548858179265 | 0.0 |
| 0.1 | 3.751207118877 | 3.751207118877 | 0.0 |
| 0.3 | 4.309005446707 | 4.309005446707 | 0.0 |
| 0.5 | 4.949747468306 | 4.949747468306 | 0.0 |
| 0.8 | 6.093853943073 | 6.093853943073 | 0.0 |

At every tested p the optimizer returns the clique-witness singular values
`(2,2,2,2,2,2,2,0,…,0)`. **This is numerical evidence only**, not a proof.

Failed elementary routes documented:

1. **Individual singular-value lower bound fails.** Minimizing `σ_7(M)` over
   general d=2 representations gives `σ_7 = 0.61696 < 1` (singular values
   `[2.767,2.747,2.145,2.094,2.079,2.052,0.617,0.617,0.616,0.615,0.605,0.579,0.546,0.523]`).
   So `σ_i≥1` is proved only for `i≤6`, not `i≤7`.
2. **Determinant/product of nonzero singular values ≥1 is false.** The valid d=2
   representation with one cyclic edge block `tI_2` (`t=1.1`) both ways has
   singular values `(2.1,2.1,0.1,0.1,1×10)`, product of nonzero values
   `2.1²·0.1²=0.0441<1` (yet its `Σσ^p/2` is large, e.g. 6.77 at p=.5).
3. **Trace+rank/interlacing relaxation alone is insufficient** (`(9^p+5)/2<θ` for
   p≤0.22, Section 2.2).

We did not obtain a characteristic-polynomial/determinant, block-Gershgorin or dual
SDP proof of `d=2: min Σσ_i^p/2 ≥ θ` (or `≥7/2`). **Status: open.** Missing lemma:
a d=2-specific inequality exploiting the cyclic 2×2 block structure (e.g. a valid
constraint on the joint singular-value distribution beyond I1–I4).

---

## 4. (c) Tensor-power/duality relation to H_f

Attempts and outcomes:
* `G_p` is submultiplicative and `G_p→H_f` along the clique witnesses; but the
  direction `G_p(C7) ≥ H_f(C7)` is **not proved and not refuted**.
* `G_p(C7) ≥ Θ(C7) ≥ 3.2588407547461085` is rigorous (iterated normalization);
  short of `H_f=3.5` and `θ=3.3177`.
* Rank `r≥3.5d` + trace/Frobenius/Fan do not imply `Σσ_i^p ≥ 3.5d` because
  spectra can be concentrated below the scale 1 (`σ_7=0.617`; the abstract profile
  `(9,1,1,1,1,1,ε)` even gives values down to `(9^p+5)/2<θ`).
* A tempting inequality `Σσ_i^p ≥ r^{1−p}(Σσ_i)^p` is **false for p<1**
  (the valid direction of power-mean/ℓ_p interpolation is the opposite:
  `‖σ‖_p ≤ r^{1/p−1}‖σ‖_1`). Using the valid direction only gives `≤` and cannot
  lower-bound.
* No tensor-power/duality argument closing `G_p≥H_f` was found; it remains an
  open lemma. A disproof would be an explicit d-representation with
  `Σσ_i^p < (7/2)d` for some p; none was found by the d=2/4, block-circulant,
  Monte-Carlo and similarity-orbit searches of Phase 1 or by the d=2 probe here.

---

## 5. (d) Rigorous statements / counterexamples / status summary

| statement | status |
|---|---|
| `G_p(C7)=7` for all `p≥1` | proved (prior, re-derived) |
| `G_p(C7) ≥ max(3, 10^{1/2}, 33^{1/3}, 108^{1/4}, Θ_lo, 7^p d^{p−1}, 7^{p/2}d^{p/2−1})` | proved |
| `G_p(C7) ≤ (7/2)2^p` (clique witness `N_7`, d=2) | proved (exact certificate) |
| `7^p d^{p−1}` / `7^{p/2}d^{p/2−1}` diverge from θ as d→∞ (vanish for p<1) | proved |
| abstract constraints I1–I4 admit singular-value profiles with value `<θ` | proved by explicit profiles (d=2,d=10) |
| hierarchy I1–I5 through `α_4` admits a profile with value `<θ` | explicit d=20 profile (3.3167 at p=.1) |
| PSD subclass: `Σλ^p/d ≥ (7−2/d)3^{p−1}` | proved; exceeds θ for p≥0.3204; not general G_p |
| `σ_i≥1` for `i≤3d`; `σ_7<1` achievable at d=2 | proved / numerical counterexample |
| product of nonzero singular values `≥1` | refuted by `tI_2` edge-block representation |
| d=2 min `Σσ^p/2 = (7/2)2^p` | numerical evidence only (all tested p) |
| `G_p(C7) ≥ H_f(C7)=7/2` for all p | **open** |
| `G_p(C7) ≥ θ(C7)` for all p | **open**; would follow from `G_p≥H_f` |

**Missing lemmas.** (A) A structural (block-cycle) singular-value inequality for
d-representations proving `G_p(C7) ≥ θ` or `≥7/2`; equivalently a proof that the
infimum is attained by the clique witness. (B) Or an explicit `d`-representation
with `Σσ_i^p/d < θ` (disproves the G_p lead), ideally `<7/2` (disproves `G_p≥H_f`).

---

## 6. Reproduce / artifacts

```
cd scripts
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gp_lower_bounds_screen.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d2_probe_analysis.py
# optional heavy numerical probe (≈5 min): d2_probe.py
```

Artifacts: `outputs/gp_lower_bounds_screen.json` (+ `.run.log`),
`outputs/d2_probe.json` (+ `.run.log`), `outputs/d2_probe_analysis.json`
(+ `.run.log`). No finite-level value is claimed as a Θ(C7) bound.
