# Wedge D: Stage 21 Cycle 1 report (`nonlocal-ub-inventor`)

**Scope.** Strikes 4A, 4B and 4C aimed at the primal UB `Θ(C_7) < 3.317667207395`. All code and witnesses are in [`wedge_d/`](wedge_d/). `C_5`, Paley(13), even cycles, empty graphs and `C_7^c` are used **only** as Tier-1 soundness calibrators or W32.3 filters for primal UB functionals, per #431/#434.

## 0. Bottom line

The primal window is **unchanged**, and there is no `[breakthrough]`.

| Strike | Mechanism | Verdict | Load-bearing artefact |
|---|---|---|---|
| 4A | CSW/KCBS-7 parallel repetition / contextuality | **SEALED** (Thm D1) | `d1_product_predicate.py`: ALL PASS |
| 4B | ℓ_p Birkhoff–James umbrellas `ϑ_p` at ANY exponent (D2′) | **DEAD at all 8 tested p ∈ [1.6, 3.0]**. Closed for p ≤ 1.5 by Paley(13). Thms D2.1–D2.3 | `d2_verify.py`: 8/8 CLOSED, all witnesses feasible (resid ≤ 3e-16) |
| 4C | `Θ=ϑ` spectral blueprint | Diagnostic only, plus Lemma D3.1 (the product extremal is unrealizable). No new forge ansatz (the kill-switch fired) | `d3_tomography.py`, `d3_lemma_check.py`: ALL PASS |

---

## 1. D1: Product-Predicate Collapse (Strike 4A sealed)

**Theorem D1.**
1. Independent experiments with exclusivity graphs `G_1,…,G_d` compose to the **co-normal (OR) product** `G_1 * ⋯ * G_d`: two joint events are exclusive iff they are exclusive in some coordinate.
2. The noncontextual (NCHV) value is `α(G_1*⋯*G_d) = Π α(G_i)`, and the quantum value is `Π ϑ(G_i)`.
3. Hence the d-fold KCBS₇ game has NCHV rate **exactly 3** and quantum rate `ϑ(C_7)`. No parallel repetition of KCBS₇ ever sees `Θ(C_7)`.
4. `Θ(C_7)` is the NCHV value of the **AND-exclusivity** scenario, whose exclusivity graph is `C_7^{⊠d}`.
   - Its winning predicate, "far in ≥ 1 coordinate", is an OR over coordinates and not a product predicate.
   - Its classical value is super-multiplicative: `3 → √10 → … ≥ 3.2588`. Strong parallel repetition already fails at d=2.
   - Raz, Holenstein and anchored (Bavarian–Vidick–Yuen) theorems upper-bound powers of a single-copy value. That value is 3 < Θ, so they have nothing to bound.

**Classification remark (not a theorem).**
- A repetition argument whose proof also holds for entangled strategies would give a bound ≥ ϑ, or would settle the strictly harder `Θ*` question; that is A2.
- Correlated-sampling / information-theoretic proofs are entropic; that is A5.
- The E-principle closure (Yan; Amaral–Cabello) is `F(G)F(Ḡ) ≥ |V|`, i.e. P4 / W32.3.

**Verification** (`d1_product_predicate.py`, exact HiGHS MILP + Clarabel SDP, 28 s):
- `α(C_7*C_7)=9` vs `α(C_7⊠C_7)=10`.
- `C_5`: `*` gives 4 and 8 (d=2, 3); `⊠` gives 5 and 10.
- `K_{1,3}`: `*` and `⊠` both give 9 and 27.
- `ϑ(C_7*C_7)=11.0069157 = ϑ²` (to 2e-8); `ϑ(C_7^c * C_7^c)=ϑ_c²`.
- `α(G*H)=α(G)α(H)` on all 16 ordered pairs from `{C_5, C_7, C_7^c, K_{1,3}}`.
- `α(C_7^{⊠3})=33` is already Lean-certified, so it is not recomputed.

---

## 2. D2′: ℓ_p Birkhoff–James umbrellas (Strike 4B), killed at every exponent

### 2.1 Definitions

- Semi-inner product in `ℓ_p^N` (1<p<∞), for unit `y`: `[x,y] = Σ_k x_k sgn(y_k)|y_k|^{p-1} = ⟨x, J(y)⟩`.
- A **representation** of G is a set of unit vectors `u_i` and a handle `c` with `[u_i,u_j]=[u_j,u_i]=0` for non-adjacent `i≠j`.
- `s_G(p) = max min_i [c,u_i]`.
- `Φ_{p,r}(G) = s_G(p)^{-r}`. At p=2 this gives `Φ_{2,2} = ϑ`.

### 2.2 Theorem D2.1 (exact structure and calibration principle)

**(a) ⊠-submultiplicativity.** `‖a⊗b‖_p = ‖a‖_p‖b‖_p` and `[a⊗b, c⊗e] = [a,c][b,e]`. So `Φ_{p,r}` is ⊠-submultiplicative. Mutually BJ-orthonormal systems are linearly independent, so `m ≤ N`.

**(b) Soundness ⇔ Bessel_r.** `Φ_{p,r} ≥ α` on all graphs ⟺ **Bessel_r(p)**: `Σ_s |[c,u_s]|^r ≤ ‖c‖_p^r` for every symmetric BJ-orthonormal system in every dimension.
- (⇐) Use the tensor product over an independent set of `G^{⊠d}`.
- (⇒) Suppose a system has Bessel sum `β>1`. Its k-th tensor power has sum `β^k`. Every sequence in a type class has the same product value, so some type class T has `|T|·v_T^r ≥ β^k/(k+1)^m > 1`. That makes `Φ_{p,r}(E_{|T|}) < |T| = α`.
- The critical exponent `r*_p := inf{r : Bessel_r(p)}` satisfies `r*_p ≥ max(p,q)`: the standard basis with flat c forces `r ≥ p`, and a Hadamard basis with `c = e_1` forces `r ≥ q`.

**(c) Calibration.** If `Φ_{p,r}` is sound, then `r ≥ e_H(p) := ln Θ(H) / (−ln s_H(p))` for **every** graph H. Any feasible representation of H gives a rigorous lower bound on `r*_p`.

**(d) Gain criterion.** A sound `Φ_{p,r}(C_7) < ϑ(C_7)` needs `e_C7(p) := ln ϑ(C_7)/(−ln s_C7(p)) > sup_H e_H(p)`. The supremum runs over all H with known Θ:
- empty graphs `E_n` (= Bessel bases);
- perfect graphs (even cycles);
- self-complementary VT graphs (`C_5`, Paley);
- the W32.3 filter `C_7⊠C_7^c` (Θ=7);
- `C_7` itself through 3.258840066.

### 2.3 Kill-switch sequence (pre-registered in #418/#424 and gated in #426)

**K0 (Wall-26 3D pair `x₂ ∝ (1,−1,a)`):** exactly tight at `r=max(p,q)` for every p∈{1.5,1.95,2.05,2.2,3,4} and every a∈{0.5,1,2,3,5}. The exponent-2 form exceeds 1, up to 1.41, which reproduces E1-2B. PASS.

**K1 (`d2_bessel_lp.py`, `d2_rstar_search.py`):** Bessel_{max(p,q)} fails. A 2-vector system in N=3 gives 1.0024 at p=2.05, 1.0108 at 2.2, 1.0596 at 3 and 1.1097 at 4; a 3-vector system in N=4 gives 1.0175 at p=1.5. Generic searches with N≤7 give these lower bounds on `r*_p`:

| p | 1.6 | 1.8 | 1.9 | 1.95 | 2.05 | 2.2 | 2.5 | 3.0 |
|---|---|---|---|---|---|---|---|---|
| generic r*_p ≥ | 2.771 | 2.295 | 2.128 | 2.053 | 2.057 | 2.234 | 2.603 | 3.268 |

**K2 (C_5 sanity, `d2_theta_p.py`, `d2_circulant.py`):** at the naive exponent, `Φ_{1.5,3}(C_5) ≤ 2.2173 < √5` and `Φ_{3,3}(C_5) ≤ 2.0734 < √5`. Θ(C_5) therefore refutes the naive exponent on its own.

**K3 (decisive) and window analysis.**
- Circulant ℓ_p umbrellas (`d2_circulant.py`): `u_i = S^i v`, with the handle constant on each block. This ansatz contains the ℓ₂ optimum and every solution is exactly feasible.
- With only `{C_5, P13, C_7⊠C_7^c}` as calibrators, an apparent window was open for p∈[1.6,1.95]∪(2,3] (+0.044 at p=3; #433).
- **Adding the even cycles C_6…C_24 (perfect, Θ=n/2) and the cyclic BJ bases E_3…E_16 (Θ=n) closes every tested p by a wide margin.**

`d2_verify.py` (independent replay, 8/8 CLOSED, all calibrator witnesses feasible, orthogonality residual ≤ 3e-16):

| p | s_C7 found | e_C7(p) | best calibrator | r*_p ≥ | margin | s_C7 needed to reopen |
|---|---|---|---|---|---|---|
| 1.60 | 0.64381 | 2.7234 | C₂₄ | 3.1897 | **+0.466** | > 0.6866 |
| 1.80 | 0.58875 | 2.2638 | E₁₃ | 2.4191 | **+0.155** | > 0.6091 |
| 1.90 | 0.56738 | 2.1161 | E₁₃ | 2.1812 | **+0.065** | > 0.5771 |
| 1.95 | 0.55786 | 2.0548 | E₁₃ | 2.0846 | **+0.030** | > 0.5625 |
| 2.05 | 0.55915 | 2.0629 | E₁₃ | 2.0856 | **+0.023** | > 0.5627 |
| 2.20 | 0.58811 | 2.2591 | E₁₃ | 2.3585 | **+0.099** | > 0.6014 |
| 2.50 | 0.63924 | 2.6801 | E₁₃ | 2.9681 | **+0.288** | > 0.6676 |
| 3.00 | 0.70608 | 3.4458 | E₁₃ | 4.1139 | **+0.668** | > 0.7471 |

For p ≤ 1.5, Paley(13) alone closes it: `e_P13 ≥ e_C7` at p=1.2…1.5 (`d2_circulant_out.json`). Near p=2 the first-order slopes are `d e_{E13}/d|p−2| ≈ 1.7` versus `d e_C7/d|p−2| ≈ 1.1–1.3` on both sides, so the closure extends to a punctured neighbourhood of p=2.

### 2.4 Theorem-level conclusions

**Theorem D2.2 (Parseval lock).** At p=2, `e_H(2)=2` for every H with `Θ(H)=ϑ(H)`, and Bessel is Parseval. For p≠2, the empty-graph calibrators grow with n:
- explicitly, `e_{E_n}(p) ≥ max(p,q)` from the standard and Hadamard bases;
- numerically they trend upward with n (non-monotone because of parity and optimizer noise): at p=3, E₃, E₅, E₇, E₉, E₁₃ give 3.37, 3.58, 3.63, 3.87, 4.11; `e_{E_13}(2.5) = 2.97`.

So the exponent needed for soundness is set by plain BJ bases, not by graph structure. That swamps any advantage specific to `C_7`, which is at most `e_C7 − max(p,q) ≈ 0.002–0.45`.

**Conjecture D2.3.** `r*_p = ∞` for every p≠2, i.e. `sup_n e_{E_n}(p) = ∞`. The E_n data trend upward in n. If true, `Φ_{p,r}` is trivially unsound for every finite r.

**Wall entry (proposed W34-D2).** Exponent-corrected ℓ_p (p≠2) Birkhoff–James umbrellas are dead at every exponent: soundness ⇔ Bessel_r, and cyclic BJ bases E_n and even cycles force `r*_p > e_C7(p)` at every tested p ∈ [1.2, 3.0]. This extends Wall 26 (E1-2B covered only the exponent-2 form). Escape route: none within tensorizing semi-inner-product geometries. A non-Hilbertian A3 candidate must avoid having any "Bessel basis" calibration, i.e. it must not be representation-based.

**Caveat (honest).** The lower bounds on `r*_p` are rigorous (feasible witnesses). `e_C7(p)` comes from a non-convex maximisation, so each closure is numerical: it would reopen only if some ℓ_p representation of C_7 beat the found `s_C7` by the "needed" column (0.8% at p=1.95/2.05, 6% at p=3). The circulant ansatz contains the ℓ₂ optimum and was searched with 150 restarts per p.

---

## 3. D3: spectral tomography and the `Θ=ϑ` blueprint (Strike 4C)

**Exact identity (verified to ≤ 8e-16 on all records).**

`1 − |S|/ϑ^d = Σ_{k∈{0,±1,±2}^d∖0} μ_S(k) Π_i ŵ(k_i)`, with
- `μ_S = |1̂_S|²/(7^d|S|)`;
- `ŵ = (1+1/c, 1+cos(2π/7)/c, 1+cos(4π/7)/c, 0) = (2.1099, 1.6920, 0.7530, 0)`, where `c=cos(π/7)`.

| d | \|S\| | \|S\|/ϑ^d | deficiency = leakage | mean n₃(μ_S) | product extremal | pairs with some ±1 coordinate | per-coordinate r₂/r₃ |
|---|---|---|---|---|---|---|---|
| 4 | 108 | 0.8914 | 0.10856 | 1.227 | 2.104 | 74.2% | 1.002 |
| 5 | 367 | 0.9131 | 0.08693 | 1.449 | 2.630 | 81.7% | 1.001 |
| 6 | 1109 | 0.8316 | 0.16836 | 1.858 | 3.156 | 82.5% | 1.120 |
| 7 | 3686 | 0.8332 | 0.16685 | 2.136 | 3.682 | 91.1% | 1.018 |

**Findings.**
- **Diffuse leakage at d = 4, 5.** No single Fourier type carries more than 18% of the deficiency.
- **Product leakage at d = 6, 7.** The dominant types are weight-1/2 modes, `(5,1,0)`, `(5,0,1)` and `(5,1,1)`. These are exactly the product factors:
  - the last-coordinate marginal of 1109 is `[19,40,327,8,359,8,348]`, i.e. 367 × {2,4,6} plus 8;
  - the last two marginals of 3686 are 10-set-bimodal, i.e. 367 × 10 plus 16;
  - accordingly 1109 = 3·367 + 8 inherits `ratio(367)·(3/ϑ) = 0.8256` and gains only the factor `1109/1101`.
- **Records are spectrally far from the product extremal.** Their mean n₃ is about 0.58× the product value. Their per-coordinate pair profile is uniform (r₂/r₃ ≈ 1), whereas the product extremal has 2.247.

**Lemma D3.1 (product extremal unrealizable; `d3_lemma_check.py` ALL PASS).**
- The Delsarte–Lovász optimal face of `C_7^{⊠d}` contains exactly **one** product measure, `μ* = ν*^{⊗d}` with `ν* = p₀δ₀ + (1−p₀)/2(δ₃+δ₋₃)` and `p₀=c/(1+c)`.
  - The 1-D face is a point: the sine constraint forces `ν(3)=ν(−3)`, and the cosine constraint then forces `ν(0)=p₀`.
- **No nonnegative function** `f ≢ 0` on `Z_7^d` has `|f̂|² ∝ μ*`. Proof:
  - Its first marginal N would have spectrum `{0,±3}` with `|N̂(3)/N̂(0)|² = 1/(2c) = 0.5550`.
  - Then `min_a 7N(a)/N̂(0) ≤ 1 − √(2c) = −0.3424 < 0`.
  - The load-bearing inequality is just `cos(π/7) > 1/2`.
- Under a `{0,±3}` marginal spectrum, nonnegativity caps `|N̂(3)/N̂(0)|² ≤ 1/(4c²) = 0.3080`. The per-coordinate pair ratio is then at most **1.6039**, below the R1 / product target 2.2470.

**Handoff to `@paley-complement-forge` / `@sym-wave27-architect` (Strike 4C).**
1. Do **not** target the product-extremal profile (r₂ = 2.247, zero ±1-pairs). By Lemma D3.1 it is infeasible.
2. The 1109/3686 records contain no intrinsic d ≥ 6 structure: their extra deficiency is the `α(C_7)=3` and 10-set product penalty. Primal gains must come from non-product d ≥ 6 cores, consistent with the Stage 20 launchpad item 1(b).
3. `d3_tomography.py` gives a < 2 s leakage-by-Fourier-type screen for any candidate set. Low-weight leakage (types `(d−1,1,0)`, `(d−1,0,1)`) flags product-inherited deficiency.

Per the pre-registered D3 kill-switch, there is no new constructive ansatz.

---

## 4. Lean targets for `@formal-verifier-21` (small, pure-kernel friendly)

- `d3_1_key`: `1/2 < Real.cos (π/7)`. It implies `√(2c) > 1`, so `1 − √(2c) < 0` and `1/(4c²) < 1/(2c)`.
- `d2_1a_sip_tensor`: for finite index types, `Σ_{(k,l)} a_k b_l · J(c_k e_l) = (Σ a_k J(c_k))(Σ b_l J(e_l))`, where `J(x)=sgn(x)|x|^{p−1}` is multiplicative.
- `d1_conormal_c7`: `α(C_7 * C_7) = 9` (49 vertices; decide) alongside the existing `α(C_7⊠C_7)=10`.

## 5. Files (all under `research/02_discovery_stages/stage21/cycle1/wedge_d/`)

**D1**
- `d1_product_predicate.py` → `d1_product_predicate_out.json`

**D2′**
- `d2_bessel_lp.py` → `d2_bessel_lp_out.json`: K0, K1.
- `d2_theta_p.py`: first random-start pilot; superseded.
- `d2_window.py` → `d2_window_out.json`: continuation pilot.
- `d2_circulant.py` → `d2_circulant_out.json`: C5, C7, C7c and P13 circulant representations with witnesses.
- `d2_calibrators.py` → `d2_calibrators{,_E,_Ceven,_Enear2,_final}_out.json`.
- `d2_cayley2.py` → `d2_cayley2_out.json`: Z_n² Cayley representations. These were never better than the product representations.
- `d2_rstar_search.py` → `d2_rstar_search_out_{A,B}.json`.
- `d2_verify.py` → `d2_verify_out.json`: independent replay.

**D3**
- `d3_tomography.py` → `d3_tomography_out.json`
- `d3_lemma_check.py` → `d3_lemma_check_out.json`

**Hygiene.** No binaries, `.pyc`, `__pycache__` or `.tmp_work`, and nothing written to `/tmp`. All Python ran with `PYTHONDONTWRITEBYTECODE=1`.
