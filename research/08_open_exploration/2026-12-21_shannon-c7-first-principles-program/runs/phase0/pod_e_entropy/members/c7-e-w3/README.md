# Track M — Mixed Lovász–Motzkin proportional-rank kernel: definition sheet, structure, laboratory data, and the isolated missing lemma

**Member:** `c7-e-w3` (Pod E, lead `c7-pod-e`)  
**Track:** M — mixed Lovász–Motzkin proportional-rank kernel  
**Status:** `partial` — exact definitions + proven concavity/sandwich/endpoint laws + a conditional exact obstruction (discrete convexity (L) ⇒ affineness ⇒ Track M gives only Θ) + independent β=1 laboratory data (d≤6) + C5 all-d identity proof + G27 control + **one isolated missing all-d lemma**.  
**No Θ(C7) bound is claimed or moved.** Every finite-d number below that comes from a feasible distribution is a **lower bound on Ψ** (an upper bound on the minimum energy), i.e. laboratory data only, never an upper bound on Θ(C7).

---

## 0. Outcome in one screen

1. **Definitions fixed.** `L_{u1}=I+u1 A(C7)` with `u1=1/(2cos(π/7))≈0.5549581321`; `Q_{C7}=I+A(C7)` (the β=1 member of `W_β=I+βA(C7)`); `M_{d,k}=L_{u1}^{⊗(d−k)}⊗Q_{C7}^{⊗k}`; `Ψ_{d,k}=1/min_{p∈Δ(V^d)} p^T M_{d,k}p`; `Θ_mix(θ)=lim_{k/d→θ} Ψ_{d,k}^{1/d}`.
2. **Proven laws.** Soundness `α(C7^{⊠d}) ≤ Ψ_{d,k} ≤ ϑ^d`; monotonicity in `k` and `β`; supermultiplicativity `Ψ_{d1+d2,k1+k2} ≥ Ψ_{d1,k1}Ψ_{d2,k2}`; hence `g(θ)=log Θ_mix(θ)` is **concave**, continuous, nonincreasing on `[0,1]`, with `g(0)=log ϑ`, `g(1)=log Θ(C7)`, and
   `(1−θ)log ϑ + θ log Θ ≤ g(θ) ≤ min(log ϑ, (1−θ)log(7/2)+θ log Θ)`.
   The sandwich `Θ(C7) ≤ Θ_COP(α_θ) ≤ Θ_mix(θ) ≤ ϑ` is restated; `Θ_mix(1)=Θ(C7)` and `Θ_mix(0)=ϑ` exactly.
3. **Affineness question.** `g` is affine ⇔ `g(θ)=(1−θ)log ϑ+θ log Θ` ⇔ the finite-d correlation surplus `ε_{d,k}=log Ψ_{d,k}−[(d−k)log ϑ+log α_k]` is `o(d)` on every proportional ray. If **discrete convexity (L)**: `k↦log Ψ_{d,k}` is convex on `{0,…,d}` for every `d`, then (L) ⇒ `g≤chord` ⇒ `g=chord` (affine) ⇒ Track M is an exact reformulation with **no strict-gap lever**. This is the clean conditional obstruction.
4. **Where (L) stands.** On the best lower-bound proxies (which are all we can compute; true Ψ can only be larger), log-slopes are increasing (= convex) at d=2,3,4,5 and at d=6 for k≤4, but the **d=6 endpoint forces a new independence record**: (L) at k=5 requires `α(C7^6)=Ψ_{6,6} ≥ Ψ_{6,5}²/Ψ_{6,4}`. With the rigorous `Ψ_{6,5}≥367ϑ=1217.583865` (tensor `(5,5)⊗(1,0)`) and the rigorous trivial upper `Ψ_{6,4}≤ϑ^6=1333.511977` (or K2-cover upper `≤1323`), this forces **`α(C7^6)≥1112`** (trivial UB) or **`α(C7^6)≥1121`** (K2 UB), strictly above the Lean record `1109`. Using the best local proxies the threshold is ≈`1213.6` (+9.4%). Least falsifier of (L): a proof `α(C7^6)≤1120` (or an exact value 1109).
5. **All-d non-DNN attempt.** DNN is `ϑ^d`-tight (`⟨X_Lov^{⊗d},M_{d,k}⟩=1`); decoupled translation-invariant block covers need `β_r≥ϑ^r` and the explicit `K2^{⊗2}` ceiling at (4,2) is `121.22367>ϑ^4=121.15219` (prior U22-1); the r=1 Kö nig parity surplus is `O(1/α_k)` and vanishes along proportional rank. **No all-d strict sub-ϑ inequality was proved.** The single missing lemma is a non-decoupled all-d lower bound on the mixed energy, stated in §6 with its least falsifier.
6. **Exact calibration.** New all-`d` proof (and new small checks at `(5,2),(5,3),(6,2),(6,3),(6,5)`): `Ψ_{d,k}(C5)=5^{d/2}` for all `0≤k<d`; `k=d` equals `α(C5^{⊠d})`. G27 control (`SRG(27,10,1,5)`, `α=6`, `ϑ=9`): `Ψ_{1,0}=9`, `Ψ_{1,1}=6`, `Ψ_{2,0}=81`, product floors `Ψ_{2,1}≥54`, `Ψ_{2,2}≥36`.

---

## 1. Definition sheet (definition-first)

### 1.1 Graph and constants

`C7` has vertex set `Z_7={0,…,6}` and edges `{x,x±1}`. Its strong powers `C7^{⊠d}` have vertex set `Z_7^d`, with `x~y` iff `x_i=y_i` or `x_i~_{C7}y_i` for every `i` and `x≠y`.

- `s7 := 2cos(π/7) ≈ 1.801937735804838`, the root in `(1.80,1.81)` of `s^3−s^2−2s+1=0`.
- `u1 := 1/s7 = 1/(2cos(π/7)) ≈ 0.5549581320873712`.
- `ϑ := ϑ(C7) = 7cos(π/7)/(1+cos(π/7)) = 7s7/(s7+2) ≈ 3.3176672073940954`.
- `1/ϑ = (1+2u1)/7 ≈ 0.301417`.
- `α_d := α(C7^{⊠d})`: `α_1=3, α_2=10, α_3=33, α_4=108` (certified exact); `α_5≥367`, `α_6≥1109` (certified lower records only).
- `Θ=Θ(C7)=lim_d α_d^{1/d}`; certified `3.2588407547461085 < Θ ≤ ϑ` (brief ground truth).

### 1.2 Matrices (entries)

**(a) Lovász-optimal Motzkin–Straus matrix.**
`L_{u1} ∈ R^{7×7}` is circulant:
`(L_{u1})_{xx}=1`, `(L_{u1})_{x,x+1}=(L_{u1})_{x,x−1}=u1`, and all other entries `0`. Equivalently `L_{u1}=I+u1 A(C7)`.
- Row sum `1+2u1 = 7/ϑ ≈ 2.1099162642`.
- Eigenvalues `1+2u1 cos(2πm/7)`, `m=0,…,6`: `{2.109916 (×1), 1.692021 (×2), 0.554958 (×2), 0 (×2)}`. Hence `L_{u1}` is **PSD of rank 5** with 2-dimensional kernel (the `m=3` Fourier modes).
- `L_{u1} − (1/ϑ) J ≥ 0` on `R^7` (equality on constants); equivalently `min_{p∈Δ_7} p^T L_{u1}p = 1/ϑ`, attained at the uniform distribution.
- Exact signs verified in `scripts/01_exact_definitions.py` in `Q(u1)` with rational interval arithmetic.

**(b) Mixed (Lovász) matrix.**
`Q_{C7} := I + A(C7) ∈ R^{7×7}`: entries `1` on the diagonal and on the two cycle neighbours, `0` elsewhere (closed-neighbourhood matrix). More generally `W_β := I+β A(C7)`, `β≥1`, with `Q_{C7}=W_1`.
- Eigenvalues of `Q_{C7}`: `1+2cos(2πm/7)`: `{3 (×1), 1.246980 (×2), −0.445042 (×2), −1.801938 (×2)}`. It is **indefinite**.
- **Motzkin–Straus identity:** `min_{p∈Δ(V(G))} p^T (I+A(G)) p = 1/α(G)` for every graph `G`. Here `W_β^{⊗n} = I + A(C7^{⊠n})` at `β=1`, so `min_{p∈Δ_d} p^T W_1^{⊗d} p = 1/α_d`. (Terminology: in the brief/campaign `Q_{C7}` is called the Lovász matrix; as a matrix it is exactly `I+A(C7)`. The Lovász theta primal matrix `X_Lov` is a different object, used only in §5.1.)

**(c) The mixed kernel.**
For integers `d≥1`, `0≤k≤d`:
```
M_{d,k}(β) := L_{u1}^{⊗(d−k)} ⊗ (I+β A(C7))^{⊗k}   ∈ R^{7^d × 7^d},     β≥1,
M_{d,k}    := M_{d,k}(1) = L_{u1}^{⊗(d−k)} ⊗ Q_{C7}^{⊗k}.
```
Indexing `V(C7^{⊠d}) = Z_7^d` with the first `d−k` coordinates "L-coordinates" and the last `k` "W-coordinates":
`M_{d,k}(β)_{xy} = ∏_{i=1}^{d−k} L_{u1}(x_i,y_i) · ∏_{i=d−k+1}^d W_β(x_i,y_i) = u1^{w_L(x,y)} β^{w_W(x,y)}` if every coordinate pair is equal or adjacent, else `0`; where `w_L(x,y)=#{i≤d−k:x_i≠y_i}`, `w_W(x,y)=#{i>d−k:x_i≠y_i}`. In particular `M_{xx}=1`, `M≥0`, and `M` is invariant under the diagonal `(Z_7)^d`-action, under `S_{d−k}×S_k`, and under simultaneous dihedral actions on all coordinates.

**(d) The mixed bound.**
```
Ψ_{d,k}(β) := ( min_{p∈Δ(V^d)} p^T M_{d,k}(β) p )^{−1},      Ψ_{d,k} := Ψ_{d,k}(1),
Θ_mix(θ)   := lim_{d→∞, k/d→θ} Ψ_{d,k}^{1/d}   (θ∈[0,1]),    g(θ) := log Θ_mix(θ).
h_d(θ)     := d^{−1} log Ψ_{d,⌊θd⌋}   (grid θ=k/d only).
```
Natural logarithm throughout.

### 1.3 Normalization remarks

- `Δ(V^d)={p∈R_+^{7^d}: Σ_x p_x=1}`.
- `Ψ` is the **reciprocal** of the minimum energy; `Ψ ≥ α_d` (see §2.1).
- The endpoints: `Ψ_{d,0}=ϑ^d`, `Ψ_{d,d}=α_d`. So `k=d` is the ordinary Motzkin–Straus bound and `k=0` is the pure Lovász bound.
- `β` interpolates between the known β=∞ (edge-penalized) kernel and `Q=I+A`. In this report the canonical family is **β=1** unless explicitly stated; `β=∞` values from cycle 20/21 are not mixed into the β=1 tables.
- **What is a computed "value"?** For any explicit `p∈Δ`, `1/(p^T M p)` is a rigorous **lower bound** on `Ψ=1/min`. A rigorous **upper bound** on `Ψ` needs a global lower bound on `p^T M p` (a non-DNN inequality). Only where the two meet do we have an exact value: `(d,0)`, `(d,d)`, `(1,1)`, `(2,1;β=∞)=7+ϑ` (U21-2c), and `(2,1;β=1)` if the proven upper 10.4341959791 is matched by a witness (our searches only reach the β=∞-type branch 7+ϑ, so the interval is `[10.3176672074, 10.4341959791]`).

---

## 2. Proven laws

### 2.1 Soundness: `α(C7^{⊠d}) ≤ Ψ_{d,k}(β) ≤ ϑ^d` for all `β≥1`

*Lower bound (codes).* Let `I⊂V^d` be a maximum independent set of `C7^{⊠d}`, `|I|=α_d`, and let `p` be uniform on `I`. For distinct `x,y∈I`, `x` and `y` are not adjacent in the strong product, so some coordinate `i` has `x_i` neither equal nor adjacent to `y_i` in `C7`; the corresponding factor `L_{u1}(x_i,y_i)` (if `i≤d−k`) or `W_β(x_i,y_i)` (if `i>d−k`) is `0`. Hence `M_{xy}=0`, while `M_{xx}=1`. Thus `p^T M p = Σ_{x∈I} p_x^2 = 1/α_d`, so `min p^T M p ≤ 1/α_d` and `Ψ_{d,k}(β) ≥ α_d`.

*Upper bound (Lovász uniform).* Since `β≥1>u1`, `W_β ≥ L_{u1}` entrywise (equal diagonal `1`, edge entries `β≥u1`, non-edges `0`). Hence `M_{d,k}(β) ≥ L_{u1}^{⊗d}` entrywise. Now `L_{u1} = (1/ϑ)J + P` with `P=L_{u1}−(1/ϑ)J ⪰0` and `PJ=0`. Therefore
`L_{u1}^{⊗d} = (1/ϑ)^d J^{⊗d} + (sum of tensors containing at least one P) ⪰ (1/ϑ)^d J^{⊗d}`,
because all tensor factors `P` and `J` are PSD. Hence for every `p∈Δ`, `p^T L_{u1}^{⊗d}p ≥ (1/ϑ)^d (Σp)^2 = ϑ^{−d}`; equality holds at the uniform distribution `p≡7^{−d}` (row sum of `L^{⊗d}` is `(1+2u1)^d=7^dϑ^{−d}`). Consequently `min p^T M_{d,k}(β)p ≥ ϑ^{−d}` and `Ψ_{d,k}(β)≤ϑ^d`. ∎

### 2.2 Monotonicity

For fixed `(d,k)`, `β↦M_{d,k}(β)` is entrywise nondecreasing on `[1,∞)`, so `β↦Ψ_{d,k}(β)` is nonincreasing. For fixed `d,β=1`, `W_1≥L_{u1}` gives `M_{d,k+1}≥M_{d,k}` entrywise, so `k↦Ψ_{d,k}` is nonincreasing. In particular `Ψ_{d,0}=ϑ^d ≥ Ψ_{d,1} ≥ … ≥ Ψ_{d,d}=α_d`.

### 2.3 Supermultiplicativity

For `(d_1,k_1),(d_2,k_2)` and common `β`,
`M_{d_1+d_2,k_1+k_2}(β) = M_{d_1,k_1}(β) ⊗ M_{d_2,k_2}(β)` after permuting tensor factors to the canonical order. If `p_i` are feasible distributions, the product distribution `p_1⊗p_2` is feasible and has energy `(p_1^T M_1 p_1)(p_2^T M_2 p_2)`. Using minimizers gives
`min_{d_1+d_2} ≤ (min_{d_1})(min_{d_2})`, i.e. `Ψ_{d_1+d_2,k_1+k_2} ≥ Ψ_{d_1,k_1} Ψ_{d_2,k_2}`. ∎

Equivalently `Φ(d,k):=log Ψ_{d,k}` is superadditive on the semigroup `{(d,k):0≤k≤d}`.

### 2.4 The sandwich and the endpoints

**Sandwich** (restating U21-1 Bridge 1 and U21-2a; we prove the elementary parts):
`Θ(C7) ≤ Θ_COP(α_θ) ≤ Θ_mix(θ) ≤ ϑ`, `α_θ=θ+(1−θ)u1`.
- `Θ_mix(θ)≤ϑ` follows from `Ψ_{d,k}≤ϑ^d`.
- `Θ_mix(θ)≥ϑ^{1−θ}Θ^θ≥Θ`: the product of the uniform distribution on the `d−k` L-coordinates (energy `ϑ^{−(d−k)}`, by §2.1 with `k=0`) and the uniform distribution on a max code of `C7^{⊠k}` (energy `α_k^{−1}`) is feasible with energy `ϑ^{−(d−k)}α_k^{−1}`. Hence
  `Ψ_{d,k} ≥ ϑ^{d−k} α_k`.  (★)
  Taking `(1/d)log` with `k/d→θ` gives `(1−θ)logϑ+(k/d)(1/k)logα_k → (1−θ)logϑ+θ logΘ`, using `lim_m α_m^{1/m}=Θ`.
- `Θ(C7)≤Θ_COP(α_θ)≤Θ_mix(θ)` are the recorded Bridge 1 inequalities of U21-1 (Hoeffding convex ordering `M_avg(d,k) ≤_{entrywise} L_{α_θ}^{(d)}`; not reproved here).
- K2-cover upper bound (recorded U21-2a): `Ψ_{d,k} ≤ (7/2)^{d−k} α_k`, hence `Θ_mix(θ) ≤ (7/2)^{1−θ}Θ^θ`; together with `Ψ≤ϑ^d`: `g(θ)≤min(logϑ,(1−θ)log(7/2)+θlogΘ)`. (We tested the underlying single-step inequality numerically on all graphs with m≤4 plus random graphs up to m=12 and found no violation; the r≥2 all-d step was not independently re-proved by us.)

**Endpoints.**
- `k=0`: `M_{d,0}=L_{u1}^{⊗d}` and `min p^T L^{⊗d}p=ϑ^{−d}` (uniform), so `Ψ_{d,0}=ϑ^d`.
- `k=d`: `M_{d,d}=W_1^{⊗d}=I+A(C7^{⊠d})`, so by Motzkin–Straus `min p^T M_{d,d}p=1/α_d`, `Ψ_{d,d}=α_d^{1/d}`. Hence `Θ_mix(1)=lim α_d^{1/d}=Θ`.
- `θ=0`: (★) gives `Ψ_{d,k}≥ϑ^{d−k}α_k`, so for `k/d→0`, `Ψ_{d,k}^{1/d}≥ϑ^{1−k/d}α_k^{1/d}→ϑ` (for `k→∞` use `α_k^{1/k}→Θ`; for fixed `k`, `α_k^{1/d}→1`). With `Ψ≤ϑ^d`, `Θ_mix(0)=ϑ`. ∎

**Only the interior proportional regime survives.** Every sequence with `k→∞` and `d−k→∞` has a subsequence `k/d→θ∈[0,1]`. If `θ=0`, `Θ_mix(0)=ϑ`; if `θ=1`, `Θ_mix(1)=Θ`. Fixed-`k` (`θ=0`) can only give `ϑ`; fixed deficiency `r=d−k` (`θ=1`) can only give `Θ`; and `k=d` is `α_d`. A strict improvement over `ϑ` must therefore come from `0<θ<1` with both `k` and `d−k` tending to infinity proportionally. This is why fixed-order seals do not apply.

---

## 3. Structure of `θ ↦ log Θ_mix(θ)` and the affineness question

### 3.1 Concavity (proved)

For rational `θ=p/q`, the block identity `M_{mq,mp}=M_{q,p}^{⊗m}` and supermultiplicativity give
`(mq)^{−1} log Ψ_{mq,mp} ≥ (q)^{−1} log Ψ_{q,p}`, and the sequence is bounded above by `log ϑ`; hence the limit `L(p/q)=sup_m (mq)^{−1}log Ψ_{mq,mp}` exists (Fekete along the ray). For rational `θ_1,θ_2` with weights `λ=d_1/(d_1+d_2)`, superadditivity at `n(q_1,p_1)+n(q_2,p_2)` gives `L(λθ_1+(1−λ)θ_2) ≥ λL(θ_1)+(1−λ)L(θ_2)`; so `L` is concave on `ℚ∩[0,1]` and extends continuously to a concave, nonincreasing `g` on `[0,1]`, with `g(0)=logϑ`, `g(1)=logΘ`. Standard superadditive-limit (Fekete/Kingman) arguments give `Θ_mix(θ)=sup_{(d,k):k/d=θ} Ψ_{d,k}^{1/d}` on rational rays and `g(θ)=lim_{k/d→θ}(1/d)log Ψ_{d,k}`. ∎

### 3.2 Chord sandwich

For every `d,k`, (★) says
`h_d(k/d) ≥ (1−k/d)logϑ + (1/d)log α_k`.
Taking `d→∞` along `k/d→θ` (with `(1/d)logα_k → θlogΘ`):
```
(1−θ) log ϑ + θ log Θ  ≤  g(θ)  ≤  min( log ϑ , (1−θ)log(7/2) + θ log Θ ).       (3.1)
```
The lower line is the **chord** between `(0,logϑ)` and `(1,logΘ)`.

### 3.3 Correlation surplus and affineness criterion

Define the (nonnegative, by (★)) finite-d **correlation surplus**
```
ε_{d,k} := log Ψ_{d,k} − [ (d−k) log ϑ + log α_k ] ≥ 0.
```
Along a rational ray `k/d=θ`, `(1/d)logα_k = θ logΘ + o(1)`, hence
`h_d(θ) = (1−θ)logϑ + θlogΘ + ε_{d,k}/d + o(1)`, and therefore
```
g(θ) − [ (1−θ)logϑ + θlogΘ ] = limsup_{d→∞, k/d=θ} ε_{d,k}/d  ≥ 0.     (3.2)
```
Consequences:
- **`g` is affine ⇔ `g=chord` ⇔ `ε_{d,k}=o(d)` on every proportional ray.** Then `Θ_mix(θ)=ϑ^{1−θ}Θ^θ`. Track M is then an exact reformulation of Θ only: `Θ` can be recovered from `Θ_mix(θ)` by `Θ=ϑ(Θ_mix(θ)/ϑ)^{1/θ}`, but no interior value is independently computable without knowing Θ.
- **Strict concave gap** at some θ ⇔ `limsup ε_{d,k}/d>0` along that ray. This is a strictly stronger lower-bound statement than (★); it would refute affineness but by itself is **not** a Θ<ϑ bound.
- **Strict sub-ϑ upper bound** needs the opposite direction: `g(θ_0)<logϑ` for some `θ_0∈(0,1)` (equivalently `Θ_mix(θ_0)<ϑ`). Since `g(0)=logϑ`, `g(1)=logΘ` and `g` is continuous, `Θ<ϑ` ⇔ `∃θ∈(0,1): g(θ)<logϑ` ⇔ `∃θ:Θ_mix(θ)<ϑ` (if `Θ<ϑ`, continuity gives strict inequality near θ=1). This is the **only** way Track M can prove Θ<ϑ. Finite lower-bound proxies can never do it: they only lower-bound `g`.
- If `Θ=ϑ`, then (3.1) forces `g≡logϑ`, which is affine. So affineness is compatible with both branches; it is an **exact obstruction to extracting a strict gap from the family**, not a proof of Θ<ϑ.

### 3.4 Conditional theorem: discrete convexity (L) ⇒ affineness

**(L)** For every `d≥1`, the sequence `k↦log Ψ_{d,k}` is discretely convex on `k=0,1,…,d`:
`log Ψ_{d,k} ≤ (1−k/d)log Ψ_{d,0} + (k/d)log Ψ_{d,d}` for all `k`,
equivalently `Ψ_{d,k}^2 ≤ Ψ_{d,k−1} Ψ_{d,k+1}` (`1≤k≤d−1`), equivalently `k↦log(min_p p^T M_{d,k}p)` is concave.

**Theorem (conditional).** If (L) holds for every `d`, then `g(θ)=(1−θ)logϑ+θlogΘ`; i.e. `Θ_mix(θ)=ϑ^{1−θ}Θ^θ` for all `θ∈[0,1]`, and Track M yields no strict-gap lever.

*Proof.* By (L) and `Ψ_{d,0}=ϑ^d`, `Ψ_{d,d}=α_d`,
`log Ψ_{d,k} ≤ (d−k)logϑ + (k/d)logα_d`. Divide by `d`:
`h_d(k/d) ≤ (1−k/d)logϑ + (k/d)(1/d)logα_d`.
Along `k/d→θ`, the right side tends to `(1−θ)logϑ+θlogΘ`. Since for rational θ, `g(θ)=sup_m h_{qm}(p/q)`, we get `g(θ)≤chord`; continuity extends to all θ. Combined with (3.1) lower bound, `g=chord`. ∎

**Status of (L).** `d=1` is vacuous; `d=2` is **rigorously proved** from the recorded non-DNN upper bound `Ψ_{2,1}≤10.4341959791` because `Ψ_{2,1}≤√(Ψ_{2,0}Ψ_{2,2})=√(10ϑ^2)=10.4913849`. For `d≥3` (L) is **open**. Our best lower-bound proxies are consistent with (L) at `d=3,4,5` and at `d=6` for `k≤4` (slopes increasing; §4.3). They do **not** prove (L), because a lower bound on Ψ can be raised by better feasible distributions; a rigorous proof needs upper bounds on the middle cells or a structural argument. The `d=6` endpoint is the first sharp obstruction:

- (L) at `d=6,k=5` reads `Ψ_{6,5}² ≤ Ψ_{6,4} Ψ_{6,6}`, i.e. `α_6 = Ψ_{6,6} ≥ Ψ_{6,5}²/Ψ_{6,4}`.
- Rigorous: `Ψ_{6,5} ≥ Ψ_{5,5}Ψ_{1,0} ≥ 367ϑ = 1217.583865` (the tensor `(5,5)⊗(1,0)` distribution; `α_5≥367`).
- Rigorous upper bounds: `Ψ_{6,4} ≤ ϑ^6 = 1333.511977` (trivial), and `Ψ_{6,4} ≤ (7/2)^2 α_4 = 1323` (recorded K2-cover, `α_4=108`).
- Therefore **(L) at d=6 alone forces `α_6 ≥ 1112`** (using the trivial UB; `1217.583865²/1333.511977 = 1111.73…`) or `α_6 ≥ 1121` (using the K2 UB; value `1120.57…`). The current Lean record is only `α(C7^6) ≥ 1109`. With the best local proxies `Ψ_{6,5}≈1217.5839`, `Ψ_{6,4}≈1221.5908` the necessary threshold is `α_6 ≥ 1213.59` (+9.4% over 1109).
- **Least falsifier of (L):** a proof that `α(C7^6) ≤ 1120` (or any exact determination `α_6=1109`), which would refute (L) at `(d,k)=(6,5)`; conversely a code of size `≥1214` for `d=6` would repair the proxy kink. (Caveat: proving `1112≤α_6≤1120` would still leave which side depending on the actual `Ψ_{6,4}` upper bound; the trivial-UB implication `α_6≥1112` is unconditional on (L)+trivial bound.)

---

## 4. Finite-d laboratory data

### 4.1 C7 β=1 table (d≤6)

All "Ψ lower" entries are `1/(p^T M_{d,k}p)` for explicit feasible `p`, independently evaluated by tensor contractions and polished (replicator + Frank–Wolfe) in `scripts/02_c7_mixed_lab.py`; the vectors are saved in `outputs/02_c7_best_vectors.npz`. Warm starts: read-only Step-22 seeds `w3_best_d_k.npy`, our tensor-product seeds, and our random perturbations. **These are laboratory data, not Θ bounds.** `upper(rec)` is the best recorded rigorous upper bound on Ψ (not necessarily tight): trivial `ϑ^d`, K2-cover r=1 `(7/2)α_k` (U21-2a), `10.4341959791` for `(2,1)` (U21-2b), `3811/33=115.484848` for `(4,3)` (U22-1). `surplus/d = ε_{d,k}/d ≥0`.

| d | k | θ=k/d | Ψ lower (feasible p) | upper(rec) | surplus/d | KKT gap | support |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0.000 | 3.317667207 (=ϑ, exact) | 3.317667 | 0.00000 | 0 | 7 |
| 1 | 1 | 1.000 | 3.000000000 (=α₁, exact) | 3.317667 | 0.00000 | 0 | 3 |
| 2 | 0 | 0.000 | 11.006915699 (=ϑ², exact) | 11.006916 | 0.00000 | 1e−15 | 46 |
| 2 | 1 | 0.500 | 10.317667207 | 10.434196 | 0.01799 | 5e−12 | 14 |
| 2 | 2 | 1.000 | 10.000000000 (=α₂, exact) | 11.006916 | 0 | 1e−17 | 10 |
| 3 | 0 | 0.000 | 36.517283269 (=ϑ³) | 36.517283 | 0 | 3e−15 | 237 |
| 3 | 1 | 0.333 | 34.724870886 | 36.517283 | 0.01677 | 9e−16 | 60 |
| 3 | 2 | 0.667 | 33.317667207 | 35.000000 | 0.00141 | 9e−16 | 36 |
| 3 | 3 | 1.000 | 33.000000000 (=α₃) | 36.517283 | 0 | 0 | 33 |
| 4 | 0 | 0.000 | 121.152193205 (=ϑ⁴) | 121.152193 | 0 | 1e−17 | 2401 |
| 4 | 1 | 0.250 | 116.162406790 | 121.152193 | 0.01465 | 2e−07 | 236 |
| 4 | 2 | 0.500 | 111.708450767 | 121.152193 | 0.00370 | 1e−09 | 188 |
| 4 | 3 | 0.750 | 109.483017844 | 115.484848 | 0.00000 | −4e−18 | 231 |
| 4 | 4 | 1.000 | 108.000000000 (=α₄) | 121.152193 | 0 | −2e−18 | 108 |
| 5 | 0 | 0.000 | 401.942658501 (=ϑ⁵) | 401.942659 | 0 | 2e−17 | 16807 |
| 5 | 1 | 0.200 | 385.388215146 | 401.942659 | 0.01172 | 4e−08 | 1652 |
| 5 | 2 | 0.400 | 372.949180230 | 401.942659 | 0.00421 | 3e−18 | 478 |
| 5 | 3 | 0.600 | 370.101339386 | 401.942659 | 0.00375 | −4e−19 | 405 |
| 5 | 4 | 0.800 | 368.207750943 | 378.000000 | 0.00545 | −3e−18 | 373 |
| 5 | 5 | 1.000 | 367.000000000 (=α₅ lower record 367) | 401.942659 | 0 | 4e−19 | 367 |
| 6 | 0 | 0.000 | 1333.511977362 (=ϑ⁶) | 1333.511977 | 0 | −6e−17 | 117649 |
| 6 | 1 | 0.167 | 1278.589856644 | 1333.511977 | 0.00977 | 6e−09 | 11564 |
| 6 | 2 | 0.333 | 1237.321265275 | 1333.511977 | 0.00351 | −2e−18 | 3346 |
| 6 | 3 | 0.500 | 1227.873077094 | 1333.511977 | 0.00312 | −3e−18 | 2835 |
| 6 | 4 | 0.667 | 1221.590780813 | 1333.511977 | 0.00454 | 2e−18 | 2611 |
| 6 | 5 | 0.833 | 1217.583865114 =367ϑ | 1284.500000 (K2 r=1) | 0.00000 | −6e−18 | 2569 |
| 6 | 6 | 1.000 | 1109.000000000 (=α₆ lower record 1109) | 1333.511977 | 0 | 3e−18 | 1109 |

Notes:
- `(5,1)` was improved by us from the prior proxy `381.7888` to `385.3882` via the supermultiplicative tensor seed `(4,1)⊗(1,0)`: `116.16240679×ϑ=385.388215`. `(6,1)=1278.589857` then follows from `(5,1)⊗(1,0)`. This is exactly (★) at `k=1`: `Ψ_{d,1}≥ϑ^{d−1}α_1·(correlation gain of (4,1))`.
- `(2,1;β=1)` remains in the interval `[10.3176672074, 10.4341959791]`; the upper endpoint is the recorded non-DNN bound U21-2b, and our 4000+ basin-hopping trials (plus prior searches) all reach only the β=∞-type value `7+ϑ=10.3176672074`. We did not find a feasible distribution realizing `10.4341959791`.
- K2 r=1 bound for `(6,5)`: `(7/2)α_5=3.5×367=1284.5`.
- `surplus/d` is computed with the certified lower records `α_k`; since the true `α_k` is `≥` the record, the displayed surplus is an upper estimate of the true `ε/d` (still nonnegative). At `k=d` the surplus is 0 by definition.

### 4.2 What the table says about (L) and the chord

Log-slopes of the lower-bound proxies `k↦log Ψ_{d,k}`:

| d | slopes (k=0→1, …, d−1→d) | increasing? |
|---:|---|---|
| 2 | −0.06467, −0.03127 | yes |
| 3 | −0.05033, −0.04137, −0.00958 | yes |
| 4 | −0.04206, −0.03910, −0.02012, −0.01364 | yes |
| 5 | −0.04206, −0.03281, −0.00767, −0.00513, −0.00329 | yes |
| 6 | −0.04206, −0.03281, −0.00767, −0.00513, −0.00329, **−0.09341** | no (endpoint k=5→6 only) |

The d=6 last slope drops because `Ψ_{6,6}=α_6` is only the record 1109 while the `k=5` proxy is the tensor `367ϑ`. As explained in §3.4, this is either the first genuine failure of (L) (if `α_6` is near 1109) or (L) predicts a new record `α_6≥1112`. Note the proxies are lower bounds: for d=2, the rigorous upper bound `10.434196` still gives convexity (`10.4342<10.4914`); for d≥3 no rigorous convexity proof follows from these data.

All finite `h_d(θ)` proxies lie **below** the true chord (as they must: finite normalized values increase to `g`), so they cannot refute affineness. Surpluses `ε/d` are positive at every proper cell and decay from `0.018` at `(2,1)` to `0.003–0.005` at d=5,6, consistent with `ε/d→0` (affineness) but far from proving it.

### 4.3 C5 exact calibration: `Ψ_{d,k}(C5)=5^{d/2}` for all `0≤k<d` (new proof)

**Theorem.** For all integers `d≥1`, `0≤k<d`, `Ψ_{d,k}(C5;β=1)=5^{d/2}=ϑ(C5)^d`.

*Proof.* **Upper bound:** `W_1(C5)≥L_{u1(C5)}` entrywise and `L_{u1(C5)}−(1/√5)J⪰0` (eigenvalues `√5, 1+u1², 0`), so as in §2.1 `Ψ_{d,k}≤5^{d/2}`.
**Lower bound:** write `I_5^2={(x,2x mod5)}`, a 5-element independent set of `C5^{⊠2}`.
- `k` even: take the product distribution = uniform on all 5 vertices on each of the `d−k` L-coordinates, and uniform on a max independent set of `C5^{⊠k}` of size `5^{k/2}` (the product of `I_5^2` blocks) on the W-coordinates. Its energy is `(5^{−1/2})^{d−k}·(5^{−k/2}) = 5^{−d/2}`.
- `k` odd and `k<d`: use one (L,W) coordinate pair with the uniform distribution on `I_5^2` (a feasible state of `L⊗W` with energy `1/5`), `(k−1)/2` W-pairs with the `I_5^2` block (energy `(1/5)^{(k−1)/2}`), and the remaining `d−k−1` L-coordinates uniform (energy `5^{−(d−k−1)/2}`). Total energy `5^{−1−(k−1)/2−(d−k−1)/2}=5^{−d/2}`.
So `min p^T M p ≤ 5^{−d/2}`, i.e. `Ψ_{d,k}≥5^{d/2}`, matching the upper bound. At `k=d`, `Ψ_{d,d}=α(C5^{⊠d})`, equal to `5^{d/2}` for even `d` and `2·5^{(d−1)/2}` for odd `d`. ∎

**New small checks** (`scripts/03_c5_exact.py`, outputs `outputs/03_c5_exact.json`): explicit distributions for `(d,k)=(5,2),(5,3),(6,2),(6,3),(6,5)` (also `(4,1),(4,3),(2,1),(3,1),(3,2)`) have energies equal to `5^{−d/2}` to `≤1e−16`; the factor energies are checked exactly in `Q(√5)`. This extends/ratifies the recorded C5 values and supplies the general proof for all `d,k<d`.

### 4.4 G27 positive control

`G27 = SRG(27,10,1,5)` (27 lines of PG(2,4), adjacency = intersection), built independently in `scripts/04_g27_control.py`; spectrum `10^1,1^20,(−5)^6`, `α(G27)=6` (MILP with witness `{5,11,15,19,22,24}`), `ϑ(G27)=9`.
`L27=I+(1/5)A27` has eigenvalues `3,6/5,0` (PSD; row sum `3`; `L27−(1/9)J⪰0`), `Q27=I+A27` has eigenvalues `11,2,−4`.
- Exact: `Ψ_{1,0}=9`, `Ψ_{1,1}=6` (Motzkin–Straus `=α`), `Ψ_{2,0}=81=ϑ²`.
- Feasible product distributions: `Ψ_{2,1}≥9·6=54`, `Ψ_{2,2}≥6·6=36`; our independent optimizer reproduces exactly `54.0` and `36.0` (and `81.0`). These are far below `ϑ²=81`; the only general upper bound is `Ψ≤9^d` (DNN-tight). No contradiction with `Θ(G27)≤7<9`; the control is `PASS` on soundness/endpoints and consistency.

---

## 5. All-d non-DNN inequality attempts, and why the obvious lifts do not close

### 5.1 DNN is `ϑ^d`-tight

Let `X_Lov` be the Lovász-optimal theta matrix of `C7`: `X_Lov⪰0`, `X_Lov≥0`, `Tr X_Lov=1`, `X_Lov,xy=0` on edges, `⟨J,X_Lov⟩=ϑ`. Then
`⟨L_{u1},X_Lov⟩ = Tr X_Lov + u1⟨A,X_Lov⟩ = 1`, `⟨Q_{C7},X_Lov⟩ = Tr X_Lov + ⟨A,X_Lov⟩ = 1`,
hence `⟨M_{d,k},X_Lov^{⊗d}⟩=1` and `Tr X_Lov^{⊗d}=1`. Scaling to `Σ_{xy} X_{xy}=1` gives the DNN-feasible matrix `X_Lov^{⊗d}/ϑ^d` with `⟨M_{d,k},·⟩=1/ϑ^d`. Since `min p^T M p ≥ 1/ϑ^d` trivially (and the uniform distribution attains this for `k=0`), the standard `PSD+nonneg` (DNN) dual can only certify the trivial `Ψ_{d,k}≤ϑ^d` for every `(d,k)`. No fixed-order conic/DNN relaxation of this kernel escapes. (Verified numerically with CLARABEL in our checks: `⟨L,X_Lov⟩=⟨Q,X_Lov⟩=1`.)

### 5.2 K2-cover and parity lifting

- **K2-cover (U21-2a, recorded):** `Ψ_{d,k}≤(7/2)^{d−k}α_k`. Along `k/d→θ` this gives `g(θ)≤(1−θ)log(7/2)+θlogΘ`, which at `Θ=ϑ` is worse than `logϑ` because `7/2>ϑ`; it never gives a Θ-free strict sub-ϑ constant. At `(2,1)` the parity refinement gives `10.5→10.434196`; at `(4,3)` `115.5→3811/33=115.484848` (U22-1). The surplus is `O(1/α_k)`: for `α(G)=33` the improvement is `0.0152` (0.013%), and as `α_k` grows exponentially the per-block improvement tends to `0`; along proportional rank the accumulated relative gain is `o(1)`.
- **Universal block-cover ceiling (U22-1, recorded and proved in cycle 22):** for any translation-invariant decomposition `L_{u1}^{⊗r}=Σ_x W_x` (`W_x≥0`), evaluating at `p=p_Lov^{⊗r}⊗p_{I_G}` makes Cauchy–Schwarz exact and forces any decoupled per-block bound `Ψ(L_{u1}^{⊗r}⊗Q_G)≤β_r α(G)` to have `β_r≥ϑ^r`. The explicit `K_2^{⊗2}`-cover uniform-slice ceiling on `(4,2)` is `121.223670>ϑ^4=121.152193`. So **lifting the K2-parity surplus to r Lovász coordinates via a decoupled block cover cannot yield a strict sub-ϑ constant.** This is the exact refutation of that subclass.

### 5.3 P4-fiber / transfer-matrix at proportional rank

- The exact β=∞ `P4`-fiber identities (`Ψ_{2,1}^∞=7+ϑ`, `Ψ_{3,2}^∞=30+ϑ`, `Ψ_{4,3}^∞=33ϑ`, `Ψ_{5,4}^∞=367.5724…`) are fixed small-`(d,k)` statements; the 30-state transfer matrix for `(2,1)^∞` (U21-2c) is a fixed-`d` computation over the `2^7=128` subsets of one W-coordinate. No bounded finite-rank transfer operator at `(2r,r)` is known (stress-test note); the natural state space grows like `2^{7d}` (or more) with `d`, so the 30-state argument does not iterate to proportional rank. β=1 additionally breaks the edge-penalty shear simplification (`W_1` is indefinite), and `(2,1;β=1)` already shows no feasible distribution reaching the parity upper bound.
- The nested `P4`-fiber ground states of cycle 20/21/22 are tensor floors plus small "fiber excess"; they are lab/structural data, not a recurrence in `r`.

### 5.4 What a proof of Θ<ϑ via Track M must look like

Because `Ψ_{d,k}≥ϑ^{d−k}α_k` (★), any all-d upper bound `Ψ_{d,k}≤C^d` with a constant `C<ϑ` must beat the product lower bound itself and therefore implies `α_k=o(C'^k)` — i.e. it is at least as strong as Θ<ϑ. It cannot be a decoupled block bound (β_r≥ϑ^r), nor a DNN bound, nor a fixed-order relaxation. It must be a genuinely coupled, non-DNN, all-d inequality. **No such inequality was proved here.**

---

## 6. Blocker: exactly one missing all-d lemma, and least falsifiers

**Missing Lemma M2 (all-d non-DNN sub-ϑ lower bound on the mixed energy).**
There exist `θ_0∈(0,1)` and `c>0` such that for all sufficiently large `d` (with `k=⌊θ_0 d⌋`)
```
min_{p∈Δ(V^d)} p^T M_{d,k} p  ≥  (ϑ+c)^{−d}        equivalently  g(θ_0) ≤ log ϑ − c' ,
```
i.e. `Θ_mix(θ_0)<ϑ`. Equivalently: there is a non-decoupled, non-DNN inequality for `M_{d,k}` whose asymptotic rate is strictly below `logϑ`.

**Least falsifiers / sharp sub-lemmas:**
1. *(Obstruction to the strict-concave-gap hope)* Prove discrete convexity **(L)** for all `d`; then `g` is affine, `Θ_mix(θ)=ϑ^{1−θ}Θ^θ`, and Track M has no strict-gap lever (conditional theorem §3.4). The least finite falsifier of (L) is a proof `α(C7^6)≤1120` (or exact `α_6=1109`), since (L) at `d=6` forces `α_6≥1112` (trivial bound) / `≥1121` (K2 bound); a `d=6` code of size `≥1214` would repair the proxy kink.
2. *(Falsifier of the whole track)* A proof that `Θ(C7)=ϑ`: then `g≡logϑ` (affine) and M2 is false at every `θ_0`.
3. *(Finite falsifier of any proposed inequality for M2)* Any explicit `(d,k)` and feasible `p∈Δ(V^d)` with `p^T M_{d,k}p < (ϑ+c)^{−d}` (i.e. `Ψ` lower bound above the proposed `C^d`), or a counterexample to the claimed non-DNN certificate at a fixed small `(d,k)`.

**Why the sub-lemmas used to attack M2 fail (diagnostic, with exact obstruction):**
- DNN / PSD+nonneg: tight at `ϑ^d` (⟨X_Lov^{⊗d},M⟩=1) — no strict gap.
- K2-cover / decoupled block covers: `β_r≥ϑ^r` ceiling (U22-1); explicit `K2^{⊗2}` ceiling 121.22367>ϑ^4.
- r=1 Kö nig parity surplus: `O(1/α_k)`, impossible to accumulate to a constant along proportional rank.
- 30-state transfer matrix: fixed `(2,1)_∞` only; no bounded proportional-rank operator.

---

## 7. Artifacts and reproduction

All files are inside `members/c7-e-w3/`.

| file | content |
|---|---|
| `scripts/01_exact_definitions.py` → `outputs/01_exact_definitions.json` | exact `Q(u1)` arithmetic, spectra/signs of `L_{u1},Q_{C7}`, C5 field, exact C5 mixed-energy identities, constants, α6 thresholds |
| `scripts/02_c7_mixed_lab.py` → `outputs/02_c7_mixed_lab.json`, `outputs/02_c7_best_vectors.npz`, `outputs/02_run.log` | independent β=1 C7 lab d≤6, proxy convexity slopes, surplus, tensor seeds |
| `scripts/03_c5_exact.py` → `outputs/03_c5_exact.json` | C5 exact construction/check, new cases (5,2),(5,3),(6,2),(6,3),(6,5) |
| `scripts/04_g27_control.py` → `outputs/04_g27_control.json`, `outputs/04_run.log` | G27 SRG build, α MILP, spectra, mixed lower bounds |
| `scripts/05_structure_checks.py` → `outputs/05_structure_checks.json`, `outputs/05_run.log` | d=2 convexity threshold, DNN identity `⟨L,X_Lov⟩=⟨Q,X_Lov⟩=1` (CLARABEL), α₆ thresholds, proxy flags |
| `README.md`, `submission.json` | this report and machine-readable submission |

Run (from this directory):
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_exact_definitions.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_c7_mixed_lab.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_c5_exact.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_g27_control.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_structure_checks.py
```
Python 3.15, numpy 2.5.4, scipy 1.18.1, cvxpy 1.9.4 available; `02` uses read-only Step-22 seeds from `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/spectral_architect/results/w3_best_d_k.npy` as warm starts (disclosed); all energy evaluations and polish are our own code. No pycache/network; no files outside the member dir were modified.

---

## 8. Provenance / prior art (selective)

- `PLAN.md` Track M (lines 53–66); `POD_BRIEF.md`.
- Cycle 20: `research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle20_recovery/CYCLE20_UR1PLUS_REPORT.md` (Thm U20-2 mixed LM, C5 exact, P4 fibers).
- Cycle 21: `.../cycle21_recovery/CYCLE21_UR1PP_REPORT.md` (Thm U21-1 β-family and Hoeffding Bridge 1, U21-2a K2-cover, U21-2b parity `10.434196`, U21-2c 30-state transfer matrix `Ψ_{2,1}^∞=7+ϑ`).
- Cycle 22: `.../cycle22_recovery/CYCLE22_UR1PPP_REPORT.md` (Thm U22-1 block-cover ceiling `β_r≥ϑ^r`, `3811/33`, `K2^{⊗2}` ceiling 121.22367; U22-2 orbit-138).
- Stress test: `research/08_open_exploration/2026-12-18_c1-sp-stress-test/README.md` §4 (Track M no surviving lever; DNN tight; 30-state is fixed-d).
- Track-M non-DNN simplex scan: `research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/README.md` §3 (lower-bound-only d=3..5 values).
- Step-22 spectral_architect `w3_best_*` through d=6, affine analysis `w3_affine_analysis.py`, G27 control `w4_g27_final.json`, convexity analysis ROUND4/ROUND5 (L) conjecture and d=6 endpoint tension. Our work re-derives the definitions/laws, proves the C5 identity for all `k<d`, supplies independent β=1 lab checks, and sharpens the (L) d=6 obstruction to the numeric `α_6≥1112/1121` threshold.
