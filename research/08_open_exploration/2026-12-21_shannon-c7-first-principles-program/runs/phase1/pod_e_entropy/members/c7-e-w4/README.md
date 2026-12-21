# c7-e-w4 — Phase 1: EOH(9/20,1/2) — proof attempts, sharpened window, global enlargement refutation

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 1; same roster) |
| Target | **EOH(9/20,1/2):** `Δ_n(s;p) ≥ (9/20) Λ_n(s;p)^{1/2}` for all `n≥1`, `s∈[14/25,3/5]`, all **global** minimizers `p` of `m_n(s)` |
| Status | **candidate, not refuted on stated window**; no all-n proof. **New:** EOH(0.45,1/2) is FALSE for interval enlargement at certified-global n=2 points `s≥0.70` (ratio≈0.302), and the n=2 local phase branches cross 0.45 at `s≈0.612057` (phase transition at `s1*≈0.618034`). |
| Corridor | unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`. No finite or conditional number here is an unconditional Θ bound. |

## 0. Outcome in one screen

1. **No all-n proof of EOH(9/20,1/2) was obtained.** The single missing all-n lemma is
   unchanged in shape (§5). Positive all-n facts proved in phase 1: the linear/Rényi
   bound `Δ_n ≥ −ln q_x/n ≥ Λ_n/n` (too weak), and **product stability** of EOH
   (`Δ,Λ` are size-weighted averages under tensor products; `√` concavity preserves the
   inequality). Hence EOH holds on every tensor product of verified blocks.
2. **Interval sharpening (important correction to phase 0).** The window cannot be
   enlarged. At the n=2 `9K1+K4` crystal phase, certified **GLOBAL** by Stage 30 at
   `s=0.70,0.75,0.80,0.85,0.90,0.95`, the exact minimizer has
   `Δ=0.070727, Λ=0.054884, Δ/√Λ=0.30190` at `s=0.70` (and 0.304–0.310 at higher s),
   far below 0.45. The exact KKT system on support 13 is solved over `Q`; the
   minimizer is `p_x=m` on 9 isolated vertices and `p_x=m/(1+s)^2` on a 2×2 K4 block,
   `m=(9+4/(1+s)^2)^{-1}` (matches the Stage-30 certified value and `Λ2` receipts).
   **So EOH(0.45,1/2) fails at global points for every enlargement containing `s=0.70`**;
   the stated window `[0.56,0.60]` is genuinely internal to the liquid phase.
3. **Where the n=2 branch actually crosses 0.45.** Exact KKT phase branches (numeric
   phase labels from Stage-30's 54-point continuation) give on the liquid phase-2
   support S20: ratio `0.454047` at `s=0.61`, `0.450000` at `s=0.612057...`,
   `0.443139` at `s=0.615`; the phase-2→phase-3 transition is at
   `s1*=(√5−1)/2=0.6180339887498949` (checked to 1e-16; S20 loses four atoms and
   becomes S16), where the new phase has ratio **0.432884**. Phase 4 at s=0.67 has
   ratio 0.36899; crystal at s=0.70 has 0.30190. These interior points are exact
   strict-local KKT (positive slack, tangent PD) and lie on Stage-30's continuation
   phase diagram, but are **not** globally certified by an SDP here (except the
   s≥0.70 crystal points). They are *not* counterexamples to the stated window.
4. **n=3 across the window (new numeric candidates).** Refined FISTA + float
   active-set KKT (support sizes 105,99,90,87,87) gives `m=0.027536245, 0.027809615,
   0.028041300, 0.028246467, 0.028437991` at `s=.56,.57,.58,.59,.60`; ratios
   `0.56632,0.51018,0.47645,0.46498,0.452159`. The `.56/.57` supports (105/99) have
   lower energy than the previously recorded `p*`-branch points
   (`0.027542816/0.027812279`), and all five satisfy KKT residual ≤2e-15, positive
   off-support slack, positive tangent eigenvalues. **Numeric, global optimality not
   certified.** The minimum ratio over all tested points remains `0.452159` at
   `p*` (n=3, s=3/5), so `c=0.45` has only ~0.48% margin; if `p*` is global,
   `c≤0.452159` on the window.
5. **n=4 search (numeric).** At s=.56 and .60, deeper FISTA (8000 iters) from
   `p2⊗p2`, `p*⊗p1`, `p1⊗p*` and random starts finds the best energy at the product
   `p2⊗p2`: `m=0.008696881136`, `Δ=0.181535178`, `Λ=0.149904377`,
   `Δ/√Λ=0.468871` at s=.60 (same ratio as p2). Random start best `m=0.0088577`,
   ratio 0.46963. No non-product lower energy or violating ratio found.
   `p2⊗p2` is a KKT point by product stability; **no global certificate** at n=4.
6. **Proof attempts (all documented in §3, with exact negative/positive steps):**
   Rényi-2/EM-1 route `Δ≥−ln q_x/n` is too weak (at p* lower bound 0.116233 vs
   EOH RHS 0.1621); cap-defect bound is far weaker (0.002812 at p*); tensorization
   works only as an amplifier (product stability) and requires an indecomposable-block
   classification; n=3 `p*` itself is non-product (`m(p*)=0.028437991` <
   `m1*m2=0.028623`), so product-of-(n=1,2) P1 is false. No KKT/local proof can work
   for c=0.45 (S62/S65 ratios 0.340542/0.358362, from phase 0, reconfirmed here).

## 1. Definitions (fixed; natural logs)

`W_s=I+sA(C7)`, `W_s^{⊗n}(x,y)=s^{a(x,y)}` if every coordinate equal/adjacent else 0,
`a(x,y)=#{i:x_i~y_i}`; `m_n(s)=min_{p∈Δ} p^T W_s^{⊗n}p`; `q(x,y)=p_xp_yW_s^{⊗n}(x,y)/m_n(s)`;
`Δ_n(s;p)=(H(p)+ln m_n(s))/n`; `Λ_n(s;p)=E_q[a]/n`; `q_x=||p||²/m_n(s)`;
`η=1−q_x=Pr_q[X≠Y]`; `F_s(x)=h_2(x)+x ln(2s)`; `u1=1/(2cos(π/7))`, `θ=7/(1+2u1)`.
Known: `m_n(u1)=θ^{-n}`, `m_n(1)=1/α_n`; `Δ≤F_s(Λ)`; atom cap `p_x≤m_n(s)`; crystal
equivalence `Λ=0 ⇔` uniform maximum independent set with `m=1/α_n`.

## 2. Calibration and sharp constants / interval

### 2.1 n=2 exact KKT branch map and certified global crystal (decisive for interval)
All exact computations are over `Q`; ratios use `H` evaluated from rational weights.

| s | phase / support | global status | m | Δ | Λ | Δ/√Λ | EOH .45 |
|---:|---|---|---:|---:|---:|---:|---|
| 0.60 | phase 1 liquid, S20 | strict local + S30 K1 bracket | 0.093257070 | 0.181535 | 0.149904 | 0.46887 | pass |
| 0.61 | phase 2, S20 | exact strict-local KKT | 0.093706728 | 0.170420 | 0.140876 | 0.454047 | pass |
| 0.62 | phase 3, S16 | exact strict-local KKT | 0.094122070 | 0.157282 | 0.132001 | 0.432903 | **FAIL** |
| 0.618034 | phase 2→3 at `s1*=(√5−1)/2` | exact strict-local (limit S16) | 0.094042972 | 0.157696 | 0.132708 | 0.432884 | **FAIL** |
| 0.65 | phase 3, S16 | exact strict-local KKT | 0.095243037 | 0.146692 | 0.116980 | 0.42889 | **FAIL** |
| 0.67 | phase 4, S14 | exact strict-local KKT | 0.095825827 | 0.107418 | 0.084748 | 0.36899 | **FAIL** |
| 0.70 | crystal S13 | **certified GLOBAL (Stage 30)** | 0.096301233 | 0.070727 | 0.054884 | 0.30190 | **FAIL** |
| 0.75 | crystal S13 | **certified GLOBAL** | 0.097029703 | 0.070922 | 0.054314 | 0.30431 | **FAIL** |
| 0.80 | crystal S13 | **certified GLOBAL** | 0.097708082 | 0.070903 | 0.053612 | 0.30622 | **FAIL** |
| 0.85 | crystal S13 | **certified GLOBAL** | 0.098340636 | 0.070706 | 0.052808 | 0.30769 | **FAIL** |
| 0.90 | crystal S13 | **certified GLOBAL** | 0.098931214 | 0.070359 | 0.051925 | 0.30877 | **FAIL** |
| 0.95 | crystal S13 | **certified GLOBAL** | 0.099483289 | 0.069889 | 0.050984 | 0.30952 | **FAIL** |
| 1.00 | max codes (and crystal limit) | exact global | 0.1 | 0 | 0 | 0/0 | equality |

Exact crystal phase (this member, `scripts/02_crystal_exact.py`):
`S13={0,1,3,7,8,12,17,22,27,32,35,37,47}` = K4 block `{0,1,7,8}` (a 2×2 square)
plus 9 isolated vertices; `1/m_2(s)=9+4/(1+s)^2`; on K4 `p_x=m/(1+s)^2`, on the
9 isolates `p_x=m`; all `m_2` values and `Λ2` match the Stage-30 `s30_1_receipts.json`
certified values; exact tangent form PD; off-support slack >0 (e.g. 0.01733 at s=.75).
The Stage-30 global certification is a Parrilo-K1 copositive SDP + exhaustive 4-case
KKT-MILP (cited; not re-run locally).

**The phase-2→3 boundary** at `s1*=(√5−1)/2` was found by exact-rational branch
comparison to 16 digits: at `s1*`, S20 and S16 have identical m to 1e-17 and the four
extra atoms of S20 vanish. **The crossing of Δ/√Λ=0.45 on the S20/L20 branch** is
`s=0.612057048` (numeric bisection on the exact KKT formula). So the largest
continuous `s`-interval containing [0.56,0.60] on which the n=2 strict-local branches
satisfy EOH(0.45) ends numerically at `0.612057...`; the actual global transition is at
`s1*≈0.618034`, where the next branch is already at 0.432884. In any case the
certified-global points `s≥0.70` prove **no** enlargement past .70 is possible.

### 2.2 n=1 exact, all s∈[u1,1]
Phase 0 exact phase diagram: `m_1=(s²−s−1)/(s²+s−5)` on `[u1,s1*]` (K1⊔P4) and
`(1+s)/(4+2s)` on `[s1*,1]` (K2⊔2K1), `s1*=(√5−1)/2`; exact global.
`Δ/√Λ` has minimum `0.481214` (3999-point grid, at s≈s1*) and sampled exact min
`0.48177` (s=31/50); s=1 gives `0/0`. Thus n=1 passes EOH(0.45) on the **entire**
[u1,1]; n=1 is not the interval obstruction.

### 2.3 n=3 window refinement (`scripts/04_n3_refine.py`, `outputs/n3_refine.json`)
FISTA 15000 iters from `p*` warm start, `p1⊗p2`, `p2⊗p1` (+3 Dirichlet starts at .56,.58),
then a float active-set KKT solve on the support:

| s | supp | m | Δ | Λ | Δ/√Λ | KKT residual / min off-slack / min tangent eig |
|---:|---:|---:|---:|---:|---:|---|
| 0.56 | 105 | 0.027536245 | 0.253388 | 0.200190 | 0.56632 | 1.3e-15 / 1.15e-4 / 1.17e-2 |
| 0.57 | 99 | 0.027809615 | 0.210961 | 0.170982 | 0.51018 | 3.6e-16 / 6.57e-5 / 6.30e-3 |
| 0.58 | 90 | 0.028041300 | 0.182363 | 0.146500 | 0.47645 | 2.7e-16 / 1.59e-4 / 1.34e-2 |
| 0.59 | 87 | 0.028246467 | 0.172873 | 0.138225 | 0.46498 | 2.8e-16 / 4.41e-4 / 1.33e-2 |
| 0.60 | 87 | 0.028437991 | 0.162790 | 0.129620 | 0.452159 | 1.5e-16 / 9.40e-4 / 8.40e-3 |

`s=.56` support105 m=.027536245 is lower than the phase-0 `p*`-branch record
`m=.027542816` (support109) at the same s; `s=.57` support99 m=.027809615 is lower
than the phase-0 branch record `m=.027812279` (support97). These are **numeric
strict-local KKT candidates**, not certified global. All pass EOH(0.45); the min over
the refined window remains `0.452159` at `p*`, s=.60. `p*` is non-product:
`m(p*)=.028437991 < m1(.6)*m2(.6)=.02862299` (so P1 product-of-(1,2) is false already
at n=3, as recorded in phase 0).

### 2.4 n=4 candidates (`scripts/06_n4_deeper.py`, `outputs/n4_deeper.json`)
FISTA 8000 iters at s=.60 / 4000 at s=.56 (float, lab data):

| s | start | supp | m | Δ | Λ | Δ/√Λ |
|---:|---|---:|---:|---:|---:|---:|
| 0.56 | p2⊗p2 | 441 | 0.0083106922 | 0.215676 | 0.183389 | 0.50363 |
| 0.56 | p*⊗p1 | 535 | 0.0083185595 | 0.263393 | 0.207743 | 0.57789 |
| 0.60 | p2⊗p2 | 400 | 0.0086968811 | 0.181535 | 0.149904 | 0.46887 |
| 0.60 | p*⊗p1 | 435 | 0.0087284922 | 0.204725 | 0.154705 | 0.52050 |
| 0.60 | random best | 340 | 0.0088577351 | 0.211741 | 0.203282 | 0.46963 |

The best candidate at both s is the product `p2⊗p2`, with the same ratio as p2
(tensorization stability). It is a KKT point (product of KKT points:
`W^{⊗4}(p2⊗p2)=(W2p2)⊗(W2p2)≥m2²1`, equality on support); no global certificate at
n=4. No non-product lower energy or violating ratio found; a larger search cannot be
excluded. Products at s=.6: p2² ratio .46887 (n=4), p2⊗p* .458843 (n=5), p*² .452159
(n=6) — all ≥.452 and approaching the p* value from above.

### 2.5 C5 calibration (unchanged, read from phase 0)
C5 n=1 exact at 8 rational s∈(u1,1]: min Δ/√Λ=0.581492; every even power has
Δ=Λ=0 (`0≥0`, equality). So a graph-general positive floor is false; the noncrystal
clause is mandatory. No C5 n=3 recomputation was made in phase 1.

## 3. All-n proof attempts: positive and negative steps

### 3.1 Proved/verified all-n lemmas (exact; `scripts/07_phase1_lemmas.py` → `outputs/phase1_lemmas.json`)
**(L1) `Λ_n ≤ η_n` and `Δ_n ≥ −ln(q_x)/n ≥ Λ_n/n`.** Proof: `a≥1` on `{X≠Y}` and
`a≤n` give `η=Pr_q[X≠Y] ≤ E_q[a]=nΛ ≤ nη`. Rényi `H(p)≥−ln||p||²` with
`||p||²=q_x m` gives `H+ln m≥−ln q_x`; and `−ln(1−η)≥η`. ∎
*Exact check:* holds at all phase-0/phase-1 exact points (all_pass=true). It is
strictly weaker than EOH: at p*, `Δ=0.162790` vs `Λ/n=0.043207`; at n=2 crystal
s=.75, `Δ=0.070922` vs `Λ/2=0.027157`. It cannot give a Λ-floor with `Δ≤F_s(Λ)`.

**(T) Tensorization stability of EOH.** For any product law `p⊗r` on
`C7^n × C7^k`: `Δ(p⊗r)=(nΔ(p)+kΔ(r))/(n+k)`,
`Λ(p⊗r)=(nΛ(p)+kΛ(r))/(n+k)`, because `H` and `ln m` add and `q_{p⊗r}=q_p⊗q_r`,
`a=a_n+a_k`. If `Δ(p)≥c√Λ(p)` and `Δ(r)≥c√Λ(r)`, then by concavity of `√`,
`Δ(p⊗r)≥c√Λ(p⊗r)`. Consequently: if every global minimizer on an interval factors
as a tensor product of blocks on which EOH(c) is proved, then EOH(c) holds for all n.
Equivalently, the infimum of `Δ/√Λ` over tensor powers is nondecreasing along products
and equals the minimum over the factors. Verified on the product table §2.4. This is a
**conditional architecture**, not a proof: it needs a factorization/indecomposable-block
theorem; `p*` at n=3 shows the n=1,2 block family is incomplete.

### 3.2 Attempt: Rényi-2 / diagonal-deficit route (negative for c=0.45)
The only all-n lower bound on `Δ` from the diagonal is
`Δ≥−ln q_x/n` (`= −ln(1−η)/n`). At p* this gives `0.1162325`, versus the EOH RHS
`0.45√0.129620=0.162109` (short by 0.0459); at n=2 crystal s=.95 it gives `0.040133`
versus RHS `0.10162`; at S62/S65 it gives `0.118373/0.126273` vs RHS `0.18458/0.18832`.
The ratio `(−ln q_x/n)/√Λ` over all exact/KKT points (`outputs/qx_renyi.json`) has
minimum **0.177740** (n=2 crystal s=.95; p* gives 0.322843; S62 0.288596; S65 0.301679);
it decreases along the crystal phase toward ≈0.17 at s→1. Thus a Rényi-only proof
could at best aim for a KKT inequality `−ln q_x ≥ c√(nE[a])` with `c≤0.1777`, which
would imply EOH with a smaller constant `c_R≈0.17` (still enough for a gap if
noncrystal, since any `c>0` works). **No proof of such an inequality was found**, and
it would be delicate: arbitrary `p` violates it near a delta, and near-code KKT
branches with q_x→1 are the dangerous region.

### 3.3 Attempt: atom-cap/cap-defect entropy lower bound (negative quantitatively)
Phase-0 Lemma A gives `Δ≥−δ m_n(s) ln δ/n`, `δ={1/m_n(s)}`. At p* this is `0.002812`
vs actual `0.162790` (factor 58); at n=2 s=.6 `0.010933` vs `0.181535` (factor 17);
it is `0` on exact codes. It bounds only the extreme cap-filling distribution and is
too weak for EOH; no strengthening from KKT/global minimality was obtained.

### 3.4 Attempt: local second-order / spectral structure (insufficient by data)
Every global minimizer is KKT with `Q_SS=W_SS−m11^T≥0` on the sum-zero tangent, i.e.
the reversible chain `K_xy=p_yW_xy/m` has nonnegative nonconstant spectrum (`K_T≥0`).
However the exact strict-local KKT points S62/S65 satisfy all these conditions and
give `Δ/√Λ=0.340542/0.358362<0.45`. So no proof from KKT, `K_T≥0`, Kac–Ward/Feynman–
Kac positivity, or same-support second variations can reach c=0.45; any proof must
use the outside-support/global copositivity condition or a global exclusion of those
branches. (Those local points are not global; no claim otherwise.)

### 3.5 Attempt: conditioning/induction on coordinates
Splitting `V_n=V_{n−1}×C7` and conditioning on the last coordinate gives
`m_n ≥ m_{n−1}∑_u μ_u²` (phase 0 marginal collision bound) and conditional laws
`P_u` with energy `P_u^TW'P_u≥m_{n−1}`. Summing `H(P_u)` is not controlled below by
the EOH of `n−1` (conditionals are not global minimizers), and the overlap decomposes
as `a=B+a'` with `B∈{0,1}` for the last coordinate; no inductive inequality relating
`Δ_n` and `Λ_n` was closed. This remains the most concrete open route alongside §3.1:
a "conditional EOH" for arbitrary feasible conditional laws with energy e≥m_{n−1} and
a marginal-collision correction could be attempted in a future phase.

### 3.6 Attempt: global outside-support cuts
Global minimality is copositivity `Q=W−m11^T∈COP`. The one-outside-state cuts of
`W6_C1 §4.2` were not resummed into an entropy/overlap inequality. The n=2 certified
global crystal points show that any all-n proof must allow the crystal branch with
ratio ≈0.30; combining the global cut with the entropy cap remains open.

## 4. What changed vs phase 0 (for the lead's OBJECT/CALIBRATION/BLOCKER/LEDGER)

* **Interval is not enlargable.** Add the certified-global n=2 crystal counterexample
  at `s=0.70..0.95` (ratio 0.30190..0.30952<0.45). This does NOT refute EOH on the
  stated `[14/25,3/5]`; it refutes any claim that the interval can be extended to
  `s≥0.70`, and shows why the stated upper endpoint 0.6 is sensible. The n=2 exact
  strict-local branches cross .45 at `s≈0.612057`; the phase transition is at
  `s1*=(√5−1)/2≈0.618034` (ratio .432884).
* **Sharp constant.** On the stated window the worst tested ratio is 0.452159
  (n=3 p*, s=.6), then 0.468871 (n=2, s=.6), 0.481214 (n=1 grid). `c=9/20=0.45`
  is 0.48% below the worst lab value; if p* is global, `c` cannot exceed 0.452159;
  on n=1/n=2 candidates alone the best possible c is 0.468871.
* **n=3 extra KKT candidates** at s=.56/.57 lower the known m record at those s
  (supports 105/99) and still pass EOH with ratios 0.56632/0.51018.
* **n=4 numeric best remains p2⊗p2** (ratios .50363/.46887); no global certificate.
* **Missing lemma remains one:** M-EOH* on `[14/25,3/5]` with `Λ>0` (noncrystal) and
  `Δ≥(9/20)√Λ` for all n and all global minimizers.

## 5. The single missing all-n lemma / falsifier (phase-1 form)

**M-EOH\*.** For every `n≥1`, every `s∈[14/25,3/5]` and every global minimizer
`p∈Argmin_n(s)`:
\[
  \Lambda_n(s;p)>0\qquad\text{and}\qquad
  \Delta_n(s;p)\ \ge\ \frac{9}{20}\,\Lambda_n(s;p)^{1/2}.
\]
(Crystal branch `Λ=0` is allowed only in the exact uniform-maximum-code case; it is
realized by C5 even powers and is excluded from the stated interval by the `Λ>0`
clause. Any `c>0, α<1` on an interval gives the same gap via `F_s` and R30-1.)

If M-EOH* is proved, the `x0` floor and conditional bound of phase 0 follow
(`x0(0.6)=0.004749439`, conditional `Θ≤3.3165802608`); **these are conditional only
and are not asserted here.** The smallest open/testable n is n=3 at `s∈[14/25,3/5)`
(n=3 checked numerically at .56-.59 and exactly at p* .60; p* global optimality
open), and n=4 at s=.6 (best p2⊗p2; no global certificate). Falsifier: a verified
global minimizer with `Λ>0` and `Δ<0.45√Λ` inside the window — none found; or an
exact uniform-code minimizer at s∈[14/25,3/5] (none found; at s=.6 m_n<1/α_n n=1,2,3).

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| EOH(0.45,1/2) on stated window at exact/lab points | candidate; all tested pass; no proof | `outputs/phase1_explore.json`, `outputs/n3_refine.json`, `outputs/n4_deeper.json` |
| EOH(0.45,1/2) fails at certified-GLOBAL n=2 crystal `s=.70..95` | **refuted outside stated window** (exact KKT + Stage-30 global cert) | `outputs/n2_crystal_exact.json`, `scripts/02_crystal_exact.py` |
| n=2 exact strict-local branch ratios: .61 .454047 pass; .612057 crossing .45; .618034 .432884 fail; .62 .432903 fail; .67 .36899 fail | exact KKT, global status per Stage-30 phase diagram (not certified here except s≥.70) | `outputs/n2_branches_exact.json`, `outputs/phase1_explore.json` |
| n=1 exact global EOH on all [u1,1] (grid min .481214) | exact phases + dense grid | phase-0 `n1_exact.json`, `eoh_grid.json`; `scripts/06_structural_lemmas.py` |
| n=3 new numerical KKT candidates at .56/.57 (supports 105/99) and ratios at .56-.60 | numeric strict-local KKT, not global | `outputs/n3_refine.json`, `scripts/04_n3_refine.py` |
| n=4 best candidate p2⊗p2 at .56/.60; random/nonproduct did not beat it | numeric, no global certificate | `outputs/n4_deeper.json`, `scripts/06_n4_deeper.py` |
| `Δ_n≥−ln q_x/n≥Λ_n/n` all KKT | proved all n + exact checks | `outputs/phase1_lemmas.json`, §3.1 |
| tensorization stability of EOH | proved algebra | §3.1, `outputs/phase1_lemmas.json` |
| Rényi-2-only route insufficient for c=.45; best KKT Rényi ratio .177740 | exact arithmetic over listed points | `outputs/qx_renyi.json`, `scripts/05_qx_renyi.py` |
| cap-defect entropy too weak; KKT/local cannot prove c=.45 (S62/S65) | proved bound + exact counterexamples | phase 0 + §3.3-3.4 |
| M-EOH* on `[14/25,3/5]` | **OPEN** | §5 |
| corridor | unchanged; no finite/conditional Θ claim | — |

## 7. Artifacts and reproduction

Run in this member directory with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
Reads only phase-0 member outputs and read-only campaign files; writes only this directory.

* `scripts/01_phase1_explore.py` → `outputs/phase1_explore.json` (n=2 FISTA branch map, n=3 continuation, n=4 first search) ~13 s
* `scripts/02_crystal_exact.py` → `outputs/n2_crystal_exact.json` (exact n=2 `9K1+K4` support13 at s=.70-.95)
* `scripts/03_n2_branches_exact.py` → `outputs/n2_branches_exact.json` (exact n=2 phases 2-4 at .61-.67)
* `scripts/04_n3_refine.py` → `outputs/n3_refine.json` (n=3 refined FISTA+active-set at .56-.60; ~60-120 s)
* `scripts/05_qx_renyi.py` → `outputs/qx_renyi.json` (q_x and Rényi-only ratios; includes S62/S65)
* `scripts/06_n4_deeper.py` → `outputs/n4_deeper.json`, `outputs/n4_deeper.log` (deeper n=4 search; ~100 s)
* `scripts/07_phase1_lemmas.py` → `outputs/phase1_lemmas.json` (linear/Rényi checks + tensor-product candidates)

**Read-only inputs:** `runs/phase1/pod_e_entropy/PHASE1_BRIEF.md`;
`PHASE0_SYNTHESIS.md`; phase-0 `members/c7-e-w4/outputs/*.json`; Stage-30
`S30_1_COUPLING_LAMBDA.md` and `s30_1_receipts.json`; W6_C1 supports for S62/S65;
`memory/ARCHIVE_INDEX.sqlite` prior-art queries (no EOH-type prior).

*No corridor move, no admission, no commit.*
