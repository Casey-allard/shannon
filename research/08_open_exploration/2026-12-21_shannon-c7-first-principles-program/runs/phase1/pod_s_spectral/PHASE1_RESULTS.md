# Pod S — PHASE 1 RESULTS (task-55, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:** only
`runs/phase1/pod_s_spectral/`. **Status:** Phase-1 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no unproved all-`n`
bound is claimed. Phase-0 inputs were read-only.

**Focus:** decide whether the Phase-0 candidate `F_2`, the Fekete closure of the
level-2 Lasserre / degree-4 SOS bound `ρ_2`, is a valid spectral point; test/prove/
refute H2 (cohomomorphism monotonicity) and H3 (constant-`C` submultiplicativity);
assess whether `liminf_n ρ_2(C7^{⊠n})^{1/n} < θ(C7)` is plausible; if not, seek a
different concrete closure/spectral point from a locally defined monotone `ρ`.

---

## 1. Bottom line (six bullets)

1. **H2 is PROVED for all finite graphs** (w1): with the correct cohomomorphism
   order `G ≤_c H ⇔ hom(Ḡ→H̄)`, `ρ_2(G) ≤ ρ_2(H)`. The proof is a degree-4
   pseudo-distribution pushforward along `φ: Ḡ→H̄` (fibers are cliques in `G`,
   `F_h=Σ_{g∈φ^{-1}(h)}x_g`; `ν(U)=μ(∏_{h∈U}F_h)`, moment matrix `B M_μ B^T≽0`,
   objective preserved).
2. **`ρ_2` is SUPERmultiplicative: `ρ_2(G⊠H) ≥ ρ_2(G)ρ_2(H)`** (proved independently
   by lead, w1, w2; product pseudo-distribution; moment matrix is a Gram/Hadamard
   product). Strict at `C5`: `ρ_2(C5²)=5 > 4 = ρ_2(C5)²`. Consequently
   `a_n=ρ_2(C7^{⊠n})^{1/n}` is nondecreasing; `F_2(G)=lim_n a_n=sup_n a_n ≥ Θ(G)`
   exists by supermultiplicative Fekete and is **not** a spectral point in
   Zuiddam's sense (submultiplicative/exact multiplicativity is the opposite
   inequality).
3. **H3 (constant-`C` submultiplicativity, the upper inequality) is OPEN; `C=1`
   is FALSE; `C≥5/4` is forced exactly by `C5²`.** Ratios
   `R(G,H)=ρ_2(G⊠H)/(ρ_2(G)ρ_2(H))` observed: `R(C5,C5)=5/4=1.25` (exact),
   `R(C5,C7)=7/6≈1.1667`, `R(C7,C7)∈[10/9, θ²/9=1.2229]`, `R=1` on all pairs of
   graphs ≤4 vertices and `R(C5²,C5²)=1`. Observed `sup R=1.25`; no unbounded
   sequence found; no proof of a finite `C` either. H3 is not needed for
   validity of a `liminf` upper bound, and is not enough by itself to force a
   strict drop (`C≥5/4` makes all finite-level recorded data insufficient).
4. **`liminf_n ρ_2(C7^{⊠n})^{1/n} < θ(C7)` is NOT plausible.** `ρ_2` is the
   Stage-41 plain/signed level-2 Lasserre bound (`ρ_2≤θ`). Certified values:
   `ρ_2(C7)=3`, `ρ_2(C7²)∈[10.006281876,10.014761949]`,
   `ρ_2(C7³)∈[34.052169405,34.113846976]`,
   `ρ_2(C7⁴)∈[114.955024,116.705994]` (Stage-41 signed brackets).
   Roots `a_1=3`, `a_2∈[3.16327,3.16461]`, `a_3∈[3.24127,3.24322]`,
   `a_4∈[3.27440,3.28680]`; normalized `a_n/θ = .9043,.9537,.9773,.9888`;
   deficits `θ−a_n = .31767,.15373,.07542,.03707` halve each step (ratios
   .484,.491,.491); Aitken on the last three overshoots (`3.318089`); geometric
   fit ratio `.4993`. Every finite datum points to `a_n ↑ θ` from below.
   (Bucket-27's fixed-level θ-tightness theorem is stated for the weaker
   Terwilliger 3-point hierarchy, not directly for the stronger `ρ_2`; w3 flags
   that an extra lift would be needed. The empirical evidence is none the less
   strongly θ-tight.)
5. **Alternative closures: no survivor (w4).** Established closure-theory
   obstructions: `F_liminf` validity for any `ρ≥α`; relative-gap criterion
   (strict `<θ` requires an *exponential absolute deficit* `ρ(C7^n)≤(cθ)^n`
   infinitely often; `ρ/θ^n→1` gives `F=θ`); finite-min of θ-tight closures is
   θ-tight; local redundancy (on `C7^n`, `n≥2`, uniform theta optimizer density
   `(θ/7)^n<1/3` and `(2θ/7)^n<1`, so odd-cycle and clique cuts are redundant
   for invariant convex relaxations between STAB and TH). New concrete
   relaxation `ρ_OC` (odd-cycle-closed theta body) is exactly θ-tight
   (`ρ_OC(C7^n)=θ^n` for `n≥2`); `ρ_clq` equals θ on tested graphs; hybrid with
   `H_f` passes G27≤7 but closure is θ. VSC recomputed: `VSC(C7²)=10.936722073`,
   `VSC(C7³)=36.512219220` (prior SCS); roots `3, 3.30707, 3.31751`; relative
   gaps shrink 46×; no exponential absolute deficit; evidence θ-tight. This is
   the least-bad finite-level object only, not a proof of a strict closure.
6. **Exact calibration/verification (w5):** exact rational primal/dual
   certificates `ρ_2(C5)=2`, `ρ_2(C7)=3`; exact sandwich `ρ_2(C5²)=5`
   (`α=5≤ρ_2≤θ=5`); `ρ_2(G27)=6.000000000003≈α=6` (≤7 gate passes strongly,
   beats fractional Haemers 7); `ρ_2(C5⊠C7)∈[7,7.418529]` (α=7 exact, θ=√5·θ7);
   `ρ_2(K_n)=1`, `ρ_2(K̄_n)=n`; independent evaluator + tolerance rules
   (solver values below exact α are noise; use `tol≥1e-4` or exact certs).
   Phase-0 anchors rechecked, no discrepancies.

---

## 2. The candidate F_2: precise status

**Definition.** `ρ_2(G)=max{Σ_v μ_v : M≽0, μ_∅=1, M_{S,T}=μ(S∪T), μ(U)=0 if U
contains an edge}` over independent `S,T` with `|S|,|T|≤2`. `F_2(G)=lim_n
ρ_2(G^{⊠n})^{1/n}`.

**Equalities/identification.** `ρ_2 = las_2` (Lasserre level 2); `ρ_2` = Stage-41
`Las_2^{signed}` because `M_{S,S}=μ(S)≥0` is automatic from `M≽0`, so the
`signed` nonnegativity constraints are redundant; `Las_2^+` adds `μ_{3,4}≥0`
and is slightly tighter. `α≤ρ_2≤ρ_1=θ` (level nesting; level 1 is the theta
SDP). Hence `F_2(C7)≤θ(C7)` always.

**Laws (Phase-1 verdict table).**

| Law | Status |
| --- | --- |
| Validity `ρ_2≥α`, normalization `ρ_2(K1)=1, ρ_2(K_n)=1, ρ_2(K̄_n)=n` | standard/proved; exact/numeric calibrated |
| **H2 cohomomorphism monotone** `G≤_c H ⇒ ρ_2(G)≤ρ_2(H)` | **PROVED (w1)**; exhaustive 28,594 pairs n≤6, 0 violations; 58 structured pairs up to n=10, 0; no graph with `ρ_2>α` found up to n≤15 named/random n≤10 |
| **Supermultiplicativity** `ρ_2(G⊠H)≥ρ_2(G)ρ_2(H)` | **PROVED** (lead/w1/w2); strict exact at C5 (`5/4`) |
| **H3 bounded submultiplicativity** `ρ_2(G⊠H)≤Cρ_2(G)ρ_2(H)` | **OPEN**; C=1 false; C≥5/4; observed sup R=1.25; d=θ/ρ_2 not evidently bounded (G27 1.5; Mycielski complements/Paley up to 1.374) |
| Induced-subgraph monotonicity | proved (zero extension) |
| Plain homomorphism monotonicity | false non-surjectively (`K1→K̄2`, same as α); true on 7 surjective tested pairs only |
| `F_2` limit existence | **PROVED** by supermultiplicative Fekete: `a_n` nondecreasing and `≤θ`, so `F_2=sup a_n∈[Θ,θ]` exists |
| `F_2` a spectral point | **NO** as proved: needs exact strong-product multiplicativity/additivity; `F_2` is only supermultiplicative; no H3-based finite-level handle |
| Evaluation target `F_2(C7)<θ` | **NOT plausible / not proved**; data `a_n↑θ`; no strict drop; would need an exponential absolute deficit |

**Exact forced constant for H3.** `C≥ρ_2(C5²)/(ρ_2(C5))²=5/4=1.25`
(`ρ_2(C5)=2`, `ρ_2(C5²)=5`). With `C=5/4`, `n=1` gives `3C=3.75>θ`; recorded
level-2 `+` n=4 root `3.272087` gives `(5/4)^{1/4}·3.272087=3.4598>θ`; finite
thresholds needed: n=4 root `<3.137656`, n=8 `<3.226406`, n=10 `<3.244455`.
Only true asymptotic control could work.

**Asymptotic data.**

| n | exact α(C7^n) | certified ρ_2(C7^n) bracket (plain=signed) | a_n=ρ^{1/n} bracket | a_n/θ |
| --- | --- | --- | --- | --- |
| 1 | 3 | 3 (exact rational) | 3 | .90425 |
| 2 | 10 | [10.006281876, 10.014761949] | [3.1632708, 3.1646109] | .95366 |
| 3 | 33 (recorded) | [34.052169405, 34.113846976] | [3.2412679, 3.2432237] | .97727 |
| 4 | 108..114 (Lean/Tier II) | [114.955024, 116.705994] | [3.2744019, 3.2868001] | .98883 |

`θ(C7)=3.3176672073940954`; `θ²=11.006915699018139`;
`θ(C5)²=5`. Comparisons at n=2: `ρ_2(C7²)≈10.01 < θ_3(C7²)=10.259283 <
VSC(C7²)=10.936722 < θ²=11.006916`. `Las_2^+` n=4 recorded later values bracket
lower around [114.63?]; the signed bracket above is the certified Stage-41
unconditional data used by w3.

**Falsifier/obstruction for a strict drop.** Prove `∃c<1, ∀n≥N:
ρ_2(C7^n)≤(cθ)^n` (exponential absolute deficit). Equivalently refute the
observed geometric halving of `θ−a_n`. Evidence: halving with ratio 0.49
predicts `a_∞=θ`; a hypothetical `L<θ` would require an abrupt change.

---

## 3. Proof sketches / new theorems (Phase 1)

### 3.1 H2 theorem (w1; independent review w5)
Let `φ: V(Ḡ)→V(H̄)` be a graph homomorphism (`G≤_c H`). Fibers
`φ^{-1}(h)` are cliques in `G`: if two distinct `g,g'` in the same fiber were
non-adjacent in `G`, then `gg'` would be an edge of `Ḡ` mapped to a loop at `h`,
impossible. Moreover, for an edge `hh'` of `H`, every `g∈φ^{-1}(h)` and
`g'∈φ^{-1}(h')` is adjacent in `G` (otherwise `gg'∈E(Ḡ)` would map to the
non-edge `hh'` of `H̄`). In the quotient algebra of `G`
(`x_g²=x_g`, `x_g x_{g'}=0` on `E(G)`), set `F_h=Σ_{g∈φ^{-1}(h)} x_g`. Then
`F_h²=F_h` (fibers cliques in `G`, cross terms vanish) and `F_h F_{h'}=0` for
`hh'∈E(H)`. For a feasible degree-4 moment vector `μ` on `G`, define
`ν(U)=μ(∏_{h∈U} F_h)` for `|U|≤4`. The moment matrix of `ν` is `B M_μ B^T≽0`
(`B` the linear substitution matrix), and
`Σ_h ν({h})=μ(Σ_h F_h)=μ(Σ_g x_g)`, so `ρ_2(H)≥ρ_2(G)`. ∎
Numerical checks: `C5→C7` injective and `C7bar→C5` non-injective pushforwards:
objective preserved, `min eig M_ν≈−3e-10`.

### 3.2 Supermultiplicativity theorem (lead; independently w1/w2)
For feasible `μ` on `G`, `ν` on `H`, extend both by zero moments on
edge-containing subsets; extended moment matrices `\tilde M^μ,\tilde M^ν` are
PSD (zero rows/cols). Write Gram factorizations
`\tilde M^μ_{S,T}=⟨g_S,g_T⟩`, `\tilde M^ν_{A,B}=⟨h_A,h_B⟩`. For independent
cells `S⊆V(G)×V(H)`, `|S|≤2`, define `z_S=g_{π_G(S)}⊗h_{π_H(S)}`. Then
`⟨z_S,z_T⟩=μ(π_G(S∪T))ν(π_H(S∪T))=:ρ(S∪T)`, so the moment matrix of `ρ` is
Gram/PSD, `ρ(U)=0` for edge-containing `U` (strong-product edges kill one
projection), and `Σ_{(u,v)}ρ({(u,v)})=ρ_2(G)ρ_2(H)`. ∎
Numerically checked on `(P3,P4),(P4,P4),(C5,P3)`, and C5² via product objective;
exact strictness `ρ_2(C5²)=5>4`.

### 3.3 Closure-theory results (w4)
- Any `ρ≥α`: `F_liminf(G)=liminf ρ(G^{⊠n})^{1/n}≥Θ(G)` is a valid all-`n`
  upper bound; H2/H3 not needed for validity.
- Relative-gap criterion: if `ρ≤f` with `f` multiplicative, `f(C7)=θ`, then
  `F_liminf(C7)=θ·liminf_n r_n^{1/n}`, `r_n=ρ(C7^n)/θ^n∈(0,1]`; strict `<θ`
  iff `r_n≤c^n` infinitely often for some `c<1` (exponential absolute deficit);
  `r_n→1` (even subexponential deficit) gives `F=θ`.
- Finite-min theorem: a finite pointwise minimum of θ-tight closures is
  θ-tight.
- Local redundancy: for `C7^n`, `n≥2`, the uniform theta optimizer density
  `(θ/7)^n≤(θ/7)²<1/3` (using exact `θ<10/3` from `t³+7t²−49t+49`), so every
  odd-cycle inequality `x(C)≤(|C|−1)/2` and clique inequality `x(K)≤1` holds
  automatically on invariant convex relaxations `STAB⊆R⊆TH` attaining θ^n; same
  for C5^n via `(√5/5)²=1/5<1/3`. Cuts bite only at n=1.

---

## 4. Alternative closures / spectral-point search (w4, lead)

| Object | Definition | Values / outcome | Verdict |
| --- | --- | --- | --- |
| `ρ_OC` odd-cycle-closed theta body | `max{Σx: x∈TH(G), x(C)≤(|C|−1)/2 ∀ odd cycles C}` | C5=2, C7=3, C7^n=θ^n for n≥2, G27=9 | exact θ-tight; KILLED |
| `ρ_clq` clique-closed theta body | add clique inequalities `x(C)≤1` | equals θ on C5,C7,C5²,C7²,G27 | KILLED |
| hybrid `min(ρ_OC,H_f)` | G27-repaired min | G27≤7, C5=2,C7=3,C5²=5,C7²=θ² | closure still θ; KILLED |
| `ρ_min=min(θ, ρ_clq, ρ_OC, ρ_2, VSC, H_f)` | pointwise min | C5=2,C7=3,C7²≤10.9367,C7³≤36.5122,G27≤7 | finite-min theorem; no new engine |
| `F_VSC` closure of variable-split closure | VSC from theta, finite-level roots 3,3.30707,3.31751 | rel gaps .09575,.006377,.0001387 shrink 46×; no exp deficit | least-bad finite-level, evidence θ-tight; no proof |
| fixed-level Lasserre-k closures `F_{ρ_k}` | `ρ_k` level-k | prior Bucket-27 fixed-level θ-tightness (Terwilliger); w3 flags scope; data `a_n↑θ` | KILLED as strict engine |

No new locally defined monotone `ρ` with a plausible strict closure was found;
VSC remains the only object with genuine finite-level drops below θ^n and is
evidence-θ-tight. Recommendation: do not pursue `ρ_OC`, `ρ_clq`, fixed-level
closures, or finite minima further.

---

## 5. Exact calibration / verification summary (w5, w1, w2, w3)

- **Exact rational certificates:** `ρ_2(C5)=2` (primal indicator `{0,2}`, dual
  exact rational PSD 11×11); `ρ_2(C7)=3` (primal `{0,2,4}`, dual exact rational
  PSD 22×22); `ρ_2(C5²)=5` exact sandwich (`α=5` code `{(t,2t)}` and
  `5≤ρ_2≤θ(C5)²=5`). `ρ_2(K_n)=1`, `ρ_2(K̄_n)=n` analytic.
- **Values:** `ρ_2(G27)=6.000000000003≈α=6` (θ=9; passes ≤7 quality gate and
  beats fractional Haemers 7); `ρ_2(C5⊠C7)∈[7,7.418529]` (α=7 exact MILP;
  θ=7.418529); `ρ_2(KG(n,2))=α` n=5,6,7; Mycielski complements `ρ_2=2=α` while
  θ grows (d 1.118→1.319); Paley d≤1.374; all 208 graphs n≤6 have `ρ_2=α`;
  random n=7..10 none with gap.
- **Tolerance rules:** raw SDP values can be slightly below exact α (SCS/C5²
  `4.9999999`, C5×C7 `6.9999973`, K1,5 `4.999949`); such values are numerical
  noise, never genuine H2 counterexamples or lower witnesses; use
  `tol≥1e-4` or exact rational certificates; two-solver checks CLARABEL/SCS.
- **Direction correction:** correct cohom order is `G≤_c H ⇔ hom(Ḡ→H̄)` (then
  `α(G)≤α(H)`, `ρ_2(G)≤ρ_2(H)`). The Phase-1 assignment parenthetical
  `hom(Hbar→Gbar)` was reversed; w2's Phase-0 README line 12 also had the
  inconsistent direction. Under the literal reversed order `C7→C5` would be a
  spurious counterexample; all ordered pairs are covered in w1's enumeration.
  w5 also notes the lead `h2_n6` pair count 13,556 vs w1 28,594 reflects
  injective-only hom search in `lead/scripts/h2_small.py`; non-injective
  cohomomorphisms are allowed and were covered by w1.
- **Phase-0 anchors rechecked** (w5): no discrepancies: `θ(C5)=√5`,
  `θ(C7)=3.3176672073940954…`, `α(C5^n)=2,5,10,25` n=1..4,
  `α(C7)=3`, `α(C7²)=10` exact, `α(C7³)=33` cited, G27 SRG(27,10,1,5),
  α=6, rank_Q(I−A)=7, θ=9 exact.

---

## 6. Open blockers after Phase 1 (see `BLOCKER.md`)

1. **H3 / bounded ratio:** prove `∃C` with `ρ_2(G⊠H)≤Cρ_2(G)ρ_2(H)` (needs
   `C≥5/4`; observed sup 1.25), or exhibit unbounded `R`. Equivalent to
   `d(G)=θ(G)/ρ_2(G)` bounded? (`R≤d(G)d(H)`; d not evidently bounded.)
   Not needed for `F_liminf` validity.
2. **Strict rate question:** prove `liminf_n ρ_2(C7^{⊠n})^{1/n}<θ` (exponential
   absolute deficit) or prove the limit equals θ. Current evidence says θ.
3. **Alternative closure:** only VSC retains finite-level strict drops; needs
   `VSC(C7^n)≤(cθ)^n` infinitely often or a proof that ratio→1. No new
   spectral point found.
4. Phase-0 weighted-C5 reduction audit remains (not addressed this phase).

**No unproved all-n claim is promoted to a Θ(C7) bound.**
