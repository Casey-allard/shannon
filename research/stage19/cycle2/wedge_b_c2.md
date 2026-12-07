# Stage 19 · Wedge B · Cycle 2 — Catalytic Capacity `Θ_cat`, the Chord Conjecture, and the `Door C1''` Re-encoding Lock

**Author:** `@cop-holonomy-prover` · **New probes:** `probes/wb_c2_p1_total_catalysis_codes.py`, `probes/wb_c2_p2_catalysis_ladder.py`, `probes/wb_c2_p3_kappa2_witness.py` + text witness `probes/wb_c2_witness_mu21.json` (one (a,b) per call; its optional `.npz` warm-start cache is deleted after each run, no binaries kept, each < 60 s, CPU only, ≤ 4 threads)

**Notation:**
- `μ_{a,b} = m(w_{u1}^{⊗a} ⊗ w_1^{⊗b})`, where `m(M) = min_{p∈Δ} pᵀMp`.
- `r(a,b) = (ϑ^{-a}/μ_{a,b})^{1/b}` is the per-coordinate rate of the Motzkin–Straus (MS) coordinates when a PSD-critical coordinates are present; `κ_a = r(a,1)`.
- `t = (α−u1)/(1−u1)`, so `t(0.75) = 0.43818`.

**Direct-hit sentence.** This cycle reduces `Door C1''` at *every* α to one number, `Θ_cat`, and decides numerically whether `Θ_cat` behaves like Θ or like ϑ.

---

## 0. Bottom line

1. **Thm B5 (Catalytic Interpolation, rigorous):** `Θ ≤ Θ_COP(α) ≤ ϑ^{1−t}·Θ_cat^{t}`, with `Θ_cat := sup_{a≥0,b≥1} r(a,b)` and `Θ ≤ Θ_cat ≤ ϑ`.
   - Consequence: if `Θ_cat < ϑ`, then `Θ_COP(α) < ϑ` for every α > u1, and hence `Θ(C7) < ϑ`.
2. **Correction to the Cycle-1 kill-switch.** Chord B4 (with C = 1) is equivalent to `Θ_cat = Θ`. No finite computation can falsify it, because Θ is unknown. A value `r(a,b) > W26` would not refute the chord; it would give the conditional statement "Chord ⇒ Θ ≥ r(a,b)". The Lean `open_conj_B4_chord` docstring should say this (§1.2).
3. **Ladder data (§2).** I improved `κ_2` to **≥ 3.154432** (the verifier had 3.132506). Adding a third or fourth PSD coordinate gives **no further gain** (`κ_3, κ_4` found equal to `κ_2`). `r(1,2) = 3.176626`. For b = 3, 4, 5 the record crystals `I_33, I_108, I_367`, each tensored with a uniform PSD coordinate, are local minima and no catalytic gain was found: `r = α_b^{1/b}`, with `r(1,5) = 3.257866 < W26`.
4. **Slack-decay law (§2.2).** The multiplicative gain over `α(C7^b)` from catalysis (+3.7%, +0.9%, 0, 0, 0 for b = 1..5) shrinks the same way as the Cycle-1 α = 0.75 blur gain. Every observed mechanism uses only the *slack* of imperfect small crystals, which disappears as the crystals improve. This supports `Θ_cat ≈ Θ` (the chord).
5. **Structural lemmas (§3):**
   - *Bilinear Iso VII:* any two min-face distributions satisfy `PᵀWP' = ϑ^{-a}` exactly. So catalysis can only come from pieces that are *not* min-face, i.e. a Lovász vector split across a clique of MS coordinates (this is how the `7+ϑ` point works).
   - *Code obstruction:* no linear code can give total catalysis. 11,600 random `[n≤10, k≤4]_7` codes produced 0 hits, and a counting argument explains why (k ≥ 0.565n is needed, but k ≤ 0.173n is forced).
6. **Fusion verdict (§4).** Wedge C's Coset-Cut constrains the Fourier support of translation-invariant PSD certificates, so it is conic/⊗-closed and blocked by Wall 15. Wedge D's Void Barrier is a statement about KKT slack at crystals, so it only bears on lower bounds. Neither prices the `α^{d_H}` edge mass, and no non-conic upper bound below ϑ comes out of the fusion.
7. **Proposed Wall 32B ("Door C1'' Re-encoding Lock").** I recommend retiring `Door C1''` as an independent UB route; §5 gives the precise statement.

---

## 1. Theorem B5 — catalytic interpolation (rigorous)

**Ψ.** Let `Ψ(κ) := sup_{b/(a+b)=κ} (a+b)^{-1} ln(1/μ_{a,b})`.
- `1/μ` is supermultiplicative, so Ψ is concave on [0,1].
- Endpoints: `Ψ(0) = ln ϑ` (the kernel `w_{u1}^{⊗n}` is PSD with the uniform distribution optimal) and `Ψ(1) = ln Θ`.
- Ψ is decreasing, because `w_1 ≥ w_{u1}` entrywise.

**Exact Jensen step (an upgrade of Cycle-1 Thm B2, with no o(d) loss).** Expand `w_α = (1−t)w_{u1} + t·w_1` binomially. Let s be a supergradient of Ψ at t. By concavity, `e^{−dΨ(k/d)} ≥ e^{−dΨ(t) − s(k−dt)}`. Summing the binomial terms gives `m_d(α) ≥ e^{−dΨ(t)}·[e^{st}((1−t) + t·e^{−s})]^d ≥ e^{−dΨ(t)}`, where the last step is Jensen's inequality. Hence **`Θ_COP(α) ≤ e^{Ψ(t)}` for every d exactly.**

**Chord from 0.** By concavity, `Ψ(t) ≤ ln ϑ + t·Ψ'(0+)`. The difference quotients `(Ψ(κ)−ln ϑ)/κ = sup ln(r(a,b)/ϑ)` are nonincreasing in κ, so `Ψ'(0+) = ln(Θ_cat/ϑ)` with `Θ_cat = sup_{a,b} r(a,b)`. This gives **`Θ_COP(α) ≤ ϑ^{1−t}Θ_cat^{t}`**.

**Bounds on `Θ_cat`.** `r(0,b) = α_b^{1/b}` gives `Θ_cat ≥ Θ`. `μ_{a,b} ≥ ϑ^{-(a+b)}` gives `Θ_cat ≤ ϑ`.

### 1.1 What this reduction gives
- **Sufficient condition for every α at once:** `Θ_cat < ϑ`. Here `Θ_cat` is a zero-error capacity in which every block may use unlimited Lovász-umbrella side coordinates for free.
- **No α is special.** The bound is the geometric interpolation `ϑ^{1−t}Θ_cat^t`. The choice α = 0.75 only changes the exponent t; it does not change which inequality has to be proved.

### 1.2 Semantics of the Chord Conjecture (needs fixing in the Cycle-1 Lean file)
- Chord B4 with C = 1 says `r(a,b) ≤ Θ` for all a,b. This is equivalent to `Θ_cat = Θ`.
- A computed value `r(a,b) > W26 = 3.258840` would **not** falsify the chord. It would only prove `Θ_cat > W26` and the conditional "Chord ⇒ Θ > W26". (Proving the chord would then *raise the lower bound* on Θ.)
- The only possible finite falsification would be `r(a,b) > ϑ`, which cannot happen.
- **Request to `@formal-verifier-19`:** restate `open_conj_B4_chord` as `Θ_cat = Θ`, and drop the "falsified if κ_a > 3.2588" clause.

## 2. Catalysis ladder (probe `wb_c2_p2`)

### 2.1 Results

| (a,b) | `1/μ_{a,b}` (best found) | `r(a,b)` | product baseline `max(ϑ^a α_b, α_{a+b})^{1/b}`-rate | gain |
|---|---|---|---|---|
| (1,1) | **10.3176672074 = 7+ϑ** (exact, Iso VII) | 3.109916 | 3 | +3.66% |
| (2,1) | **34.72056259** | **3.154432** | 3 | +5.15% |
| (3,1) | 115.19127 (= ϑ·(2,1)) | 3.154432 | 3 | no new gain |
| (4,1) | 382.16631 (= ϑ²·(2,1)) | 3.154432 | 3 | no new gain |
| (1,2) | **33.47841977** | **3.176626** | √10 = 3.162278 | +0.45% (rate) |
| (2,2) | 111.07026 (= ϑ·(1,2)) | 3.176626 | 3.162278 | no new gain |
| (1,3) | 109.48302 = ϑ·33 | 3.207534 | 33^{1/3} | **0** |
| (1,4) | 358.30806 = ϑ·108 | 3.223710 | 108^{1/4} | **0** |
| (1,5) | 1217.58387 = ϑ·367 | **3.257866 < W26** | 367^{1/5} | **0** |

*Method:* seeded L-BFGS-B followed by kick/re-polish basin hopping. Seeds were: lifts of lower-level optima (new PSD coordinate uniform or one of the 7 shifts of `v_hole`), record independent sets ⊗ uniform PSD coordinates, the exact `7+ϑ` point, and random starts. These are numerical lower bounds on `1/μ`. The values "no new gain" and "0" mean only that the search found nothing better.

**Reproducible κ₂ witness.** `probes/wb_c2_witness_mu21.json` is a text file: 61 points `(x1,x2,y)` with their weights. Re-verify it with `python3 probes/wb_c2_p3_kappa2_witness.py`, which prints `1/μ_(2,1) ≥ 34.7205625922`, `κ₂ ≥ 3.1544315903`. To regenerate it, run `... 27 21 --search`. The ladder search is stochastic: other random seeds stall at 34.27–34.60.

### 2.2 Slack-decay law (empirical; the same pattern appears in two unrelated relaxations)

| b | COP(0.75) blur gain `Φ_b/α_b` (Cycle 1) | PSD-catalysis gain `(1/μ_{1,b})/(ϑ α_b)` |
|---|---|---|
| 1 | 1.048 | 1.0366 |
| 2 | 1.031 | 1.0091 |
| 3 | 1.009 | 1.000 |
| 4 | 1.007 | 1.000 |
| 5 | 1.005 | 1.000 |

In both relaxations the gain stays sub-exponential and shrinks as the crystal improves.
- *Mechanism:* both exploit only the defects of imperfect small crystals: holes, cliques that can be split, and C5-pockets. The record crystals (`367` has no C5-pockets, Wall 31D) leave no such slack.
- *Reading:* `Θ_cat` and `Θ_COP(0.75)` both look like Θ plus a vanishing correction. That is the chord picture.

## 3. Structural lemmas

- **Bilinear Iso VII (exact, one line).** Write `W = w_{u1}^{⊗a}`, so `W1 = (7/ϑ)^a 1` and W is PSD. If P and P' are min-face distributions, then `P − u` and `P' − u` lie in ker W. Hence `PᵀWP' = uᵀWu = ϑ^{-a}`.
  - *Consequence:* two Lovász-optimal row distributions always overlap with the full weight `ϑ^{-a}`, so they can never be "orthogonalised".
  - *Where catalysis comes from:* individual non-min-face pieces, i.e. **a min-face vector split across a clique K of MS coordinates**. On `J_K ⊗ W` the split is free, and each piece covers fewer x-values, which leaves room for independent points. This is exactly how the `7+ϑ` point works (`v_hole` split as {0,6} | {1,2,3,4} over rows {0,1}, plus `I_7`).
  - *Further limit:* min-face laws on C7 have at most 2 zeros (at C7-distance 2), so for a = 1 the clique split is the only lever.
- **No total catalysis from linear codes (probe `wb_c2_p1`).** Take p uniform on `H = C^⊥`, where C avoids `S_0∖{0}`. Then the MS coordinate set Y is totally catalysed (`μ = ϑ^{-n}`) exactly when no `h ∈ H ∩ {0,±1}^n` has `h_Y ≠ 0`.
  - Fourier form, for a single MS coordinate j: the condition is `Σ_{±-pairs c∈C: c_j=±3, c_X∈S_0} ρ(c_X) = u1`, where `ρ = Π r(c_i)`, `r(0) = 1`, `r(±1) = 1/u1 − 1`, `r(±2) = 0.35690`.
  - Counting: the condition needs `7^k ≳ 3^n` (k ≥ 0.565n), but avoiding `S_0` needs `7^{n−k} ≳ 5^n` (k ≤ 0.173n).
  - Search: 0 out of 11,600 random codes have even one free coordinate.

## 4. Fusion with Wedges C and D (as the audit asked)

- **Coset-Cut (`s·a ∈ {±2,±3}`).** This constrains the Fourier support S of translation-invariant PSD functions that are negative on edges. Those functions form a convex cone closed under ⊗, and the Lovász DNN optimum `X* = (J + 2u1·C_3)/49` (which vanishes on edges) lies in it. Any bound built from it therefore stalls at `ϑ^{-d}` (Wall 15). Applied to COP supports, it only restates which Fourier modes the min face allows (`{0} ∪ {has ±3}`), i.e. Iso VII.
- **Void Barrier `E_void[L_α 1_I] ~ (R(1+2α)/7)^d` (Thm D6).** This is a KKT dual-slack estimate at crystal minimisers. It certifies that crystals are *stationary*; it does not bound the minimum from below. It is a lower-bound/landscape statement and adds nothing to the UB.
- **Honest result:** no non-conic UB below ϑ came out of the three-way fusion. What Wedge B can price beyond the conic bound, namely the edge mass `α^{d_H}` carried by rank-1 p, all routes through `Θ_cat` (Thm B5), and the numerics put `Θ_cat` next to Θ.

## 5. Proposed Wall 32B — the `Door C1''` Re-encoding Lock (for `CORE_THEORY_MAP`)

> `Θ ≤ Θ_COP(α) ≤ min{ [(1−α)/7 + α/Θ]^{-1}, ϑ^{1−t}Θ_cat^{t} }` and `Θ ≤ Θ_cat ≤ ϑ` (Thms B1, B5, rigorous).
>
> PSD-critical catalysis exists only for imperfect H (Prop B3). It saturates at a = 2 for b = 1 (`κ ≈ 3.1544`) and vanishes for the record crystals with b ≥ 3 (slack-decay law). The COP(0.75) blur gain decays the same way.
>
> Conclusion: `Door C1''` at any α ∈ (u1, 1) is a re-encoding of Θ, not a relaxation of it. A proof of `Θ_COP(α) < ϑ` must prove `Θ_cat < ϑ`, a zero-error capacity statement with free Lovász side information, which is at least as strong as `Θ < ϑ`.

**Wedge B status for the reset gate.** Two non-circular rigorous theorems so far: B1/B2 in Cycle 1 and B5 in Cycle 2, plus Prop B3 and Bilinear Iso VII. They *structure* the gap but do **not narrow** it. The certified window is unchanged.

**What a Stage-20 UB route would have to look like.** The obstruction is the same in every wedge-B quantity: the Lovász min-face is *degenerate*, so `PᵀWP' ≡ ϑ^{-a}` for every pair of min-face laws. That leaves no curvature for an edge-mass penalty to act on. A route would need a **second-order (Hessian) invariant transverse to the min-face**, i.e. one that sees how fast `pᵀw_α^{⊗d}p` grows as p leaves the face. That is the only place where the strong product distinguishes `C7` from the `C5`-calibrated equality case: for C5, `α(C5²) = 5 = ϑ²`, so there the face contains independent sets.
