# Stage 19 · Wedge B · Cycle 1 — Deterministic `Door C1''` at `α = 0.75`

**Author:** `@cop-holonomy-prover` · **Probes:** `research/02_discovery_stages/stage19/probes/wb_c1_p{1,1b,2,2b,3}_*.py` (CPU only, each < 60 s, ≤ 4 threads)

**Object.** `w_s = I + s·A_{C7}`, `L_α^{(d)} = w_α^{⊗d}`, `m_d(α) = min_{p∈Δ(Z_7^d)} pᵀL_α^{(d)}p`,
`Θ_COP(α) = lim m_d^{-1/d} = sup_d m_d^{-1/d}` (Fekete: `m_{d+e} ≤ m_d m_e`). Sandwich: `Θ ≤ Θ_COP(α) ≤ ϑ`, α ∈ [u1, 1], u1 = 1/(2cos π/7).

**Direct-hit sentence.** If `Θ_COP(0.75) < ϑ` were proved, `Θ(C7) < ϑ` would follow. So this wedge is either a usable route or it has to be closed off as hard as the original problem. Cycle 1 shows which.

---

## 0. Bottom line (80/20)

1. **No climbing (two-sided probe):** at α = 0.75 the best values are d=6 **3.2412**, d=7 **3.2464**, d=8 **3.2443**. All are below the d=5 blurred-`I367` value **3.2612**. Non-brick random-greedy seeds reach only 3.13 (d=6) and 2.85 (d=7). The kill-switch (> 3.30) did not fire, so nothing goes to Wedge D.
2. **Anomaly A (the minimisers are just blurred independent sets):** the best `Φ_d^{1/d}` follows `α(C7^d)^{1/d}`, and the extra gain from blurring shrinks as d grows: `Φ_d/α_d = 1.031, 1.009, 1.007, 1.005` for d = 2..5. The headroom `ϑ − Θ_COP(0.75) ≥ 0.0565` is therefore almost exactly Θ's own gap (0.0588). At α = 0.75, `Door C1''` behaves like a smoothed copy of `Θ(C7)`, not a weaker problem.
3. **Two rigorous non-conic theorems (§2, §3)** tie `Θ_COP(α)` to Θ itself:
   - the **Erasure Sandwich**, which gives Lipschitz continuity at α = 1;
   - the **PSD-critical/Motzkin–Straus Binomial Interpolation**, which reduces `Door C1''` to a mixed capacity `Θ_mix(t)` with `t = (α−u1)/(1−u1)` (`t(0.75) = 0.43818`).
4. **New phenomenon: PSD-critical catalysis (§3).** Mixing in coordinates sitting exactly at the PSD threshold α = u1 raises Motzkin–Straus coordinates above `α(H)`, and does so **only for imperfect H**. For perfect H this is impossible (proved). Exact closed forms: `1/m(w_{u1}⊗w_1^{C7}) = 7 + ϑ`, i.e. per-coordinate factor `κ_1 = 1 + ϑ(C7^c) = 3.109916`, and `κ_2 ≥ 3.127718`. So far the data stay **below Θ** (the Chord Conjecture, §3.3).
5. **Kills (§4):** Wasserstein/OT induction is dead (one-line counterexample). The F200 lex-plus-powers result (EGH) cannot bound α or Θ. I also give a short reason why rank-1 `ppᵀ` cannot reproduce the Wall-15 DNN optimum.

---

## 1. Exact ground truth (probe `p1`, `p1b`: KKT-complementarity MILP, HiGHS)

Formulation: `Mp − s − m1 = 0`, `p_i ≤ m_ub·z_i`, `p_i ≤ m`, `s_i ≤ s_max(1−z_i)`, `z ∈ {0,1}`, minimise m.

- It is exact: every global minimiser of a standard quadratic program (StQP) is a KKT point, and every KKT point satisfies `pᵀMp = m`.
- The cuts `p_i ≤ (Mp)_i = m` are valid because M ≥ 0 and the diagonal is 1.

| instance | result |
|---|---|
| C7, d=1, α=.75 | `1/m = 22/7 = 3.142857` (2K1+P2), optimal |
| **C5 calibration**, d=2, α=.75 | **`1/m = 5.000000` exactly = ϑ(C5)²**, optimal (`C_5 = √5` gate passes) |
| C7, d=2, **α=.85** | **9K1+K4 globally optimal, certified**: `1/m = 9 + 4/(1+α)² = 10.168736` |
| C7, d=2, α=.75 | best found = 9K1+K4 = **10.306122** (rate 3.210315). The MILP dual bound stays at the conic `ϑ^{-2}` after 58 s, so this is **not certified** (MILP relaxation ≈ DNN level; that is itself a Wall-15 symptom) |
| C7, d=2, α=.65 | 9K1+K4 is **not** optimal (MILP finds 10.499455 > 10.469238): crystal melting reaches into `[0.65, 0.85]` already at d=2 |

## 2. Theorem B1 (Erasure Sandwich) — rigorous, non-conic

`w_α = (1−α)I + α(I+A)`, so `w_α^{⊗d} = Σ_T (1−α)^{|T^c|} α^{|T|} I_{T^c} ⊗ (I+A)^{⊗T}`.

Each term equals `Σ_z q_zᵀ(I+A_{C7^{⊠|T|}})q_z`, where q_z is the slice of p with coordinates in T^c fixed to z. Motzkin–Straus applied to each slice, followed by `CP(p_{T^c}) ≥ 7^{-|T^c|}` and `α_k ≤ Θ^k`, gives

> **`m_d(α) ≥ ((1−α)/7 + α/Θ)^d`, hence `Θ ≤ Θ_COP(α) ≤ [(1−α)/7 + α/Θ]^{-1}`.**

Consequences:
- `Θ_COP` is continuous at α = 1, with left slope ≥ `−Θ(1−Θ/7)`. Near 1 there is no jump that `Door C1''` could exploit.
- (`Θ_COP` is decreasing and lower-semicontinuous, so it is also right-continuous everywhere.)
- Physics reading: `pᵀLp` is the average Motzkin–Straus energy of the slices left after an **erasure channel** with erasure probability α.

## 3. Theorem B2 (Binomial PSD-critical/MS interpolation) + catalysis

Set `t = (α−u1)/(1−u1)`. Then `w_α = (1−t)·w_{u1} + t·w_1`, both terms entrywise ≥ 0, so

`m_d(α) ≥ Σ_k C(d,k)(1−t)^{d−k} t^k μ_{d−k,k}`, with `μ_{a,b} := m(w_{u1}^{⊗a} ⊗ w_1^{⊗b})`.

Define `Ψ(κ) = sup_{b/(a+b)=κ} (a+b)^{-1} ln(1/μ_{a,b})`. It is concave because `1/μ` is supermultiplicative, and it runs from `Ψ(0) = ln ϑ` down to `Ψ(1) = ln Θ`. Then

> **`Θ_COP(α) ≤ inf_κ exp(D(κ‖t) + Ψ(κ)) ≤ Θ_mix(t) := e^{Ψ(t)}`.**

`Door C1''` at α = 0.75 therefore follows from `Θ_mix(0.43818) < ϑ`. This is a mixed capacity of "spectral" coordinates (umbrella Gram matrix `w_{u1}`) and zero-error coordinates.

Vector form: `μ` = min over Gram vectors `V_y ∈ cone(Φ_x^{umbrella ⊗a})` of `Σ B_{yy'}⟨V_y, V_{y'}⟩`. This is **Motzkin–Straus over a cone**. The usual Motzkin–Straus pair-shifting argument breaks because `⟨V_y, D⟩` and `⟨V_{y'}, D⟩` can have opposite signs. That sign freedom is exactly what lets catalysis happen.

### 3.1 Prop B3 (no catalysis for perfect H) — proved
For **any** nonnegative A and any graph H: `m(A ⊗ (I+A_H)) ≥ m(A)/χ̄(H)`.

Proof: choose a clique partition `{Q_j}`. Then `I + A_H ≥ ⊕_j J_{Q_j}` entrywise, and `pᵀ(A⊗J_Q)p = r_Qᵀ A r_Q ≥ m(A)·mass(Q)²`. Cauchy–Schwarz over the cliques finishes it.

For perfect H, `χ̄ = α`, so the minimum is exactly `m(A)/α(H)`.

### 3.2 Probe `p2b` table: catalyst `A = w_{u1}^{C7}`, value `1/m(A ⊗ (I+A_H))`

| H | `1/m` | ϑ·α(H) | comment |
|---|---|---|---|
| K2, P3, P4, P5 | `ϑ·α(H)` exactly | — | perfect: no catalysis (Prop B3) |
| C5 | **7.000000** | 6.635 | equals `α(C7⊠C5) = 7` (brute force); purely a zero-error effect |
| C7 | **10.3176672074 = 7 + ϑ** | 9.953 | beats `α(C7²) = 10` by ϑ − 3 = 0.3177; this is a genuine spectral surplus |

- `κ_a := (1/μ_{a,1})/ϑ^a`: `κ_1 = 1 + ϑ(C7^c) = 3.109916` (exact closed form), `κ_2 ≥ 3.127718`, `κ_3 ≥ 3.127718` (seeded search only).
- The naive "harmonic interpolation" hypothesis `μ_{a,b} = ϑ^{-a}/α_b` is **false**. It already fails at (1,1), for the trivial reason `α_2 = 10 > 3ϑ`.
- Caveats: the unseeded random multistart in `p2` fails for (a,b) = (1,2), (2,2), returning values *above* the product point, so only the seeded `p2b` numbers count. `p1` runs several MILPs of ≤ 55 s each (about 270 s in total); `p1b` is a single run under 60 s.

### 3.3 Chord Conjecture B4 (falsifiable)
**Conjecture:** `1/μ_{a,b} ≤ C·ϑ^a Θ^b`, i.e. Ψ is linear, i.e. PSD-critical coordinates cannot push MS coordinates above Θ.

If true, then `Θ_COP(α) ≤ [(1−t)/ϑ + t/Θ]^{-1}`, so **`Θ_COP(α) < ϑ ⟺ Θ < ϑ` for every α ∈ (u1, 1]**. In that case `Door C1''` is an exact reformulation of the target and offers no relaxation dividend. Plugging in Θ = 3.2588 gives 3.2916 at α = 0.75, consistent with the empirical 3.2612.

**Kill-switch:** if `κ_a > 3.2588` for some a, PSD catalysis beats the Wave-26 rate, and Ψ is strictly above the chord.

## 4. Kills and explanations (one line each)

- **Wasserstein/OT induction (dead).** `pᵀL^{(d)}p = Σ μ_xμ_{x'} L^{(d−1)}_{xx'} ν_xᵀ w ν_{x'}`. Any OT relaxation `ν_xᵀwν_{x'} ≥ OT_w(ν_x, ν_{x'})` (product coupling ≥ optimal coupling) is exact on Dirac fibres but vanishes on spread fibres. Counterexample: uniform p, where the fibres can be shifted by 3 at cost 0. The resulting bound is ≤ `m_1·7^{-(d−1)}`, giving rate → 7 > ϑ.
- **F200 (EGH / lex-plus-powers) (dead for this purpose).** It constrains Hilbert functions/f-vectors only through Macaulay-type growth `h_{k+1} ≤ h_k^{⟨k⟩}`. Such growth bounds never force `h_k = 0`, so they cannot bound α(C7^d). There is also no monomial ideal encoding the soft α < 1 kernel. A sparse-support coordinate-projection inequality would just be Shearer/Loomis–Whitney, which is already sealed (Walls 23/28).
- **Rank-1 vs DNN (why Wall 15 holds).** The DNN optimum is `X* = (1/49)(J + 2u1·C_3)`, where `C_3` is the circulant `cos(6π(i−j)/7)`. It **vanishes exactly on the C7 edges** (`1 + 2u1 cos 6π/7 = 0`), so `(X*)^{⊗d}` gives `ϑ^{-d}` for every α ≥ u1 regardless of α. A rank-1 `ppᵀ` vanishing on every edge is an independent set (value `1/α_d`). The whole α-dependence of COP is the cost of rank-1 matrices carrying edge mass weighted by `α^{d_H}`. Any proof of `Θ_COP(α) < ϑ` must use this cost; no ⊗-closed cone can see it.

## 5. Handoff to Cycle 2 (fusion with Wedges C and D)

- **Main open lemma:** compute or bound `Ψ(t)`, the mixed PSD-critical/zero-error capacity. Either prove the Chord Conjecture B4 (which closes `Door C1''` as an exact reformulation) or find `κ_a > Θ_LB` (catalysis beyond Wave 26).
- **Lean candidates** (`sorry`-free, small): Theorem B1 (Erasure Sandwich) and Prop B3 (clique-partition no-catalysis).
