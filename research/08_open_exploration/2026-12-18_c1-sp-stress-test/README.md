# Stress test: Track M mixed kernel vs C1/SP entropy floor

| Field | Value |
| :--- | :--- |
| Status | **closed review note** (no new proof; records two corrections/negative tests) |
| Started | 2026-12-18 |
| Question | After the transfer-operator and DNN stress tests, which survives: Track M's proportional-rank mixed kernel or the C1/SP entropy floor? |
| Builds on | `2026-12-18_m3-global-certificate`, `2026-12-18_subproduct-c1-conjecture`, `2026-12-18_spc-proof-blackboard`; grand-blackboard W6_SP/W6_C1; Stage-26 cycle-21 `Ψ_{d,k}` report |
| Assumption it breaks | That the 30-state `(2,1,β→∞)` transfer matrix is a template for proportional rank, and that C1 is the core of the SP route |

## 0. Outcome in one screen

1. **An interval entropy floor directly implies Θ(C7)<ϑ, with no C1, no LC, no G2.**
   If `Δ_n(s) ≥ c > 0` for all n and all s in any fixed interval
   `[s1,s2] ⊂ (u1,1)`, then the entropy–slope inequality and R30-1 give
   \[
   \Theta(C_7)\le \vartheta_7\exp\!\left(-\int_{s_1}^{s_2}F_s^{-1}(c)\,\frac{ds}{s}\right)<\vartheta_7 .
   \]
   C1 is only a device for turning a **point** floor at `s0` into an interval floor
   via log-concavity; it is not a necessary ingredient.
2. **C5 has no discontinuity in Δ as defined.** With
   `Δ_n(s)=min_{p in argmin m_n(s)} (H(p)+ln m_n(s))/n`, the even-power C5 has
   `Δ_{2k}(s)=0` for every `s ∈ [u1(C5),1]`.  At `s=u1` the code-supported uniform law
   is already a minimizer; `1/2 log 5` is the gap at the *uniform* minimizer, not the
   minimum over all minimizers.
3. **The surviving C1/SP question is the uniform interval entropy floor**, especially
   the quantitative behavior right above `u1`.  The `u1` endpoint face is explicit:
   `Argmin m_n(u1) = Δ ∩ ker(A_n)` with `dim = 7^n-5^n+1`.  Its minimum entropy is a
   numerical conjecture (`≈0.224005...`), and even if proved it does not automatically
   give an interval floor: the required modulus must be uniform in n.  If Θ=ϑ then the
   R30-1 integral forces every interval floor to fail; a sequence of near-codes would
   do exactly that.  There is no known obstruction.
4. **Track M has no surviving lever after the stress test.**  The 30-class transfer
   matrix is the fixed-`d=2,k=1`, `β→∞` computation, not a proportional-rank transfer
   operator; no bounded finite-rank operator at `(2r,r)` is known.  The DNN relaxation
   is ϑ^d-tight for all d,k, and no non-DNN all-d inequality with a genuinely new
   content was found (the all-r K2-cover bound depends on the unknown Θ).
   I retract Track M as the leading pick.

## 1. The exact C1 → LC → SP chain (for reference)

Notation from the grand-blackboard C1 route:

- `W_s = I + s A(C7)`, `u1 = 1/(2 cos(π/7))`,
  `m_n(s) = min_{p∈Δ(G_n)} pᵀ W_s^{⊗n} p`, `m_n(u1)=ϑ^{-n}`, `m_n(1)=1/α_n`.
- For a minimizer `p`: `q(x,y)=p_x p_y W_xy/m_n(s)`, `a` = overlap count,
  `E=E_q[a]`, `h(x)=E_q[a|X=x]`, `u=h-E`,
  `r=a-h(X)-h(Y)+E`, `K_xy=p_y W_xy/m_n(s)`.
- `Θ_n = 2 Var_p(h) - (Var_q(a)-E)`,
  `C1 = 2 Var_p(h)+E-Var_q(r) = Θ_n + E_q[(h(X)-h(Y))²]`,
  `Φ_n = 2⟨u,(K|_T)^{-1}u⟩_p -(Var_q(a)-E)`.
- Envelope identity: `(log m_n)''(s) = -Φ_n(s)/s²`.

Valid sufficient hierarchy (direction corrected in W6):

\[
\Theta_n \ge 0 \;\Longrightarrow\; C1 \ge 0 \;\Longrightarrow\; \Phi_n \ge 0
\;\Longleftrightarrow\; LC \quad (s\mapsto\log m_n(s)\text{ concave}).
\]

Steps to a strict gap (if one uses the C1 route):

1. `C1 ≥ 0` all n, a.e. s in `[u1,s0]` ⇒ `Φ_n ≥ 0` ⇒ LC on `[u1,s0]`.
2. `Λ_n(s)=s m_n'(s)/(n m_n(s)) = E_q[a]/n`; `Δ_n(s) ≤ F_s(Λ_n(s))`,
   `F_s(x)=h2(x)+x ln(2s)`.  SP: `Δ_n(s0)≥c` ⇒
   `Λ_n(s0)≥x0:=F_{s0}^{-1}(c)`.
   LC makes `Λ_n(s)/s` nonincreasing, hence
   `∫_{u1}^{1} Λ_n(s) ds/s ≥ x0(1-u1/s0)`.
3. R30-1: `(1/n) ln α_n = ln ϑ - ∫_{u1}^{1} Λ_n(s) ds/s`.  Therefore
   `Θ(C7) ≤ ϑ exp(-x0(1-u1/s0)) < ϑ`.

**G2 is not a premise.** It is the n=2 global-optimality gate needed to make the exact
n=2 C1 Sturm certificate unconditional; closing it alone does not move the corridor.

**If an interval floor is proved directly, step 1 is unnecessary.**  Then no C1, no LC,
no G2.  The record's "SP" (point floor) plus LC is one recipe; the primitive target is
the interval floor.  The `ITGAP` form was already this; with the point-floor focus the
chain became misleadingly C1-centric.

## 2. C5: the exact even-power endpoint, correcting the “jump”

Let `θ5=√5`, `u1=1/(2cos(π/5))`.  For even n=2k,
`m_{2k}(s)=5^{-k}` for `s∈[u1,1]` and `Δ_{2k}(s)=0` throughout:

- `α(C5^{2k})=5^k=θ5^{2k}` exactly (C5's Shannon capacity is √5).
- For the uniform law `p_C` on a `5^k`-word code,
  `p_Cᵀ W_s^{⊗2k} p_C = 1/5^k` for every s (all cross-code terms are zero), using
  `m(u1)=θ5^{-2k}=5^{-k}` and monotonicity; so `p_C` is a minimizer for all s.
- Hence `H(p_C)+ln m=0`; the min over argmin is 0 at `s=u1` too.
- The uniform distribution on G_2k has energy `((1+2s)/5)^{2k}`, equals `5^{-k}` at
  `s=u1`, and is strictly worse for `s>u1`.  Its `Δ=(1/2)ln5` at `u1` is the value of
  that **particular branch**, not the minimum over all minimizers.

So C5 even powers are the degenerate case because exact θ5^n codes exist.  There is a
change of minimizer set at u1 (the uniform branch disappears), not a discontinuity of
`Δ`.  The honest formulation: C5 shows that an endpoint entropy floor can vanish when
α_n reaches θ^n exactly; it does not show a downward jump in `Δ`.

## 3. C7 at u1 and the uniformity gap

At `u1=1/(2cos(π/7))`, W6-SP proves:

- `W_{u1} ≽ 0` has rank 5; `W_{u1}^{⊗n} - ϑ^{-n} J^{⊗n} ≽ 0`;
  `m_n(u1)=ϑ^{-n}` for all n.
- `Argmin m_n(u1)=Δ(G_n) ∩ ker(A_n)`,
  `A_n=W_{u1}^{⊗n}-ϑ^{-n}J^{⊗n}`, `dim=7^n-5^n+1` (3,25,219 for n=1,2,3).
- The minimum entropy over this face is **numerically** conjectured (W6-SP) to be
  attained by `p2^{⊗n/2}` (even) / `p1⊗p2^{(n-1)/2}` (odd), with
  `D_n(u1)` tending to `.224005244...`.  Even the endpoint floor is not proved.

C7 has `α_n<ϑ^n` in all known exact cases (n=1,2,3), so no code law is a minimizer at
u1 (unlike C5); that is why the endpoint is not already degenerate.  But:

- For fixed n, `D_n(s)=min_{p∈argmin m_n(s)}Δ_n(s;p)` is **lower semicontinuous** in s:
  a convergent sequence of minimizers has a limit minimizer at the endpoint and
  `H(p_{s_j})→H(p)`.  So `D_n(u1)>0` implies a right-neighborhood for that n.
- The neighborhood may shrink with n.  SP needs one `s0>u1` and `c>0` for all n.
  This n-uniformity is the entire quantitative phase-transition question, and no proof
  or counterexample is known.
- If Θ=ϑ, R30-1 forces `∫_{u1}^1 Λ_n(s) ds/s →0`; since `Λ_n≥0`, no interval entropy
  floor can hold in the limit.  A sequence of near-codes (including non-periodic ones)
  would be exactly the mechanism making `Δ_n(s)→0`.  Conversely an interval floor
  proves Θ<ϑ.  So the equality side is not excluded by any known theorem.

## 4. Track M after the stress test

- `M_{d,k}=L_{u1}^{⊗(d-k)} ⊗ (I+A(C7))^{⊗k}`,
  `Ψ_{d,k}=1/min_{p∈Δ} pᵀ M_{d,k}p`.
- The record's 30-state transfer matrix proves `Ψ_{2,1}^∞(C7)=7+ϑ7`, where `∞` is the
  `β→∞` edge-penalty limit (β = u1^{-(d-k)}) at **fixed d=2,k=1**; it is not an
  all-d transfer matrix.  No bounded finite-rank transfer operator at `(2r,r)` is
  known; the natural state size grows exponentially with d.
- `⟨X_Lov^{⊗d}, M_{d,k}⟩=1` ⇒ the DNN relaxation is ϑ^d-tight for all d,k (CT-A).
  Non-DNN finite-d bounds exist (e.g. `Ψ_{2,1}≤10.434196<10.5`), but no all-d
  non-DNN mechanism; the all-r K2-cover bound
  `Θ_mix(θ)≤(7/2)^{1-θ}Θ^θ` depends on the unknown Θ and is not a strict-gap proof.
- Therefore no mathematical lever survived the two walls.  Track M remains a
  well-defined family, but not a current route.

## 5. Verdict

**C1 is largely a detour; the real object is an interval entropy floor.**  The `u1`
endpoint face is the only concrete structural handle found, and the uniformity in n of
its right-neighborhood is exactly what is missing.  Track M's supposed transfer-operator
and non-DNN escape both fail under the stated tests.  No proof or counterexample was
obtained; no corridor movement.

## 6. Inputs / provenance

- This note was written 2026-12-18 from the chat stress test and the record's existing
  definitions in `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_SP.md`,
  `W6_C1.md`, `WAVE1/W1_IT.md`, and `research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/CYCLE21_UR1PP_REPORT.md`.
- No new code was written for this note.  The C5 `Δ=0` observation is an arithmetic
  check from `m_{2k}(s)=5^{-k}`; no script is required.
