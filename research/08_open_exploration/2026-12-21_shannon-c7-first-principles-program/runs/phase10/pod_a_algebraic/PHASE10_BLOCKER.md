# PHASE10_BLOCKER.md — Pod A Round 10: entropy-gap / weak-TRMI

## Target

For all `n≥1`, all `s∈[u1,3/5]` (`u1=.5549581320873712`), and all global
minimizers `p` of `p^T W_s^{⊗n}p` over `Δ_n` (`W_s=I+sA(C7)`), prove ANY of:
- `H(p) ≥ (17/16)L_n` (⇒ TRMI(1/16) ⇒ conditional Θ≤3.3141480544);
- collision `q_x=‖p‖²/m_n ≤ m_n^{1/16}` ⇔ `‖p‖²≤m_n^{17/16}`;
- any `c>0`: `H(p) ≥ L_n+c n` (⇒ TRMI(β=c/lnθ) ⇒ conditional Θ<θ);
- new nonlinear bound (★) uniformly positive:
  `Σ_x p_x h(p_x/m_n) − nΛ_n ln(1/s) ≥ c n` (or >0).
Or certify a global minimizer violating any of these.

## Current status

- **No proof and no certified counterexample.** All known/tested window
  candidates pass; tightest is u1 hyperplane n=3: H=ln49, L_3=3lnθ,
  gap17=+.069173, c=.0980115451, qx=.74525068≤m^{1/16}=.79862674; its (★)
  RHS=+.11745586>0. Other known window candidates c≥.098; outside-window
  s=.7, .8, 1 fail (not relevant).
- n=1 exact global minimizer known (w2), c≈.328–.331 >0, gap17>0.
- n=2 exact rational KKT candidates non-product, c=.181535(.6) to
  .224005(u1), gap17≥.2148; global optimality open (DNN gap ~3e−4).
- n=3–5 multistart candidates c≥.098; all pass.

## Missing lemmas / mechanisms (none proved)

1. **Uniform positivity of (★):**
   `Σ_x p_x h(p_x/m_n) ≥ nΛ_n ln(1/s)+c n` for all global minimizers.
   Proved only at tested candidates; max-atom bound `p_x≤m_n` alone
   insufficient (concentrated-at-cap profile makes Σp h(p/m) small).
2. **u1-face norm/collision floor:** `‖p‖²≤7^{−2n/3}` (equiv H≥H₂≥
   (2/3)n ln7) for all `p∈P_n=ker W_{u1}^{⊗n}∩Δ` (Fourier support
   `{0}∪{some coord ±3}`). Equivalent entropy floor; known tight at linear
   hyperplanes (n=3 and tensor powers) and all samples; nonlinear vertex p2
   (n=2 support21) passes with margin. Proof must handle nonlinear vertices
   (n=2 already exists), not just linear codes/Alon–Füredi.
3. **All-n / s>u1 global-minimizer structure:** global minimizers are
   boundary-support KKT points (full-support KKT point is product
   `(W_s^{-1}1)^{⊗n}`, value m1^n, infeasible for s>u1); m_n<m1^n for
   n=2,s>u1. Need classify/enter exact supports or prove entropy gap without
   classification. Product ansatz fails.
4. **Global certification for n≥2:** DNN copositive SDP bounds within
   ~3e−4 of candidates; higher-order copositive/SOS, interval/Bernstein
   B&B, exact support KKT enumeration open. Any global minimizer violating
   floor would be a counterexample to the entropy route (not a Θ upper bound).
5. **All-n reduction:** proving u1-face floor plus a monotonicity/stability
   argument in s (or a product-vs-correlated entropy decomposition) is
   missing; no proof that u1 is worst case, though known candidates and
   multistart suggest it.

## Obstructions / settled negatives (do not repeat)

- Prior linear/cap/PZ/two-moment/LP relaxations insufficient; tensor
  Delsarte LP gives only cap-like bounds `.3014/.090852/.027384` (below
  u1-floor targets); degree-2 PSD/SOS impossible on ker A (defect form
  `−‖v‖²`).
- `p_x≤m_n` gives only `‖p‖²≤m_n`, short of `m_n^{17/16}` by factor
  `m_n^{-1/16}`.
- Rényi monotonicity/concave tangent variational formula yield only ≤L_n
  or upper bounds; no gap.
- Product minimizers `p^{⊗n}` give c≈.328–.331 but are NOT global for
  s>u1 (n=2 exact KKT non-product has lower m); at u1 product ties but
  non-product hyperplanes have lower entropy c=.098.
- w4/w5/w1/w2/w3 found no violation of any target on window candidates.
- Local minima with lower entropy but higher energy are not counterexamples;
  only global minimizers count.

## Correct definitions / constants (verified by w5)

`L_n=−ln m_n`, `L_n≥0`; `I_q=L_n−nΛ_n ln(1/s)=D(q‖p⊗p)≥0`;
`q_x=‖p‖²/m_n`; `H2=−ln‖p‖²=L_n+ln(1/q_x)`;
`nΔ_n=H−L_n=H(Y|X)−nΛ_n ln(1/s)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.
No finite-level number is a Θ bound; no unconditional Θ improvement.
