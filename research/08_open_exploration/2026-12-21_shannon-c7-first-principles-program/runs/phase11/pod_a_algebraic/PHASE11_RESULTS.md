# PHASE11_RESULTS.md — Pod A Round 11: exact n=2 certification and entropy-gap attack

**Pod:** `pod_a_algebraic` (`c7-pod-a`); same 6 roster.
**Timeline / task:** tree-6be26c8968d658d3 · shared `task-102` (`solve-p11-a`).
**Scope:** attempt exact global certification of n=2 minimizers of
`m_2(s)=min_{p∈Δ49} p^T(W_s⊗W_s)p` (DNN copositive gap) and/or new
entropy-gap proof using exact rational/SOS/B&B.
**Directories:** `runs/phase11/pod_a_algebraic/agents/{lead,c7-a-w1..w5}/`.

## 0. Verdict

- **n=2 global optimality still NOT certified, but the lower-bound gap is
  substantially reduced.** K1 (level-1 Parrilo/copositive) SDP bounds:
  | s | exact candidate m₂(s) | DNN lower | K1 lower | K1 gap |
  |---|---|---:|---:|---:|
  | .56=14/25 | **0.0911629981345412** = 13190812676266797/144694809804295625 | .090851972282 | **.091080363083** | **8.2635e−5** |
  | .58=29/50 | **0.0922653877108960** = 60526034141811/655999347571844 | .090851972282 | **.091954596054** | **3.1079e−4** |
  | .60=3/5 | **0.09325707016762995** = 143104/1534511 | .090851972282 | **.092765172912** (exact rational .092765173 at s=.60) | **4.9190e−4** |
  | u1 | .0908519722822266 = θ^{-2} (product p₁⊗p₁ and nonproduct p₂ tie) | — | — | — |

  **w5 rigorous all-window lower bound (exact rational PSD+nonnegative
  certificate):** `m_2(s) ≥ 0.0908519569864053` for all s in the window
  (1.53e−8 below θ^{-2}; u1 bracket [.0908519569864,.0908519722822]). This is
  certified exact rational but far below the candidates; global optimality
  remains open. w5 also reproduced exact KKT candidates with positive
  rational primal/dual slack, and single add/remove/swap support search found
  no better valid KKT.
  K1 closes ~73% of the DNN→candidate gap at .56; remaining gaps
  `8.26e−5`, `3.11e−4`, `4.92e−4`. K1 at .60 is exact rational; K1 at
  .56/.58 and DNN are floating SDP values (not interval-certified).
- **Exact rational KKT certificates for n=2 candidates (w1/w2/w4):**
  Fraction Gaussian elimination over Q gives exact `m` above, exact positive
  weights (`min p_i` .00332356/.00465612/.00227678), exact zero residual on
  support and exact positive dual slacks off support for s=.56/.58/.60.
  Tangent Hessian on sum-zero support space is positive definite: min
  eigenvalues `.124271482`(.56), `.109743941`(.58), `.096264535`(.60) ⇒
  strict second-order local minima. No higher-order zero modes.
- **Support orbits (w1):** under `(D7×D7)⋊S2` (order 392), each winning
  support orbit has size **98**, stabilizer size **4**. Supports sizes 21
  (.56), 20 (.58), 20 (.60); canonical supports recorded in
  `03_support_orbits_classification.json`. `.58` and `.60` supports are in
  the SAME orbit; `.56` is a distinct orbit.
- **No better local/global minimizer found:** w1 260 projected-gradient
  starts ×300 iterations at .56/.58/.60; best at .56 `.09118998096` (above
  exact candidate), at .58/.60 matches exact candidates; grid values
  `.555→.09085718095` (supp48), `.565→.09154524957` (supp22),
  `.575→.09200014642` (supp20), `.59→.09277571137` (supp20). No lower
  minimizer. (At s=.56 candidate is strict local minimum with a small basin;
  multistart did not reach it from random starts, only seeded/support
  Newton did.)
- **Entropy-gap attack (w3): the Phase-10 CE bound is NOT uniformly
  positive.** Uniform `p_x=7^{-n}` at s=u1 is a global minimizer (Fourier
  support {0}⊂P_n). Exact values: n=1 CE RHS +.382020; **n=2 −.08683245**;
  **n=3 −.59025036**; hyperplane n3 +.11745586. Thus CE positivity cannot be
  the uniform mechanism. `H≥H2=L_n+ln(1/q_x)`; hence any exponential
  collision decay `q_x≤e^{−c n}` (`c>0`) proves positive linear gap / TRMI
  with positive β=c/lnθ. At uniform n=2 q_x=.2246309, n=3 .1064644;
  hyperplane n3 q_x=.74525068. Max-atom `p_x≤m` only gives q_x≤1. Rényi-2
  row bound `H(Y|X)≥−ln(B/m²)`, `B=Σp_xp_y²M_xy²` is dominated by H2
  (since `B≤m||p||²`). Rényi α family still only ≤L_n; α→∞ max atom≤m.
- **No proof of any positive uniform c/β; no certified counterexample to
  H≥L_n+c n or H≥(17/16)L_n.** Corridor unchanged
  `3.2588407547461085 ≤ Θ(C₇) ≤ 3.3176672073940954`; no finite-level Θ claim.
  (The CE negative values are not violations of the entropy gap: actual
  H−L_n is positive there; only the lower bound is weak.)

## 1. n=2 exact candidates and certification status

Exact KKT certificates (w1 Fraction solve; w2/w4 exact rationals):
- s=14/25: support 21, m=13190812676266797/144694809804295625
  =.0911629981345412; unique weights 6 values with counts
  [1,4,4,4,4,4] (w4); min weight .003323558851; exact dual feasible.
- s=29/50: support 20, m=60526034141811/655999347571844
  =.0922653877108960; min weight .004656123994; exact dual feasible.
- s=3/5: support 20, m=143104/1534511=.09325707016762995; min weight
  .00227678394; exact dual feasible.
- u1: m=θ^{-2}=.0908519722822266; product p₁⊗p₁ and nonproduct p₂ tie.

Lower bounds:
- DNN (Phase-10 w2): .56 .090852073974, .58 .090852205887,
  .60 .090851152034 (SCS; floating).
- K1 copositive SDP (w4): .56 .091080363083, .58 .091954596054,
  .60 .092765173 (exact rational at .60). K1 rank-P structure 6,
  max asymmetry P ~.085/.088; `λ_min(K_T)` .0100/.00589/.00250 >0.
  At .56 K1 lower bound from w4 is .091080363; gap to exact candidate
  .091162998 = 8.263505e−5. K1 closes ~73% of DNN→candidate gap.
- Global optimality not proved: remaining K1 gaps 8.26e−5 (.56),
  3.11e−4 (.58), 4.92e−4 (.60); K1 at .56/.58 not interval-certified.
  Need K2/higher copositive level, exact rational K1 certificate + stronger
  level, or rigorous interval B&B/exhaustive support exclusion.

Structure:
- Tangent Hessian positive definite (strict local minima), no higher-order
  zero modes (w1).
- Support orbit size98, stabilizer4 for each; .58/.60 same orbit, .56
  distinct (w1).
- M=W⊗W has 20 negative eigenvalues for s>u1 (λ₃=λ₄<0 gives products with
  other λ's negative), explaining why DNN/PSD bounds are not tight and K1
  (copositive, nonnegative orthant) helps.
- Translation-average energy at .56 .091722449 > candidate .091162998
  (worse); translation-invariant symmetry-reduced minimizers not optimal.
- B&B: coordinatewise monotonicity `f(p)≥f(l)+2(Ml)·(p−l)` valid on boxes;
  in 49D coarse boxes weak, no adaptive B&B closed gap. Support/KKT
  enumeration exhaustive exclusion not completed (2^49 supports, symmetry
  group 392).

## 2. Entropy-gap results (w3)

- CE obstruction (proved): at u1, P_n=global-minimizer polytope; uniform
  p_x=7^{-n} ∈ P_n. CE RHS:
  n=1 uniform +.3820199; n=2 **−.0868324511**; n=3 **−.5902503553**;
  hyperplane n3 +.1174559. Thus CE bound not uniformly positive.
- Collision reduction: `H≥H2=L_n+ln(1/q_x)`, `q_x=‖p‖²/m_n`. Any
  `q_x≤e^{−c n}` proves `H≥L_n+c n` ⇒ TRMI(β=c/lnθ) ⇒ conditional Θ<θ.
  Uniform n2 qx=.2246309, n3 .1064644; hyperplane n3 .74525068. Max-atom
  p_x≤m only q_x≤1. Proving exponential collision decay remains open.
- Conditional Rényi-2 row bound: `H(Y|X)≥−ln(B/m²)` with
  `B=Σ p_xp_y²M_xy²=Σ p_y²(M_{s²}^{⊗n}p)_y`; since M_{s²}≤M_s entrywise
  and Mp=m on supp, `B≤m||p||²`, so bound ≤H2 gap−nΛln(1/s)≤H2 gap;
  dominated by H2. Numerics: uniform n3 R2 2.1108 vs H2 2.2399;
  hyperplane .08125 vs .29403. No improvement.
- Rényi α family yields only ≤L_n; α→∞ max p_x≤m. No new bound beyond
  identities; missing lemma: `q_x≤e^{−c n}` or H≥L_n+c n directly.

## 3. Conclusion / blockers

n=2: exact rational KKT candidates for .56/.58/.60 certified strict local
minima and dual feasible; K1 lower bounds improve DNN by ~4–8× and K1 at .60
is exact rational; global optimality still open with gaps `8.26e−5`,
`3.11e−4`, `4.92e−4`. Entropy gap: no proof of any positive uniform c/β;
CE bound refuted as uniform mechanism by uniform u1 minimizers; reduction to
exponential collision `q_x≤e^{−c n}` recorded; no counterexample to
H≥L_n+c n or floor. Corridor unchanged; no finite-level Θ claim.

## 4. Artifacts

Root: `PHASE11_RESULTS.md`, `PHASE11_BLOCKER.md`, `PHASE11_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`.
Lead: `scripts/phase11_gap_summary.py` → `outputs/phase11_gap_summary.json`.
Members: `agents/{c7-a-w1..w5}/` (README/submission/scripts/outputs).
