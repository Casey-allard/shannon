# c1-certifier — exact n=2 C₁ certificate: exact reduction, no certificate built in this pass

**Seat:** c1-certifier (proof architect, CJ-1 / proof-architect FP-2 top-4). **Date:** 2026-12-17.
**Status:** partial; the exact rational target is fixed, no rational/Sturm certificate was closed. Corridor unchanged; no ledger edit.
**Tags:** [Proved reduction] [Numerical] [Open].

## 1. Result of the assignment

I did **not** build the exact rational/Sturm/SOS certificate in this pass. Exact n=2 phase data and the exact rational function to certify are fixed below. The direct symbolic attempt (SymPy 1.14, exact `LUsolve` over Q(s) on the 20- and 21-state supports) did not finish before the lead's stop instruction; I killed it and got no sign result. This is a null computation, not a refutation. Everything below is the exact target handed on.

## 2. Exact n=2 branch (record, from phase-2 entropy-mechanism)

At n=2, W = W_s^{⊗2}, W_s = I_7 + s A(C_7), s ∈ [u₁, .60]. The recorded KKT branch has two rational phases:
- **S21** = {0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48} on [u₁, s*],
- **S20** = S21 \ {48} on [s*, .60],
with s* = .5635461759667169 the zero of p₄₈(s) (0.5635 < s* < 0.5636). For phase support S,
  `u_S = W_S^{-1} 1`, `D_S = 1ᵀu_S`, `m_S = 1/D_S`, `p_x = u_x/D_S` for x ∈ S, p = 0 outside.
This is rational in s. The recorded exact Sturm LC₂ proof counts 0 roots of num((log m₂)″) in (u₁,.60) on both phases (phase2/entropy-mechanism/sym_logconc_n2.py, README §2) — this is the **older LC₂**, not C₁.

Numerical anchors (phase-5 lc-proof §6; n=2):

| s | E | Vh | Kuu | Θ | C₁ | Φ |
|---|---:|---:|---:|---:|---:|---:|
| u₁=.554958 | .38807 | .09585 | .03338 | .17548 | .30042 | 2.45536 |
| .56 | .36678 | .09215 | .03406 | .17122 | .28742 | 3.04173 |
| .58 | .32937 | .09103 | .04067 | .16899 | .26970 | 1.07366 |
| .60 | .29981 | .09367 | .04886 | .17100 | .26063 | 1.31266 |

## 3. The precise remaining polynomial inequality

For S ∈ {S21, S20} and s in its phase, put W_S = W|_{S×S} and
`p_x = (W_S^{-1}1)_x / (1ᵀW_S^{-1}1)`, `m = 1/(1ᵀW_S^{-1}1)`; for x∈S
`h_x = (1/m) Σ_{y∈S} p_y W_xy a_xy`, `E = Σ_{x∈S} p_x h_x`,
`A2 = Σ_{x∈S} p_x h_x²`, `B2 = (1/m) Σ_{x,y∈S} p_x p_y W_xy a_xy²`,
`Hxy = (1/m) Σ_{x,y∈S} p_x p_y W_xy h_x h_y`.
Then exactly (verified algebra; matches C₁=Θ+2(Vh−Kuu)=2Vh+E−Var_q(r))

    C₁_S(s) = 4 A2 − E² + E − B2 − 2 Hxy ∈ Q(s).

**Missing certificate.** Write N_S(s)=num(C₁_S(s)) after cancel. Show, with exact rational endpoints, that den(C₁_S)>0 and N_S has no root and is positive on S21's interval and on S20's interval. A sufficient bracket set is [0.5549, .5636] for S21 and [0.5635, .60] for S20 (they overlap across s*). This is a finite Sturm count (equivalently a univariate rational SOS certificate). No degree is quoted: the symbolic output was not reached.

Lumped-chain form (lc-proof §4.6): the recorded h-level partition is 5×4 at .60, 4×4+1 at .56; from the saved support the equal-p blocks are
.60: {0,5,35,40}, {4,7,33,36}, {9,18,22,31}, {16,17,23,24}, {20,27,44,45};
.56: the same five plus {48} (6 states).
With w_i=Σ_{x∈L_i}p_x, h_i=h_x on L_i and K̃_ij=(1/(m w_i))Σ_{x∈L_i,y∈L_j}p_x p_y W_xy, C₁=Θ+2(Vh−Σ_i w_i h_i(K̃h)_i) is the 5-/6-state formula, also =4A2−E²+E−B2−2Hxy. The equality of these equal-p blocks with the h-level partition is taken from lc-proof §4.6 and was not re-verified here.

## 4. Fusion / adversarial note (memos read)

Read: SEAT_BRIEF, TEST_LOG, TOURNAMENT_DRAFT; seats/conjecturer.md CJ-1; seats/proof-architect.md §1.5, §4.4 (FP-2); seats/field-analysis-dynamics.md §3.1; seats/field-probability.md FP-2; phase5 lc-proof §2–5 and m1-lc §0–1.
- **Fusion (field-analysis §3.1):** C₁ is not a distributional inequality — their n=2,s=.5 symmetric two-point witness gives C₁=−.24 and is not KKT. The certificate must use the KKT branch: p_S(s)=W_S^{-1}1/D_S with W_S p=m1 and Wp≥m off S. Exactly this branch is rational.
- **Fusion (proof-architect FP-2):** C₁ is the m=1 rung, C₁=Θ+Dirichlet(h)=2Vh+E−Var_q(r), strictly weaker than corrected Φ≥E (and the corrected threshold matters: Φ≥E_q[a], not Φ≥E/n). An exact n=2 C₁ certificate is a first rung only.
- **Adversarial to this target:** the certificate is conditional on n=2 **global optimality (G2)** (K2 dual gap 1.35e−4 at .60): the phase branch is a KKT branch. It is also only n=2, not an all-n C₁ proof. Numeric positivity is not a proof.
- The factor-n slip in field-probability's original FP-2 threshold does not affect C₁.

## 5. Next exact steps / falsifier

1. Fraction-free elimination over Q[s] for `W_S u=1` (avoid a dense inverse), cancel D_S; form h, A2, B2, Hxy above; take num/den. 
2. Sturm count on rational brackets; check sign at one sample and den>0; redo from a cleared-denominator integer polynomial independently.
3. Exact rational point checks at s=3/5 and 14/25 must reproduce C₁=.26063 and .28742. Falsifier: a certified negative value on the branch kills C₁ at n=2.
4. After a successful n=2 certificate: the next target is n=3 33-code branch .60 (C₁=.230685611) and all-n only much later.

## 6. Checks files

- `checks/c1_exact_attempt_status.json`: phase/support record, numeric anchors, exact formula, attempt status.
- `checks/c1_exact_sturm_attempt.py`: driver that defines the exact rational C₁_S(s) above (requires SymPy; installed temporarily in `checks/_pydeps`, removed after the stop).
