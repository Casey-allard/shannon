# Phase 0 synthesis — first-principles program

**Date:** 2026-12-21. **Team:** 6 pods × 6 agents = 36 (all reports present).
**Verdict:** no solution of `Θ(C₇)`; certified corridor unchanged
`3.2588407547461085 ≤ Θ(C₇) ≤ ϑ(C₇)=3.3176672073940954`.

Pod V's [`CLAIM_LEDGER.md`](runs/phase0/pod_v_verify/CLAIM_LEDGER.md) has 100
entries: 18 proved fragments, 23 valid fragments, 20 conditional, 15 prior-art,
14 refuted, 8 overclaims, 2 mixed; **0 solution claims**.

## Program-level correction (important)

The inherited claim that a strict weighted-C5 type gap
`C(C5,P)<λ(C5,P)` implies `Θ(C7)<θ` is **not established as written** and the
recorded inequalities point the other way:

- `Θ(C7)^5 ≥ Θ_w(H6)` (Step-19 letter inequality, a lower bound on Θ(C7));
- `Θ_w(P*) ≤ Θ_w(H6) ≤ 322+Θ_w(Q)` (Theorem D2, weighted-pentagon objects only).

So a weighted-pentagon gap is an independent open question and cannot be used
as a C7 upper-bound route without a new reduction. This correction is recorded
in the ledger (`PV-CORR-WC5-01`) and in `DIAGNOSIS.md`; Pod S/E reports are
corrected. Pod E's TRMI/EOH entropy candidates are unaffected.

## The six pods' main outputs

- **Pod T (tensor geometry/subrank).** Corrected the live tensor class:
  sound pattern-fitting (P3-star 63 support triples, P4 189), not the closed
  clique tensor. Any cut-flattening rank, Gaussian cut integral, CVZ quantum
  functional, Strassen support functional and slice/partition rank on a sound
  `C7`-fitting tensor is ≥3.5 (often ≥4); integer-valued invariants are ≥4>θ.
  The only unsealed functional is the **non-additive asymptotic subrank `Q~`**
  (W1-TENSOR-03). A generic monomial degeneration `<4>≤T` is forced once a
  P3-fitting tensor has ≥21 nonzero off-diagonal triples; the escape locus is
  sparse (≤20 off-diagonal triples). No `Q~<θ` or `≥3.5` theorem is known.
- **Pod E (entropy/global optimization).** Proposed two new all-`n` candidate
  inequalities at global minimizers of `m_n(s)=min_p pᵀW_s^{⊗n}p`:
  `TRMI(1/8)` and `EOH(9/20,1/2)`. Both pass all computed n=1,2,3 global
  minimizers (small margin) and fail at exact strict local KKT minimizers, so
  any proof must use global minimality. Conditional upper values:
  3.314007 (TRMI) and 3.316580 (EOH), both below θ but unproved.
- **Pod A (nonconic invariants).** PSD box-secant `Φ_box=1+r_+`: exact finite
  n=2 upper `√11=3.3166247904<θ`, but `1+r_+` is not submultiplicative; the
  closure `Θ_box=liminf(1+r_+(C7^n))^{1/n}≥Θ` needs a power law
  `r_+(C7^{2k})≤11^k−1` (unproved). New Schatten-p block functional `G_p`
  is submultiplicative and normalizes correctly; best explicit C7 upper
  3.5489 (p=.02), p→0 limit H_f=3.5>θ. All nonconic algebraic candidates
  audited are ≥θ or invalid.
- **Pod L (equality/lower branch).** Formalized versioned block products (VBP)
  and proved renormalization monotonicity: row-dependent substitution cannot
  improve a base rate. The equality branch reduces to the **θ-tight block
  system lemma L***. Obstructions: θ not a Perron number; θ^d irrational;
  row-budget ceilings; finite D_7(m) experiments. No construction.
- **Pod S (spectral points).** Proved closure theorem for
  `F_ρ(G)=lim_n ρ(G^{⊠n})^{1/n}` when ρ is normalized, monotone and
  submultiplicative. Candidate `F_2` from level-2 Lasserre has open H2/H3;
  `ρ_2(C5^2)` forces `C≥5/4`, too large for a small-n proof. Audited and
  killed several new corner/entropy/rank proposals; corrected the weighted-C5
  direction.
- **Pod V (audit).** Built exact harness (`C5=√5`, `G27: α=6,ϑ=9`, exact
  θ bracket), exact checks of the cubic/non-Perron facts, and the 100-entry
  ledger. All cores independently reproduced.

## Live conditional fragments after Phase 0

1. **`Q~` on sparse sound pattern-fitting C7 tensors** (Pod T). The only
   tensor route not sealed by a known spectral point. Obligation: explicit
   escape T with `Q~(T)<θ`, or proof `H(T)≥7/2` for all sound T.
2. **TRMI(1/8) / EOH(9/20,1/2) global minimizer inequalities** (Pod E).
   Obligation: all-n global-minimizer floor on an interval plus
   non-crystallinity.
3. **PSD box `Θ_box`** (Pod A). Obligation: power-law control of
   `r_+(C7^{2k})`.
4. **`G_p` Schatten-p block functional** (Pod A). Obligation: certified
   block matrix with `||M||_p^p/d<θ` or dual lower bound.
5. **`F_2` Lasserre-2 closure** (Pod S). Obligation: H2/H3 or all-n level-2
   value below θ.
6. **VBP/L\*** (Pod L). Equality-branch restatement; need an actual θ-tight
   block system.

## Next phase

Phase 1 is a focused proof-development round on the live fragments above.
Every lead must (i) attempt the stated all-n obligation, (ii) produce one new
exact finite certificate/falsifier, and (iii) update the ledger. Any candidate
must be certified by Pod V; finite-level numbers cannot be promoted to a
`Θ(C7)` bound.
