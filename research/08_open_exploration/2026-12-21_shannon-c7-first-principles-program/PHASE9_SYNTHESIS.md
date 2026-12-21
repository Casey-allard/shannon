# Phase 9 synthesis — exact α(Q_H²)=21; entropy floor still open

**Date:** 2026-12-21. **Team:** Pods E,S,L,V.
**Verdict:** `Θ(C7)` remains open; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-9 ledger: 40 entries, **0 solution claims**.

## Exact finite theorem: α(Q_H²)=21

This is computer-assisted but independently validated by Pod V and several
independent solver runs.

Proof chain:

1. Any size-22 row-fibre pattern has entries `m∈{0,1,2}`.  (If some
   `m_x≥3`, a normalized MILP is infeasible.)
2. Let `a=#{x:m_x=2}`. A max-`a` MILP is optimal at `a=3` in four
   independent runs (Pod L lead/w3, Pod V w1/w5; 50–92 s), with a valid
   witness `#0=30,#1=16,#2=3`. Hence `a≥4` is infeasible.
3. For fixed `a=1,2,3`, there are 1, 10, and 198 doubled-row orbits after
   stabilizing a doubled row; all 209 corresponding binary MILPs are
   `kInfeasible` in independent Pod V reruns.
4. The remaining binary `a=0` case can be normalized to `u0=1,u1=0` because
   `|U|=22` is not divisible by 7. The normalized 49-variable binary MILP
   (1,379 clique rows + 6,763 exact no-good cuts, 8,143 rows) returned
   **genuine HiGHS `kInfeasible`** in four independent runs:
   - Pod L w1: 247.42 s, nodes 18,038, `has_x=false`;
   - Pod V w1 own rebuild: 430.40 s, nodes 16,511, `has_x=false`;
   - Pod V w3 own rebuild: 402.92 s, nodes 17,697, `has_x=false`.
   - Pod V w5 own rebuild: 204.55 s, nodes 18,038, `has_x=false`.
   An earlier w5 300 s run hit a time limit under contention (no counterexample);
   its longer rerun then returned genuine `kInfeasible`.

Combining: there is no size-22 row-fibre pattern outside the known 90
orbits; all 90 known orbits lift UNSAT; the captured 21-point independent
set gives `α(Q_H²)≥21`.  Therefore:

**`α(Q_H²)=21`, `α(G')=20`.**

Finite consequences only:

- `Theta(Q_H)≥√21=4.5825756949…`, still below `theta(Q_H)=5.21675475…`.
- A verified 1029-word lift into `C7^6`, rate `1029^(1/6)=3.17738052…`.
- `α(Q_H³)≥84`, `α(Q_H⁴)≥441`.
- `δ₂=1−21/theta(Q_H)²=0.2283533875`.
- Theta-tightness of Q_H remains **open**; no all-n upper bound and no
  finite-only `Θ` claim.

The earlier `α∈[21,22]` is superseded.

## Entropy gap remains open

The target `H(p)≥(17/16)L_n` for all window global minimizers, or any
positive linear gap `H≥L_n+c n`, remains unproved and has no certified
counterexample.

- All 28 known window candidates have positive `c=(H−L)/n`; the minimum is
  `.0980115451` at the `u1` hyperplane and its direct square.
- New sufficient mechanism: with `a=#{adjacent coords}`, `L_n`, `μ=E_q a`,
  `E2=E_q a²`, Paley–Zygmund gives `q_x≤1−μ²/E2`. The condition
  `E2≤(nΛ)²/(1−m_n^{1/16})` would imply the collision floor, hence
  TRMI(1/16) and the conditional `Θ≤3.3141480544`. Unproved.
- The exact n=1 collision bound is proved:
  `||p||²≤(1+2u1²)/7=.2308510081<7^{-2/3}`.
- For n≥2 the u1-face bound `||p||²≤7^{-2n/3}` is still open; the n=3
  hyperplane saturates it. Nonlinear vertices exist at n=2, so the
  linear-code/Alon–Füredi proof is not exhaustive.
- Naive degree-2 PSD/SOS certificates are impossible: on
  `ker A` (dimension `7^n−5^n`) the defect form is `−||v||²<0`.  Any proof
  needs genuine positivity/copositivity or higher-order structure.

## Other status

- TRMI(1/8) remains refuted at u1 and the KKT/SOSC strengthening refuted on
  `(u1,3/5]`; only the interior global-minimizer question is open.
- H3 route remains rigorously dead; exact `ρ₂(Q)` certificates stand.
- `G_p(C7)≥θ` for `p≥0.12381820485…`; five certificate-less tensor `Q~`
  candidates remain; no `Q=3` or `Q~<θ`.
- No Shannon-capacity bound moved.
