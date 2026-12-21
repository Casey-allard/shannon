# Phase 5 synthesis — TRMI stationarity, α(Q_H²), H3, Schatten-p

**Date:** 2026-12-21. **Team:** all six pods, same 36-agent rosters.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-5 ledger: 46 entries, **0 solution claims**.

## Q_H

Rigorous finite bound unchanged: `21 ≤ α(Q_H²) ≤ 22`; exact value still open.
Pod L tested 75 distinct Aut(Q)-orbits of size-22 row-fibre patterns; all
corresponding graph lifts are UNSAT, but the orbit enumeration is incomplete,
so this is partial coverage, not a proof of `α=21`. No 22-set found.
Theta-tightness remains open; the one-way implication and numerical
theta-tightness picture are unchanged.

## H3 for ρ₂

- Prior Phase-4 claim that `C≤5/4` settles Q_H is **not rigorous**: the upper
  bound `ρ₂(Q)≤4.0065661` is a numerical SDP residual, not an exact PSD
  certificate. The exact statement is the disjunction
  `ρ₂(Q)≥4.0987803` OR `H3 with C≤5/4 fails`.
- Exact universal lower bound remains `C≥5/4` (from C5²); if `ρ₂(Q)=4`
  exactly then `C≥21/16=1.3125`. Numerically, the 21-point Q² code plus the
  numerical `ρ₂(Q)` bound gives `C≥1.30820158`.
- New proved **size-dependent** bound:
  `ρ₂(G⊠H)≤min(|G|/ρ₂(G),|H|/ρ₂(H))·ρ₂(G)ρ₂(H)` (slice marginals).
  This is linear in vertex counts, not a universal constant.
- Universal finite H3 remains open; no unbounded-ratio falsifier found.

## TRMI(1/8) and stationary distributions

- Random **non-stationary** distributions violate TRMI by large margins;
  stationarity/KKT is essential.
- Stationary class `W_s^{⊗n}p=m1` is now solved for every `n`, `s∈(u1,1]`.
  For `s>u1`, W_s is invertible, stationary `p=7^{-n}1` is uniform, and
  TRMI/RENYI(3/2)/RENYI-LP hold with large margins (8Δ_n≥5.973>ln7≥I_q/n).
  At `s=u1`, every stationary point is a global minimizer; the remaining
  face inequality reduces to an all-n entropy/collision floor
  `Δ_n≥log(theta)/8=.1499077359` (or `q_x≤theta^{-n/8}`), still open.
- KKT class (support boundary for `s>u1`) is not refuted and not proved.
  Exhaustive rational KKT audits n=1 (all 127 supports at 11 rational s),
  n=2, n=3 show 0 violations; S62 is the binding near-tight point
  (TRMI ratio .1272978422, margin +.00229784 over 1/8).
- No certified-global counterexample in the window; global optimality of
  candidate minimizers remains open.

## Schatten-p G_p

Pod A improved the proved range:

`G_p(C7) ≥ B(p)=2^{p−1}(5+2^p)`

for all `0<p≤1`, and `B(p)≥θ(C7)` iff
`p≥p*=0.1238182048518635…`. The proof uses Rotfel'd–Thompson subadditivity
plus arbitrary-orthogonal-projection pinching `||E(M)||_p^p≤k^{1−p}||M||_p^p`
on the partition `{0,2,4,5} ⊔ {1,3,6}` and exact component additivity.
Only `0<p<p*` remains open:
`max(B(p),3.2588407547461085) ≤ G_p(C7) ≤ 3.5·2^p`.
No sub-θ representation found. A new open conjecture: the product of the
top `ceil(7d/2)` singular values of any d-representation is ≥1; it would give
`G_p(C7)≥7/2` for all p.

## Tensor Q~

Eleven new exact rational `A=B` block-ansatz seals prove `Q(T)≥4` for
P3rec6, P3rec8, P3rec9, P3rec10, P3rec11, P3rec13, P3rec15, E77_2, E77_7,
E77_17, and coordblock_p3_23_ones. All hard P3 escape candidates are now
sealed. Remaining certificate-less hard set is nine:
E77_0,6,10,11,13,16,24,28, F567_O34_allones. The Phase-5 screens found no
Q=3 witness, no Q~<θ, no new admissible H<θ.

The equality branch still needs Q_H theta-tightness; the strict branch still
needs a new all-n upper mechanism (TRMI/RENYI, a new spectral point, or a
tensor Q~ advance).
