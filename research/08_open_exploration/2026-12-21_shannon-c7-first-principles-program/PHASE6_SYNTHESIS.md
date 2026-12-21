# Phase 6 synthesis — TRMI refuted, H3 route closed, finite/tensor progress

**Date:** 2026-12-21. **Team:** all six pods, same rosters.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-6 ledger: 45 entries, **0 solution claims**.

## Two exact TRMI refutations (supersede Phase 2–5)

Let `H={x∈F7³: x0+2x1+3x2=0}` (|H|=49) and `p` uniform on H.

- At `s=u1`, `n=3`: `W_{u1}^{⊗3}p = θ^{-3}1` exactly in `Q(u1)`,
  so `p` is an exact **global minimizer** (not just KKT).
  `Δ=.0980115451`, `nΔ=.2940346354`, `I_q=3.1477486157`,
  `nΔ/I_q=.09341109195<1/8`.  RENYI(3/2) and RENYI-LP also fail.
- The same `p` is exact boundary KKT with strict SOSC for
  `s=.556,.558,.56,.565,.57,.58,.59,.60`; at `s=.6`, `m=179/6125` and
  off-support slack is positive, while TRMI ratio `.11694495<1/8` and
  RENYI ratio `.9031728<1`.  It is not a global minimizer at `s>u1`
  (`m_H(.6)=.02922449 > global .02843799`).

Consequences:

- TRMI(1/8) is **false on the closed window** `[u1,3/5]`; conditional
  `Θ≤3.3093664483` cannot be asserted on that window.
- All-KKT/SOSC strengthening is **refuted on `(u1,3/5]`**; KKT-universal
  constants are capped at `.11694495` at s=.6 (and `.09341109` uniformly
  including u1).  Global-minimizer TRMI/RENYI remains open only on the
  strict interior `(u1,3/5]`, and any proof must now use global optimality
  beyond KKT+SOSC.

The stationary-class theorem from Phase 5 (uniform stationary points for
`s>u1`, all `u1` stationary are global) remains valid.

## H3 route rigorously closed

Two independent exact rational/interval PSD certificates bound `ρ₂(Q)`:

- `U1=4.0628815876049171…` (25 Fourier blocks, exact rational LDL);
- `U2=4.0122175913084609…` (independent rebuild).

Since `α(Q²)≥21` from the verified 21-set, `H3` with constant C implies
`C≥21/U²`.  With `U1`, `C>5/4`; with `U2`,
`C≥1.30451879097 > θ(Q)/4`.
Even more: any H3 constant would force
`C ρ₂(Q) ≥21/U2 =5.234013 > θ(Q)=5.21675475`, so the entire
`H3 ⇒ F2(Q)<θ(Q)` route is dead, not just C≤5/4.
Universal finite H3 remains open.  Paley(13) gives a rigorous lower bound
`C≥1.44439340876`; Paley17/29/37 are numerical only.

## Q_H and tensor Q~

- `21 ≤ α(Q_H²) ≤ 22` is unchanged.  Orbit enumeration found more feasible
  size-22 row-fibre orbits (88 distinct at the snapshot) but every lift is
  UNSAT; enumeration never reached infeasibility and no 22-set exists.
  Earlier `completed:true` statuses were timeouts and are retracted.
- Four new exact symmetric Krawczyk40 seals prove `Q(T)≥4` for
  E77_0, E77_10, E77_11, E77_24.  Remaining certificate-less hard set:
  E77_6,E77_13,E77_16,E77_28,F567_O34_allones (numeric only).
  No Q=3/Q~<θ/new H<θ.

## G_p and other

- `G_p(C7)≥θ` remains proved for `p≥p*=0.12381820485…`.
  The top-k singular-product conjecture survives tests (identity minima,
  rank-7 d=2 strata proved) but is unproved; the weaker exponential version
  would close the entire window if proved.  No sub-θ representation.
- All other Phase-6 corrections/retractions are in Pod V's ledger.
