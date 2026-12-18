# Wave-2 correction — F04-C1 is not a finite decider

**Date:** 2026-12-18. **Status:** lead correction of the wave-1 record.  The frozen
wave-1 agent messages are not edited; this file records what is wrong in them and what
survives.  The main campaign README links here.

## 1. What wave-1 claimed

- F04-C1 (`wave1/cards/F04.json`, expert): for a graph G let
  `nu(M)=#{i: lambda_i(M)>=1}` over real symmetric **fitting** matrices of G,
  `nu_n(G)=min_M nu(M)` on `G^{boxtimes n}`, and `kappa(G)=liminf_n nu_n(G)^{1/n}`.
  It correctly said the claim to test is an all-`n` bound `nu_n <= C lambda^n`, and
  correctly said "a single level never decides kappa".
- The F04 red team (`wave1/redteam/F04.json`) "corrected" that to:
  **"nu2=11 gives kappa <= sqrt(11) < theta, hence Theta<theta outright"**; and
  INT-1/INT-3 repeated the "nu2=11 decides" line and promoted F04-C1 to the portfolio's
  strongest finite decider.  The red team also rewrote the bracket from `10<=nu2<=12`
  to `11<=nu2<=12`.

## 2. The error

The inequality `kappa <= sqrt(nu2)` is not true.  The inertia bound is documented as
**only supermultiplicative** (Gao–Gribling–Li, arXiv:2107.02567: "Although the inertia
bound is only supermultiplicative ..."); for the weighted-inertia number
`n_{>=0}(G)` (which equals `nu_1(G)` here) the product inequality goes the other way:

```
n_{>=0}(G boxtimes H) >= n_{>=0}(G) * n_{>=0}(H)   (supermultiplicative, not sub-)
```

A direct sanity check is C5: the wave-1 card's own exact calibration is
`nu_1(C5)=2` (`M=I-0.6 A_C5`, eigenvalues -0.2, 0.629 x2, 1.971 x2) and
`nu_2(C5)=5` (`M=I-(A x I+I x A)+2 A x A`, 5 of 25 eigenvalues >=1).  If the bound were
submultiplicative one would need `nu_2 <= nu_1^2 = 4`, which is false (`5>4`).

If `a_n=nu_n`, supermultiplicativity implies `kappa = sup_n a_n^{1/n}` (Fekete), so a
finite value is a **lower** bound on `kappa`, not an upper bound.  A single level can
never decide `kappa` after all — the expert's original sentence was correct.

For completeness: `alpha(G^n) <= nu_n(G)` is sound (Cauchy interlacing on an independent
set where `W[S]=0`), so `Theta(G) <= kappa(G)` is a valid all-n upper bound.  But that
does not turn a small `nu_2` into an upper bound on `kappa`; one would need a sequence of
upper bounds on `nu_n` for all `n` (or a genuinely submultiplicative comparison).

## 3. Restored bracket for the n=2 number

The correct known bracket is

```
10 = alpha(C7^2) <= nu_2 = n_{>=0}(C7^2) <= 12.
```

- Lower bound 10: `alpha(C7^2)=10` is an exact record value, and the inertia bound
  `alpha <= n_{>=0}` gives `nu_2 >= 10`.
- Upper bound 12: the translation-invariant fitting matrix with symbol parameters
  `(a,b,c,d)=(-3,5,-4,-4)` gives a W with exactly 12 nonnegative eigenvalues; this is now
  certified exactly by an integer characteristic polynomial + factor/Sturm root count
  (`wave2/checks/inertia_witness_exact.py`, result
  `wave2/checks/results/inertia_witness_exact.json`: `charpoly` degree 49,
  `multiplicity_positive_roots_W = 12`, endpoints at 0 and 1 nonzero).
- The claimed lower bound `nu_2>=11` came only from `Theta<=kappa<=sqrt(nu2)`, so it is
  withdrawn; `nu_2>=11` is **not** currently proved (our numerical search found no
  negative `lambda_k` for k=10,11,12, but that is not a certificate; see
  `wave2/checks/results/inertia_search.json`).

The F04 expert's original `10<=nu2<=12` bracket was therefore right.

## 4. What survives and what is dead

- **Survives:** the definition `n_{>=0}(G)` and the valid inequality
  `Theta(G) <= kappa(G)`; the exact n=2 witness; the exact C5 calibration.  (A single
  matrix tensor power can also give an explicit upper bound on `kappa`; the record's
  §2.2 "Cramér" family gives rate 5 on C7, but this is only a particular family and is
  not needed here.)
- **Dead as a route:** the claim that computing `nu_2(C7^2)` (or any single level) can
  decide `Theta(C7) < theta`.  The finite-level inertia number is not a decider; this is
  the same fixed-level trap as VSC/tracial/Lasserre.
- **Open, not currently actionable by this route:** an n-uniform upper bound on
  `n_{>=0}(C7^n)` that would prove `kappa<theta`; no such bound is known.  The inertia
  bound is a valid upper-bound family but has no known sub-θ engine.

## 5. Consequence for the wave-1 portfolio

With F04-C1 withdrawn as a "finite decider", the wave-1 portfolio has **no** finite
decider.  The remaining entries are recorded theory / finite diagnostics / one local
obstruction, exactly as INT-2 said.  The only new formal object still standing is the
X12 four-point/flag cone cluster (n=2 numerical θ-tight).  Wave 1's "strongest finite
decider" ranking is retracted; the correction does not change the corridor or any actual
bound on Θ(C7).
