# First-principles program on Θ(C7): state after 57 rounds

**Date:** 2026-12-21. **No solution has been found.**
The certified corridor is unchanged:

`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 7/(1+2u1) = 3.3176672073940954`

where `u1=1/(2cos(π/7))=.5549581320873712` and
`u1³−2u1²−u1+1=0`.  The lower bound is the independently audited d=700
C23 witness; the upper is Lovász theta.

## What would count as a solution

- A new upper bound below `ϑ(C7)`, or
- a matching lower bound/equality proof for `ϑ(C7)`, or
- an exact determination of `Θ(C7)` by another mechanism.

None of these has been achieved.  All finite numerical checks below are
comments on candidate relaxations, not proofs about `Θ(C7)`.

## The entropy reduction (the surviving frontier)

For `p≥0, Σp=1` on `F7^n`, `W_s=I+sA(C7)`,
`m_n(s)=min pᵀW_s^{⊗n}p`, `L_n=−ln m_n`,
`Δ_n=(H(p)+ln m_n)/n`, and q the tilt of p by W_s:

- `H−L = Σ_i E H(q_i) − nΛ_n ln(1/s) ≥ 0` (chain rule).
- A uniform β>0 with `nΔ_n ≥ β I_q` (weak TRMI) for all n,s and global
  minimizers would give a strict upper bound
  `Θ(C7)≤θ exp(−∫x_β ds/s)<θ`.
  Known conditional constants β=1/16→3.314148, 1/32→3.316136,
  .005→3.317483 are **conditional and unproved**.
- The valid hierarchy is
  `H−L ≥ R_phi = ΣEφ(C_i)−target ≥ R2 = ΣE[−ln C_i]−target ≥ R_J`
  (with the relevant Jensen inequalities; `R_rep≤R2` etc.).  `R_full` is a
  separate relaxation and is **not** universally ordered below R_J/R2:
  Phase-67 stress tests found R_J<R_full in 128/504 and R2<R_full in 67/504
  small random codes.  Only the chain above is used as a theorem.

Positivity history:

- `R_full` has a rigorous finite counterexample at n6 (K, Rfull=−.065347).
- `R_J` has counterexamples at n6 K* (`−.020398`) and larger crystals.
- **`R2` positivity is false at n12:** primary swap witness has
  `R2=−.091654324888`, `R_phi=+.631184166760`, `H−L=+1.176138541482>0`;
  a second witness gives `R2=−.012314902275`; the most negative tested is
  `−.098152577055`.  This is a real refutation of the R2 relaxation, not
  of the true gap.
- **`R_phi` is positive on every tested crystal; no R_phi≤0 is known.**
  It is now the sole live positive entropy relaxation.  It is unproved
  uniformly in n, and even uniform positivity would not by itself give
  the linear weak-TRMI estimate needed for an asymptotically strict upper
  bound.

## Current tested R_phi values

| n | best tested R_phi | R2 there | per-coordinate |
|---|---|---|---|
| 3 | .152490662954 | .081251211089 | .050830221 |
| 6 | .296847404346 | .171954789950 | .049474567 |
| 9 | .418965287217 | .142756565792 | .046551699 |
| 12 | .559088280290 | .334066366979 | .046590690 |
| 15 | .687484956051 | .425035448063 | .045832330 |
| 18 | .820148703660 | .521008356505 | .045563817 |
| 21 | .946897810168 | .603579007197 | .045090372 |
| 24 | 1.099388473121 | .684830218285 | .045807853 |
| 27 | 1.239113990877 | .663764922297 | .045893111 |
| 30 | 1.365633219567 | .756864098830 | .045521107 |
| 33 | 1.504221318888 | .949563264532 | .045582464 |
| 36 | 1.634382766219 | 1.028614455260 | .045399521 |
| 39 | 1.767046513828 | 1.124587363702 | .045308885 |
| 42 | 1.893795620336 | 1.207158014393 | .045090372 |
| 45 | 2.046286283290 | 1.288409225482 | .045473029 |
| 48 | 2.185781923227 | 1.277872455335 | .045537123 |
| 51 | 2.312531029736 | 1.360443106027 | .045343746 |
| 54 | 2.451119129056 | 1.553142271729 | .045391095 |
| 57 | 2.581280576387 | 1.632193462457 | .045285624 |
| 60 | 2.713944323996 | 1.728166370898 | .045232405 |

These are finite candidates, not global lower bounds.  n21 and n42 share the
lowest tested per-coordinate value (.04509037).  R_phi can be lowered
appreciably by non-product coupling/order but every tested value remains
positive.

Phase 94 replaced n30 by the F2-mixed record `1.36563321956745` (delta `.00022987781738`), which lowers n48 and n51 and every n30-derived periodic record: the n=30+21k and n=48+21k chains are lowered by the same delta up to n300 (26 lengths). The earlier Phase-91 n=27+21k and n=9+21k families are superseded where they overlap these chains; n27, n57 and n60 remain unchanged. See `PHASE94_SYNTHESIS.md`.

## Other exact finite results worth retaining

- n9 best R2 `.006290758767` (now irrelevant to positivity because R2 can
  be negative at n12).  A rigorous third-moment interval certificate at
  that baseline gives `R2≥.006262318627`; baseline-only, not all-n.
- `α(Q_H²)=21` exactly for a 49-vertex quotient Q_H of C7³;
  `θ(Q_H)=5.216754752741`.  `Θ(Q_H)=θ(Q_H)` would imply
  `Θ(C7)=θ(C7)`; θ-tightness is open.
- P4 random LP vertices were sampled (best R2 `.904327574`); they are
  worse than known n4 crystals.  P5 yielded no LP vertex (timeouts).
- α(C7⁴) is not 108; the authority range 108≤α≤112 (Lean 114) must not be
  misused.

## Mechanisms closed by audit

Early/classical families: H3 route, weighted-C5, SDP/SOS relaxations,
EV/entropy restrictions, G_p below threshold, TRMI(1/8), tensor Q~
candidates.  Later: Bellman/finite-type closure (30 probability patterns,
not 4), abstract negative type cycles (nonrealizable type-merging
artifacts), scalar pointwise entropy lower bounds (mathematically capped
at R_phi), entropy budget from the P-channel (`H≥.889492n`, too weak),
and SDPI (η=1.043697>7419 needed).  None gives an all-n proof or a true
counterexample.

## Proof status and next obligation

The missing lemma is a **uniform lower bound of the right order** for
H−L (or for R_phi).  Finite positivity at individual n does not settle
the asymptotic capacity.  Candidate directions must either prove such a
uniform estimate or construct a genuine all-n counterexample to the
entropy relaxation.

Full per-round audit trail: `PHASE0..PHASE56_SYNTHESIS.md` and the
corresponding `runs/phase*/` directories; audit claims are in each
`pod_v_verify/` ledger.  The goal remains active; no solution is claimed.
