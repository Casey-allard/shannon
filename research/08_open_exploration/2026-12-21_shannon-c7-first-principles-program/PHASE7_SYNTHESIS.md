# Phase 7 synthesis — weak TRMI survives; linear-code face solved

**Date:** 2026-12-21. **Team:** Pods E,S,L,V; same rosters.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-7 ledger: 39 entries, **0 solution claims**.

## The weak-TRMI reduction

TRMI(1/8) is refuted on the closed window, but this does **not** kill the
entropy route. Conditional theorem (rigorously checked):

> If there exists one uniform `β>0` such that
> `nΔ_n(s;p)≥β I_q(s;p)` for all `n`, all `s∈[u1,3/5]`, and all global
> minimizers, then `Θ(C7)≤θ exp(−∫_{u1}^{3/5} x_β(s)ds/s)<θ`,

where `x_β(s)` is the smaller root of
`F_s(x)+β x ln(1/s)=β L1(s)`.

Verified conditional numbers (still conditional on the unproved
all-minimizer inequality):

| β | conditional Θ upper |
|---|---|
| 1/8 | 3.3093664483 |
| 1/16 | 3.3141480544 |
| 1/32 | 3.3161364819 |
| 0.09 | 3.3121615592 |
| β0=.0817265571 | 3.3127793430 |
| .005 | 3.3174837906 |

The exact `u1` hyperplane global minimizer gives ratio `.09341109195`, so a
closed-window uniform β must be ≤ that. Thus **any positive constant below
.0934 suffices**; .005, 1/32, 1/16 are the easiest immediate targets.
No proof for all window global minimizers was found, and no certified-global
counterexample with smaller ratio was found.

## What was proved: linear-code u1 family

The `u1` global minimizers from linear codes are now understood.

Let `K≤F7^n` be linear such that every nonzero codeword has some coordinate
in `{3,4}` (the zero modes of `W_{u1}`), and let `p` be uniform on `H=K⊥`.
Then `p` is an exact global minimizer at `u1`. A new polynomial-method rate
bound (Alon–Füredi) proves `dim K≤n/3`; direct sums of the n=3 block
`span(1,2,3)` attain equality. For every such `p`,

`R=nΔ/I_q ≥ [(2/3)ln7−lnθ]/lnθ = 0.08172655709… > 1/16`.

So **TRMI(1/16) is proved for all uniform linear-code `u1` global
minimizers**. The linear family cannot drive the ratio to zero. Direct sums
attain `.09341109`. The exact minimum over all `K` is not proved.

## Remaining gaps

- Non-uniform points of the `u1` face (`p∈ker R_n∩Δ`) are not classified.
- Global minimizers for `s>u1` are not in `ker R_n∩Δ`; the linear-code and
  face-floor arguments do not apply there. A sufficient unproved entropy
  floor is `H(p)≥(2/3)n ln7` for all window global minimizers; known
  candidates satisfy it, but it fails at s=.7 crystals outside the window.
- No weak-TRMI proof for all global minimizers and no ratio→0 counterexample.

## Other carried results

- `α(Q_H²)` remains rigorously in `{21,22}`. The canonical union of size-22
  row-fibre orbits is 90; all lifts are UNSAT, but the exact MILP never
  reached infeasibility, so `α=21` is not proved. No 22-set exists.
- H3 route remains rigorously dead; exact `ρ₂(Q)` certificates stand.
- `G_p(C7)≥θ` for `p≥0.12381820485…`; the bottleneck is now the entropy
  route rather than G_p.
- Tensor Q~ remains with five certificate-less hard candidates.
