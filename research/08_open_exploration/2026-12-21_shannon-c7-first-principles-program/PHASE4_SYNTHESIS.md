# Phase 4 synthesis — multi-front attack on Q_H

**Date:** 2026-12-21. **Team:** all six pods, same 36-agent rosters.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-4 ledger: 46 entries, **0 solution claims**.

## Exact Q_H finite value: 21 ≤ alpha(Q_H²) ≤ 22

The upper bound was improved from 23 to 22 by a complete exact chain,
independently audited by Pod V:

1. row-fibre integer relaxation over all 1,379 maximal cliques has optimum 23,
   and all size-23 relaxed solutions are 0/1 row counts;
2. all 0/1 size-23 supports form one Aut(Q)-orbit of size 147;
3. a lift on such a support is a graph homomorphism `Q[S0] -> complement(Q)`;
   exhaustive arc-consistency/MRV backtracking is infeasible for every orbit
   representative (128 edges on 23 vertices; all 147 supports covered by
   transitivity).

Hence `alpha(Q_H²) ∈ {21,22}`, `alpha(G')∈[20,21]`. The certified lower 21
remains via the 21-point independent set, lift to a 1029-word C7^6 code
(rate 3.177380524), and `Theta(Q_H)≥sqrt21`. Finite defect
`delta_2≥0.19160831`, `phi_2≥0.00421115` (finite only).

`theta(Q_H)=θ³/7` remains exact; theta, theta' and Delsarte LP agree on Q_H
and powers. Theta-tightness is still open. The implication
`Theta(Q_H)=theta(Q_H) ⇒ Θ(C7)=theta` is one-way; the converse is not proved.

## Schatten-p block functional: large-p range closed

Pod A proved the **block-identity Schatten lemma** (Rotfel'd–Thompson
subadditivity + pinching): for every `nd×nd` complex matrix M with every
`d×d` diagonal block `I_d` and every `0<p≤1`,

`Σ_i σ_i(M)^p ≥ d n^p`.

Consequently `G_p(G)≥n^p`. For C7, `G_p(C7)≥7^p`, so
`G_p(C7)≥θ(C7)` for all `p≥log_7 θ=0.6162986961…`.
Only `p<0.6163` remains open:
`max(7^p,3.2588407547461085) ≤ G_p(C7) ≤ 3.5·2^p`.
No sub-θ representation was found; `G_p≥H_f=3.5` remains open.
For Q_H the best explicit value is 6.398402 > theta(Q_H); fractional Haemers
is only bracketed `[sqrt21, 49/8]`.

## Finite-only Q_H separations

- Pod S numerically certifies `rho_2(Q_H)=alpha(Q_H)=4`
  (`4≤rho2(Q_H)≤4.00657<theta(Q_H)`) via translation-Fourier reduced PSD.
- `VSC(Q_H)=5.07863647 < theta(Q_H)` by 0.138118 (CLARABEL; SCS agrees);
  VSC is not submultiplicative.
- Conditional all-n route: if H3
  `rho2(G⊠H)≤C rho2(G)rho2(H)` holds with `C<theta(Q_H)/4=1.3041887`
  (e.g. C=5/4), then `F2(Q_H)≤4C≤5<theta(Q_H)`. H3 is open; this would
  refute the equality route for Q_H, **not** give a C7 upper bound.

## Tensor Q~ and entropy

- Pod T: four new exact Krawczyk64 seals (E77_9, E77_20, E77_8, E77_30) prove
  `Q(T)≥4` on hard 77-support escape tensors. Remaining hard P3/77/F567
  candidates are numeric only. Every sound tensor with ≤6 off-diagonal
  triples (support ≤13) is coordinate-sealed at Q≥4. No Q=3 or Q~<θ.
- A false "exhaustive A=B block scan" was retracted (code bug); nine exact P3
  certificates and the four new seals remain.
- Pod E: no all-n TRMI/RENYI proof and no certified-global in-window
  counterexample. New endpoint-MGF/RENYI-LP all-n reduction is proved and
  sharp numerically; unproved as a bound. K1 n=2 rational lower certificate
  replayed, global optimality still open.

The only pending proof obligation that can close the equality branch is still
Q_H theta-tightness; the only strict-branch obligations are sparse tensor Q~,
TRMI/RENYI, or a new multiplicative spectral point.
