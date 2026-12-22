# Phase 101 synthesis — n21 rank1 full-gain no-improvement proved

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no rate/record improvement; n21 rank1 full-gain
no-improvement proved, global P1 bound retracted; n24new/n30new were
closed by Phase 102; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-101 ledger: **18 entries, 0 solution claims**.

## n21 rank1 proven no-improvement

Let ℓ∈W* and use Pbad=p2+p3.  Beating the target needs
`Pbad < Pbad_max=.003547068606640794`.  Any weight≤7 row mapped
outside {0,±1} makes its ± pair bad with mass at least
`2u^7/Z=.004139693584188945`, already above the threshold.  Hence all
85 low-weight rows must map into {0,±1}.

The Pod V lead independently reconstructed a full-rank W basis and
enumerated all 3^13=1,594,323 assignments into {0,±1}; 291 survive the
weight≤7 constraints.  For those 291, the minimum full distribution
cost is `.946602015266923` at coordinate e10, versus target
`.946584634992052`, margin `+1.7380275e−5`; max p+ is
`.4968534945908336 < p*=.5260475418008435`.  Therefore for **B=n21**,
every rank1 linear functional has `G/δ < p*` and cannot improve γ21.
**Retraction:** an intermediate Phase-101 BnB claimed a global
P1max≤p* bound for n21, but the source called dfs(1,0,t) without
branching t[0]; its global P1 certificate is invalid and withdrawn.
The full-gain enumeration above is independent of it and remains valid.
Global P1max≤p* for all three B is not proved.

## n24new / n30new open

At the end of Phase 101, no rigorous full-gain bound for these two B
was completed.  Phase 102 later closed both for actual gain (not global
P1).  Best search values:
n24new p+`.4984566348240828` with p2≈.0632865 and negative gain
`G21≈−.00469987`; n30new p+`.5101904411334428` (ambient e22) and
negative/no full-gain improvement.  All found p+<p*, and no ℓ with
G>δp* or actual map/K/RREF/D/new record appeared.

## Fourier certificate withdrawn

Pod E w3’s full-subspace Fourier certificate was for a Lee-weight law
on all W, not the signed-ternary support D_B (Hamming weight); it was
withdrawn and cannot bound P1.  A Pod V w5 alternate no-weight formula
was also corrected as not the actual full-F7 Hamming transform.

Together with Phase 100 and Phase 102, the linear F2 rank1 and rank≥2
cases are closed for the three relevant B kernels (n21, n24new, n30new)
and both outer factors.  No arbitrary large-B/nonlinear map is covered,
and global P1max remains open.  All statements are recurrence-only, not
`−ln α`, capacity, or `Θ(C7)`.
