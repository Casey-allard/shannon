# Phase 102 synthesis — rank1 actual-gain closure for n24new and n30new

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no rate/record improvement; rank1 actual-gain
no-improvement closed for all three relevant B; global P1 bound open;
corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-102 ledger: **18 entries, 0 solution claims**.

## Correction to Phase 101

The Phase-101 BnB claiming a global n21 `P1max≤p*` was unsound: its
source fixed t[0]=0 (`dfs(1,0,t)`) and covered only a hyperplane,
omitting 6/7 of t-space.  That global P1 certificate is retracted.
The separate Phase-101 **full-gain** n21 enumeration (all 3^13
assignments including t0, 291 survivors, minimum cost above target)
is unaffected and remains valid.

## n24new and n30new rank1 actual-gain closure

The corrected fixed BnB (`dfs(0,0,t)`) was input-validated from raw D
and independently rerun by the Pod V lead:

- n24new: 1,226 nodes, 1,024 pruned, 21 leaves, complete;
- n30new: 6,384 nodes, 5,435 pruned, 29 leaves, complete.

All leaves have bad mass zero and P2=P3=0; max P1 is
`.496853494590847` (n24new) and `.510190441133887` (n30new).  Minimum
full costs/margins:

| B | outer | min cost | target | margin |
|---|---|---:|---:|---:|
| n24new | n21 | .9466020152669239 | .9465846349920455 | +1.7380275e−5 |
| n24new | n12 | .55732350871953 | .5572198145215739 | +1.036942e−4 |
| n30new | n21 | .9465940752990505 | .9465846349920455 | +9.440307e−6 |
| n30new | n12 | .55727613728238 | .5572198145215739 | +5.632276e−5 |

Pruned branches exceed the necessary bad-mass bound, so every
potential gain-beating functional is a leaf; hence
`G_A(ℓ)<δ_A p*` for every rank1 ℓ on W24*, W30*, for both outer
A=n21 and A=n12.  This is a **full-gain** closure, not a proof that
global `P1max≤p*` (higher-P1 functionals can have losses and be
excluded by gain).  Global P1max remains open for all three B; no
counterexample exists.

Combined with Phase 100 (rank≥2) and Phase 101 (n21 full-gain),
the linear F2 recurrence maps are now closed for the three relevant B
kernels n21,n24new,n30new and both outer factors.  Arbitrary large-B
or nonlinear maps are outside this statement.  These are
recurrence-only results, not `−ln α`, capacity, or `Θ(C7)` bounds.
*** End Patch
