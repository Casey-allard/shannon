# Phase 98 synthesis — recurrence rate no improvement; restricted closure theorem

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no new rate or record; recurrence baseline holds;
corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-98 ledger: **5 entries, 0 solution claims**.

## Baseline remains

The recursive F2+additive recurrence rate from Phase 97 stays
`γ21=0.0450754588091453278950621047272676807100671097336…`.
Pod E w3 proved a **restricted closure theorem** PASS86/86: for closure
words built from the current atoms plus single-column coordinate F2
with outer A∈{n12,n21}, every word has pmax≤p* and
`R_phi(n)/n ≥ γ21`.  This is a statement about that recurrence family,
not a Shannon-capacity or `Θ(C7)` bound.

## Near misses and spectra

- Full small outer coset spectra: n3,n6,n9,n15,n18 have δ=0.
  n12's nonzero coset gives rate `.04643498454348`, worse than γ21.
- New nested bases as outer A: n24new,n30new,n36new,n39new have δ=0;
  n33new has δ=δ21 but rate `.045572974051866`; n42new is the closest:
  `Rmin/42=.045069154504223` is ideally below γ21, but achieving it
  requires effective low-coset probability
  `p≥.5552415911466334>p*=.526047541800844`.  Its effective rate at p*
  is `.04507587262524`, above γ21 by 4.14e−7.
- n63's lower-bound-only ideal/effective rates
  `.04506677719` / `.04507339347` are unconfirmed and not records.
- Multi-coset/multi-column searched maps gave no lower: best rank-1
  B=n24new j13 effective rate `.04507628644`; exhaustive 1,656 rank-1
  pairs were worse; random rank≥2 had far too much bad-coset mass.
  General rank≥2/nonlinear maps were not exhaustively excluded.

No actual U/K/rank/D/hit candidate with a strictly lower effective rate
was verified.  `R_phi` remains positive and the sole live positive
entropy relaxation.
