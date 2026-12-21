# Phase 3 synthesis — focused Q_H round

**Date:** 2026-12-21. **Team:** Pod L + Pod V, same 6-agent rosters.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-3 ledger: 52 entries, **0 solution claims**.

## The main advance: rigorous alpha(Q_H²) interval

`21 ≤ alpha(Q_H²) ≤ 23`, exact value open in `{21,22,23}`.

- **Lower 21:** explicit non-product 21-point independent set in Q_H²,
  independently verified zero conflicts (210 pairs). It lifts to a verified
  1029-word C7^6 code with rate `1029^(1/6)=3.177380524` (still below the
  certified C7 lower bound). Also `alpha(Q³)≥84`, so `Theta(Q)≥sqrt21`.
- **Upper 23:** all 1,379 maximal cliques of Q_H (49 size 8 + 1,330 size 7)
  were enumerated. For a code S in Q_H², row-fibre counts `m_x=|S_x|` satisfy
  `Σ_{x∈C}m_x≤alpha(Q)=4` for every maximal clique C. The resulting 49-variable
  integer LP has optimum 23 (HiGHS; independently reproduced), giving
  `alpha(Q²)≤23`. The simpler 49 size-8 clique-translate bound gives 24.
- **Retraction:** Pod L's `exact_alpha_q2_milp` claimed alpha=24; it contained
  only 98 fibre inequalities and omitted all 444,588 Q² conflict edges; its
  24-word set has 76 exact conflicts. Withdrawn; only the relaxation bound 24
  survived before the independent upper-23 proof.

## What this does and does not imply

The conditional implication is **one-way only**:

`Theta(Q_H)=theta(Q_H)  ⇒  Theta(C7)=theta(C7)`,

via coset lift and `Theta(C7) ≥ (7 Theta(Q_H))^{1/3}`.
Equivalently, `Theta(C7)<theta ⇒ Theta(Q_H)<theta(Q_H)`.
The converse `Theta(C7)=theta ⇒ Theta(Q_H)=theta(Q_H)` is **not proved**; an
earlier “iff” wording was corrected.

`theta(Q_H)=theta(C7)^3/7=5.216754752740535` remains exact, and
`theta(Q_H²)=theta(Q_H)²=27.214530150240957`; Delsarte LP, theta' and theta all
agree on Q_H and powers. No theta-rate all-n family and no multiplicative upper
bound below theta(Q_H) were found. `Theta(Q_H)∈[sqrt21,5.21675475]`.

The 1,672-vertex auxiliary graph G'=Q_H² minus a closed neighborhood has
`alpha(G')∈[20,22]`, clique number 64, 45 vertex orbits, 42,816 pair orbits,
and its symmetry-reduced theta SDP (27 PSD blocks) was constructed but not
solved.

Thus Q_H remains a live conditional equality target, but its theta-tightness
is still open. No finite `alpha(Q_H²)` bound is a Theta bound.
