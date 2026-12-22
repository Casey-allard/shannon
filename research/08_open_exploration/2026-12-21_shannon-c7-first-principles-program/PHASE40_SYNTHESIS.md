# Phase 40 synthesis — local optimization of general n21 covers

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-40 ledger: 30 entries, **0 solution claims**.

## General n21 cover local improvements

Starting from the Phase-39 general G (R2 `1.082318`, R_phi `1.594581`),
local Grassmannian/hitting-preserving searches produced genuine but modest
improvements:

- Pod S w2: all 210 single coordinate swaps; best R2 `.840675` (swap
  coords 2↔15), R_phi `1.413064`; best R_phi `1.395717` (swap 1↔15),
  R2 `.858278`.
- Pod E w2: best column permutation R2 `.917220`, R_phi `1.564870`.
- Pod E w1: best reverse permutation R2 `.980511`, R_phi `1.399381`.
- Pod E w4 / Pod S w4: small perturbations; best R_phi `1.584913`.
- Pod S w4 found a new general greedy cover (D `8609`, R2 `1.035292`,
  R_phi `1.555507`), improving the seed but not the best swapped cover.
  Two more residual-zero covers were built but not evaluated.

All improvements remain far above the n21 direct minima
`R2=.050201623218`, `R_phi=1.011856245252`, and far above the n9 minima
`.006290758767` / `.429682791149`.  No R2/R_phi≤0 or below-n9 result.

Coverage is limited (one seed plus single swaps/perms/edits; some covers
unevaluated); no global optimization or proof.  No Θ(C7) bound moved.
