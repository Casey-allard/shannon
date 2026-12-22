# Phase 39 synthesis — general n21 hitting plane constructed; no R2 drop

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-39 ledger: 29 entries, **0 solution claims**.

## General 7D n21 hitting plane

Pod S w1 constructed a genuine non-block systematic 7×21 hitting subspace
`G=[I7|C14]` by randomized greedy set cover on 78,124 bad systematic
vectors (pool 12,000, residual sequence down to 0).

Pod V independently:

- enumerated all 823,542 nonzero coefficients: **0 hitting bad** (rank 7);
- recomputed the D-trie: `D=K⊥∩{−1,0,1}^21` size 9533,
  `E[a]=8.334282936`, `C_full=.018688330383`, `target=4.907747567`;
- confirmed `R2=1.082317860029`, `R_phi=1.594580738673`,
  `R_J=.786685063193`, `R_full=−.927891573025`
  (R_full negative is allowed relaxation; true gap
  `H−L=2.058242447593>0`).

These metrics are far above the best known n21 values
(`R2=.050201623218`, `R_phi=1.011856245252`) and the n9 minima
(`R2=.006290758767`, `R_phi=.429682791149`).  No general-K drop.

Pod E’s greedy/repair attempts failed to reach 0 uncovered (best partial
4 or 10); Pod S w4 random greedy stuck at 222–228.  Pod S w2 shear and
swap searches also found no lower value.  The covering arithmetic was
corrected: expected uncovered under iid 21 columns is
`823542(5/7)^21=703.067469`, not 233; `m*≈40.48` columns would be needed
for E[U]<1 under independence, though structural correlations help.

No R2/R_phi counterexample and no below-n9 value; the n9 minima stand.
