# c7-l-w2 — Phase 4: adapted isotypic bases and attempted theta(G') SDP

Worker `c7-l-w2`, Pod L (`task-66`). Read `PHASE3_SYNTHESIS.md` and my
Phase-3 outputs. Wrote only under this Phase-4 member dir.

## 1. Completed object: adapted isotypic bases of G' under G0

`G'=Q^2[Nbar(0)]`: 1672 vertices, 444588 edges, `G0=Stab(0)` of order 72
`=(C6 x C6) ⋊ S2`. The permutation representation decomposed in Phase 3 into
27 irreps (12 one-dimensional, 15 two-dimensional).

**New in Phase 4:** the adapted orthonormal bases were constructed
(`scripts/gprime_bases_fast.py`), using Fourier projectors over the abelian
normal subgroup `N=C6 x C6` (order 36) instead of the full order-72 group:

- for a character pair `a!=b`, `E_{a,b}` and its swap image `E_{b,a}` form
  the 2-d isotypic component; adapted vectors `V0=B_{a,b}`, `V1=S B_{a,b}`;
- for `a=a`, the swap involution splits `E_{a,a}` into the two 1-d
  irreps `(a,+1),(a,-1)`.

Full basis: 1672 orthonormal columns in `C^1672`; measured
`max|B^H B - I| = 6.36e-14` (`outputs/gprime_bases_fast_stdout.txt`).
`Σ d m = 1672`, `Σ m^2 = 42816` (the commutant dimension), 12+15 blocks.
Stored in `outputs/gprime_adapted_bases.npz` (29 MB) and
`outputs/gprime_adapted_bases_meta.json`. `outputs/gprime_edge_orbits.npz`
caches the 6759 edge-orbit structure (444588 undirected edges).

So the theta primal SDP of `G'` is exactly the 27-PSD-block SDP in the
`S_rho` variables described in Phase 3 (42816 real variables, 6759
edge-orbit equalities; total PSD side 1672).

## 2. theta(G'): still NOT solved; rigorous bounds

I implemented a matrix-free log-det barrier solver for the **dual** theta SDP
(`scripts/gprime_theta_barrier2.py`):
`M(y,lambda)=yI-J+E_lambda >= 0`, with blocks
`S_rho=yI_m - a_rho a_rho^H + V0^H E_lambda V0`, `a_rho=V0^H 1`, and
gradient through `Z=sum_rho d_rho V0 S_rho^{-1} V0^H`.

Status: the barrier start `y=2000, lambda=0, mu=0.1` is strictly feasible;
one outer L-BFGS stage produced a dual-feasible interior point with
`y≈1915.0` (block min eigenvalue ≈244 >0), far too weak to improve on the
trivial theta bound. The optimisation stalled (only 9 gradient evaluations
in the first outer stage, ~127 s) and was stopped by the round timeout; no
useful dual certificate was obtained. Hence:

```
20 <= alpha(G') <= theta(G') <= theta(Q^2) = 27.214530150240957.
```

(`alpha(G') in [20,22]` from Phase-3 synthesis: verified 21-set in Q^2 gives
α(G')≥20; row-fibre upper gives α(Q^2)≤23 hence α(G')≤22; also
`Theta(Q) >= sqrt(21)=4.58257569495584`.) The target `theta(G')<26` (which
would give `alpha(Q^2)<=25`) is weaker than the already-known `alpha(Q^2)<=23`;
`theta(G')<=21` for `alpha(Q^2)<=22` was not approached. No exact/numerical
theta(G') value is claimed.

The 42816-variable/6759-constraint full block SDP remains open; the barrier
implementation is available for continuation with better conditioning /
warm start / Newton steps.

## 3. Fractional Haemers / other multiplicative bounds

Pod A is also tasked on fractional Haemers, so I did not duplicate a heavy
search. Using the Bukh–Cox `(n,d)`-representation definition (`H_f` is
multiplicative, `Θ<=H_f<=H`):

- `alpha(Q)=4`, `omega(Q)=8`, `theta(Q)=5.216754752740535`;
- `Theta(Q)>=sqrt(21)=4.58257569495584` (verified 21-set in Q^2);
- `H_f(Q;F) <= chi_f(complement Q) = 49/omega(Q) = 49/8 = 6.125`
  (Theorem 8 of Bukh–Cox; fractional clique cover =6.125).
- Thus `4.582575695 <= Theta(Q) <= H_f(Q;F) <= 6.125`; a refutation of
  theta-tightness needs `n/d<5.21675475274`. No such presentation was found
  in my Phase-2/3 probes (d=1 rank<=5; only symmetric F2 `M=BB^T` rank<=5
  excluded), and no new multiplicative functional below theta(Q) was found.
- `H_f(Q)<theta(Q)` remains open; the gap [4.5826,5.2168) is not excluded.

## 4. Bottom line

- New complete exact object: 1672-column adapted isotypic basis for G'
  (orthonormality 6e-14), with edge-orbit cache.
- No theta(G') value or `<26` certificate; no new alpha(Q^2) improvement
  (current source-level interval is [21,23] from Phase 3).
- No fractional-Haemers or other strict multiplicative bound below theta(Q).
- Any strict Q/G' bound would refute only the finite theta-tightness
  candidate, not prove `Theta(C7)<theta`.

## 5. Files

- `scripts/gprime_bases_fast.py` — constructs adapted bases (N-Fourier
  method; completed 1672 columns).
- `scripts/gprime_theta_barrier2.py` — optimized sparse matrix-free dual
  log-det barrier attempt (stopped; weak feasible y≈1915).
- `outputs/gprime_adapted_bases.npz`, `gprime_adapted_bases_meta.json`,
  `gprime_edge_orbits.npz`, `gprime_bases_fast_stdout.txt`,
  `gprime_theta_barrier2_stdout.txt`, `phase4_summary.json`.

All runs: `CUDA_VISIBLE_DEVICES=""`,
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs,
network, git or writes outside this member dir.
