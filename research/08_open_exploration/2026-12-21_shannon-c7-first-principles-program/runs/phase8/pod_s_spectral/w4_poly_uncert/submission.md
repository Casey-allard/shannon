# Submission — c7-pod-s/c7-s-w4, Phase 8 (task-89)

**Scope:** `runs/phase8/pod_s_spectral/w4_poly_uncert/` only. Prior dirs read-only.

## Result

No proof and no counterexample for `H(p)≥(2/3)n log7` on `P_n=ker R_n∩Δ` at u1. Clean sufficient target: **collision/Rényi-2 bound `||p||²≤7^{-2n/3}`** (⇔ `H_2≥(2/3)nlog7`); since `H≥H_2`, it implies the entropy floor, then on the u1 face `Δ≥.0980115451`, `R≥.0817265571>1/16`. Equality at n=3 `p_H`: `||p||²=1/49=7^{-2}`, `H=H_2=2log7`.

## Computational probes

LP vertex sampling + concave Frank-Wolfe on `P_n`:

| n | sampled min H | floor (2/3)nlog7 | sampled max ‖p‖² | bound 7^{-2n/3} |
|---|---:|---:|---:|---:|
| 1 (known) | 1.5276378 | 1.2972734 | .2308510 | .2732759 |
| 2 | 2.8465343 | 2.5945469 | .0631732 | .0746797 |
| 3 | 3.8918203 (p_H) | 3.8918203 | .0204082 (1/49) | .0204082 |

Random n=3 vertices have H≈4.43–4.56; structured p_H is minimum found. Frank-Wolfe from uniform/random reaches H>4.5; from p_H stays at 2log7. No violation.

## Obstructions to simple proof routes

- Max atom LP over `P_n` equals **θ^{-n}** for n=1,2,3 (`.3014166,.0908520,.0273843`), strictly above collision target `7^{-2n/3}`; max-atom entropy bound only n logθ=1.199n (<1.2973n).
- Even positive-definite autocorrelation relaxation (r≥0, sum1, Fourier supported in Z={0}∪{words with a ±3}, \hat r≥0) also maxes at `r0=θ^{-n}` (LP values identical), so linear Fourier positivity alone misses the target; must use autocorrelation factorizability `r=p*p̃` or entropy.
- Linear-code polynomial method (Phase7): K≤F7^n all nonzero words hitting {3,4} has dimK≤n/3; direct sums attain equality. Nonlinear extreme points exist (n=2 p2 support21); extreme points support≤5^n; linear method not exhaustive.
- Every subset marginal lies in P_|S| and products of P1 lie in Pn with additive entropy, but entropy subadditivity does not give lower sum floor.
- Entropic uncertainty `H(p)+H(π)≥nlog7` compatible with equality at p_H but H(π) can exceed (1/3)nlog7 (n=1 p1 Fourier support size3 Hπ=log3≈1.099>.649), so insufficient alone.
- Support uncertainty `H≥nlog7−log|Z|` is nearly 0 since |Z|=7^n−5^n+1.

## s>u1 caveat

All results are at u1; s>u1 global minimizers are not in ker R_n∩Δ and need separate entropy-gap work. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`;
scripts: `01_face_vertex_search.py`, `02_collision_relaxations.py`;
outputs: `01_face_vertex_search.json`, `02_collision_relaxations.json`.

## Missing lemma

Prove (or refute) `||p||_2²≤7^{-2n/3}` for all p∈P_n (equivalently H2 floor). Linear positivity/autocorrelation relaxations are too weak; need quadratic factorization/nonlinear structure or a new polynomial/entropy argument. No proof/counterexample obtained; n≤3 evidence satisfies bound, equality at n=3 p_H.
