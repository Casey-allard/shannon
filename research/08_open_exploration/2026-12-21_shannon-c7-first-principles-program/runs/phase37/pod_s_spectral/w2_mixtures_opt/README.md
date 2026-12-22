# Phase 37 / Pod S / c7-s-w2 — same-K coset-simplex mixture optimization

**Write scope:** this directory only (`runs/phase37/pod_s_spectral/w2_mixtures_opt/`).
No git/installs/pycache/other-pod writes.

## Result

Within the **same-K coset simplex** q∈Δ(F7³) (343 cosets of H=K⊥;
p(y)=q_{coset(y)}/|H|, a feasible P9 point), **no interior mixture improved the
uniform-crystal vertex** for either C0=n9bestR2 or C1=n9bestRphi. All nonvertex
mixtures tested have R2/Rphi >= vertex (best nonvertex values differ only by
weights driven to ~1e-9 near the vertex). **No R2≤0, no Rphi≤0, no drop below
n9 R2 .006290758767.** This independently confirms w4's 5,730-point coset search.

Best values remain the vertices:
- **C0:** R2=**.006290758767102167**, Rphi=.5164315747914952,
  R_J=-.02082257009973354, R_full=.003175784868793885,
  Ea=2.8012439555457234, C_full=.1915275531742884, Z=2.41597735261586
  (expected H·θ^-9=2.415977352615863).
- **C1:** R2=.2614514876514804, **Rphi=.42968279113892316**,
  R_J=.2026295731376686, R_full=-.047144442520557606,
  Ea=2.9012878582537067, C_full=.18988901942754208.

## Evaluator (exact sparse row DP)

K fixed 3×9 hitting basis; H=K⊥ size7^6=117649; quotient Q=F7^9/H≅F7³ via
syndrome Kx (343 cosets). Any q gives p(y)=q_{Kx}/H∈P9 (Fourier support⊂K⊂A9,
Wp=θ^-9 1). Row conditional for X in coset a:
`P(d) ∝ q_{a+Kd} u1^{a(d)}`, d∈D9={0,±1}^9; if q is supported on k cosets only
offset cosets a+s (s in support) contribute (~k·57 offsets), so row DP is fast.
We compute EC_i, E[−ln C_i], E[phi(C_i)], Eadj, C_full=Σ(w/Z)²; average over a
with weight q_a; target=Eadj·ln(1/u); R2,Rphi,R_J,Rfull exact.
Validated q=δ0: C0 baseline .006290758767102167/.5164315747914952 and C1
.2614514876514804/.42968279113892316; raw Z matches Hm to 1e-15 (P9 residual
machine level).

## Search coverage (2,825 unique q evaluations)

For each C0,C1: all342 pair midpoints (1−t)δ0+tδ_s at t=.5; pair t-grids
t=.05..95 (19 values) for 12 random differences; 600 random sparse Dirichlet
q with support3,4,5,6,8 (120 each); weight coordinate descent from best
nonvertex supports (transfer weights / search).  C0 1,422 evals, C1 1,403 evals.

- All pair midpoints are far worse (C0 best midpoint R2=.6056 at s=89; C1
  .8625 at s=57; Rphi best midpoints 1.0765/1.1452).
- Random sparse mixtures also worse; best C0 nonvertex R2=.1187 at {0:.95,307:.05};
  best C1 nonvertex R2=.3633 initially.
- Coordinate descent drives weights to the vertex boundary from above:
  C0 best nonvertex R2=.006290760512 at q≈{0:.9999999992,307:7.7e-10};
  C1 best nonvertex R2=.2640102664 and Rphi=.4375990054 (vs vertex
  .2614514877/.4296827911).  **q=δ0 is a strict local/observed global minimum
  along tested directions**; no interior lower found.

## Coverage gap / caveats
- **Mixtures of crystals with DIFFERENT K** (C0..C4 cross-K, support union ~M·117649)
  were **not** evaluated here; exact general mixture evaluator was being done by
  w1; w4 also flags this as coverage gap.  Thus no claim about cross-K mixtures.
- Coset-simplex covers all translates within same K; dense 343-dim q not
  exhaustively optimized (pair directions, sparse random, weight descent only).
- All numeric double; no exact rational certificate; no finite-only Theta(C7)
  claim; no all-n proof.

## Files
- `scripts/01_coset_mixture.py` (evaluator + vertex validation)
- `scripts/02_search_cosets.py` (search)
- `outputs/02_cosets_search.json` (best q/witnesses), `03_summary.json`,
  `cosets_search.log`
