# Phase 81 Pod E w1 submission — no strict R_phi improvement; D27 exact + order decomposition

- **Member:** `c7-pod-e/p81-w1` (parent `c7-pod-e`, tree `tree-6be26c8968d658d3`)
- **Status:** NO_STRICT_IMPROVEMENT — exact record remains identity block order of `K27`.

## Baseline exact (30/30 validation PASS)
- `K27` canonical RREF, rank **9**, pivots `[0,1,2,3,4,7,11,21,22]`; full brute hitting bad **0 / 40,353,606** (plus K21 0/823,542, K6 0/48).
- `D27 = D21 × D6` exactly, size **84,931** unique rows, all in ker K27; SHA-256 `a9bcdea1268f0c2d62efc198474ee05ae217d750d78597a0fb741baf4e517f29`.
- Decimal80 `R_phi = 1.24374521450947723254340422972370701946694620926202771671489840924906060680251688`
- Decimal80 `R2 = 0.77553379714625456578090179933624891469935015911130149631586361782870429016069777`; `R_J = 0.56205988674194342122072595913425458964390886681006464110570784460061874510555638`; `R_full = -0.42000420806012129664337700111390727669827006552288830123049916207327385002811984`
- Float C++ `R_phi = 1.243745214513619`, `R2 = 0.7755337971438943` (summation noise vs Decimal).

## Structural theorem
n27 = n21 block diag n6 => D27 = D21 x D6; for any 27-coordinate order, R_phi27 = R_phi21(rel21) + R_phi6(rel6), and likewise R2, R_J, R_full add; Rfull is order-invariant. n6 exhaustive over all 720 orders: identity exact minimum 0.29684740434135802405932432586705963257454652248375 (96 ties). Interleavings are neutral.

## Search counts
- exhaustive exhaustive_n21: 22995 evals, below 0, tie 1930, worse 21065
- exhaustive exhaustive_n27c_all: 63180 evals, below 0, tie 4137, worse 59043
- exhaustive exhaustive_n27d_basic: 10530 evals, below 0, tie 1700, worse 8830
- beam21 (seed 811006): 74029 evals, best 0.9468978101682843, delta 0.0, strict imps 0
- evo21 (seed 811005): 11240 evals, best 0.9468978101682399, delta -4.440892098500626e-14, strict imps 0
- ils21 (seed 811003): 11265 evals, best 0.9468978101682399, delta -4.440892098500626e-14, strict imps 0
- lahc21 (seed 811004): 12032 evals, best 0.9468978101682399, delta -4.440892098500626e-14, strict imps 0
- sa21 (seed 811001): 11559 evals, best 0.9468978101682843, delta 0.0, strict imps 0
- sa21low (seed 811002): 11713 evals, best 0.9468978101682399, delta -4.440892098500626e-14, strict imps 0
- sa27c (seed 811007): 21746 evals, best 1.243745214509598, delta -4.463096558993129e-14, strict imps 0
- sa27d (seed 811008): 647 evals, best 1.2437452145136154, delta -3.552713678800501e-15, strict imps 0
- Total order evaluations: **250,936** (states 154,231 + exhaustive 96,705); **0 strict improvements**.

## Exact audits
- w5 independent audit: 16 unique n21 projections from w1 top-20 → 0 lower, 16 ties, 0 higher.
- w1 own Decimal audit: 26 near-band state n21 projections → all ties at tolerance 1e-100 (raw deltas ≤2e-124 rounding floor; prec130 recheck −3e-154/+1e-154).

## Caveats
Finite exhaustive single-move families + 60 s stochastic SA/ILS/LAHC/evolution/beam search; no global proof; corridor unchanged; no unconditional Theta; EOH out of scope.
