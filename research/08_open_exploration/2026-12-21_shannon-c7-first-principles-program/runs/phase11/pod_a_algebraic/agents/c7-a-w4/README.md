# c7-a-w4 — Phase 11: exact n=2 KKT data, certified lower bounds and structure for `m_2(s)`

**Agent:** `c7-a-w4` (Pod A), task-102. **Date:** 2026-12-21 (Phase 11).
**Scope:** global optimization / B&B for `m_2(s)=min_{p∈Δ49} p^T(W_s⊗W_s)p`,
`s∈[u1,3/5]`, especially `s=.56`.
**Write scope:** this directory only.
**Outcome: no better local/global minimizer than the Phase-10 candidates was
found; no new rigorous global certificate within 1e-6 was completed. The exact
rational KKT local certificate at s=.56 is recorded, and the known global
lower bounds (K1 and DNN) with their gaps are documented; the gap at s=.56 is
8.2635e-5 (K1), well above 1e-6.**

---

## 1. Exact rational KKT candidates (n=2)

`scripts/phase11_summary.py` → `outputs/phase11_summary.json` reads the
Phase-9/Phase-8 exact rational KKT data (`n2_minimizers.json`). At rational s
the KKT system `W_SS p = m 1`, `Σp=1` was solved exactly over Q in Phase 9 on
the reported support; all weights are positive, the on-support residual is
exactly zero, and off-support slacks are positive (exact rational check in the
prior artifact). Summary:
| s | support | exact m | float m | min weight | min off-support slack | λ_min(W tangent) | λ_min(K_T) |
|---|---:|---|---:|---:|---:|---:|---:|
| **14/25=.56** | 21 | **13190812676266797 / 144694809804295625** | 0.0911629981345412 | 0.003323559 | 3.79839e-4 | 0.124271 >0 | 0.010006 >0 |
| 29/50=.58 | 20 | 60526034141811 / 655999347571844 | 0.0922653877108960 | 0.004656124 | 3.27419e-3 | 0.109744 >0 | 0.005889 >0 |
| 3/5=.60 | 20 | 143104 / 1534511 | 0.0932570701676300 | 0.002276784 | 6.69373e-3 | 0.096265 >0 | 0.002496 >0 |

The exact KKT residual, positivity and positive tangent curvature certify these
are **strict local minimizers** (KKT + SOSC) of the nonconvex quadratic on the
simplex. They match the Phase-10 candidates; no better local/global minimizer
was found in Phase 10/11 searches.

## 2. Certified global lower bounds and gaps

| s | DNN lower `θ^{-2}` | K1 copositive lower | candidate exact | K1 gap | DNN gap |
|---|---:|---:|---:|---:|---:|
| .56 | 0.090851972282 | **0.091080363083** | 0.091162998135 | **8.2635e-5** | 3.11026e-4 |
| .58 | 0.090851972282 | 0.091954596054 | 0.092265387711 | 3.10792e-4 | 1.41342e-3 |
| .60 | 0.090851972282 | **0.092765172912** (exact rational cert `.092765173`) | 0.093257070168 | 4.91897e-4 | 2.40510e-3 |

- The K1 lower bounds are the symmetry-reduced Parrilo **K1 copositive SDP**
  bounds from Phase 2 (`c7-e-w2/outputs/01_k1_n2.json`), independently verified
  at s=.60 by exact rational Handelman expansion in Phase 6/7
  (`m_K1=92765173/1000000000=.092765173`); at s=.56/.58 they are numeric SDP
  values (status optimal_inaccurate, residual ~1e-10), not exact certificates.
- **At s=.56 the K1 gap is 8.26e-5**, so no global certificate within `1e-6`
  was obtained. DNN gap at .56 is .000311 (smallest among the three), matching
  the Phase-9 statement "gap smallest at .56".
- A K1 rational certificate at s=.56 and/or a level-K2 copositive certificate
  or interval B&B closing 8.26e-5 is the remaining certification gap.

## 3. Structure of the n=2 minimizers

- **Rank:** the 7×7 matrix `P=p.reshape(7,7)` has rank **6** at s=.56,.58,.60
  (one zero singular value; singular values at .56 all positive except last
  ~0).
- **Weights:** at s=.56 the 21 support weights take **6 distinct values with
  multiplicities 1,4,4,4,4,4**; at .58/.60 the 20 support weights take **5
  distinct values each with multiplicity 4**. This strongly indicates a
  4-fold stabilizer (orbit size 98 under the order-392 group D7 wr S2).
- **Transpose symmetry:** `f(P^T)=f(P)` identically (trace cyclicity), and the
  measured energy difference is 0; however the minimizer is not symmetric
  (`max|P−P^T|=.0851` at .56), so it breaks transpose symmetry (the transpose
  is a distinct minimizer in the same orbit).
- **Translation averaging is not WLOG:** averaging `P` over the Z7²
  translation group gives the uniform matrix with energy
  `0.09172244898` at s=.56, which is larger than the minimizer
  `0.09116299813` (by 5.59e-4). So a global proof cannot restrict to
  translation-invariant (block-circulant/Fourier-diagonal) measures; the
  minimizer genuinely breaks translation symmetry. (Already at s=.58/.60 the
  translation average is uniform with energy `(1+2s)^2/49`.)
- The objective `Tr(P^T W P W)` is diagonal in the Z7² Fourier basis with
  eigenvalues `λ_a λ_b` (`λ_k=1+2s cos(2πk/7)`); for s>.u1 `λ_3=λ_4<0`
  (2 negative modes), so `M=W⊗W` has 20 negative eigenvalues. This explains
  why DNN/PSD bounds are not tight; the K1 copositive SDP exploits the
  nonnegative orthant and closes ~73% of the DNN→candidate gap at .56 but not
  all.

## 4. B&B / global-optimization attempts (status)

- **Coordinatewise monotonicity bound:** all entries of `W_s` are nonnegative,
  so `f(p)=p^TMp` is coordinatewise nondecreasing on `R_+^{49}`. On any box
  `p∈[l,u]` one has `f(p)≥f(l)+2(Ml)·(p−l)`. This gives valid lower bounds
  for a Dirichlet/box branch-and-bound, but in 49 dimensions the relaxation is
  weak (l sum `≪1` on coarse boxes) and no adaptive B&B within the close-out
  window certified a bound comparable to K1; reported as a valid bound
  mechanism, no new numeric certificate produced.
- **Support/KKT enumeration:** exact KKT systems solve locally (above), but no
  exhaustive support exclusion was completed; a global proof by enumerating
  all supports is combinatorial (2^49; symmetry group order 392; orbit size 98).
- **K1 SDP** remains the strongest global lower bound known (see table);
  closing the remaining `8.26e-5` at s=.56 would require K2/higher copositive
  level, an exact rational K1 certificate at .56 plus a stronger level, or a
  rigorous interval B&B.
- No better local/global minimizer than the Phase-10 candidates was found.

## 5. Artifacts / reproduce
Run under this directory with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

| script | output | purpose |
|---|---|---|
| `scripts/phase11_summary.py` | `outputs/phase11_summary.json` | exact rational KKT m/support/weights, K1 & DNN gaps, rank/transpose/translation structure |
| `scripts/inspect_n2.py` | — | Fourier support and features of n=2 minimizers |
| `scripts/inspect_structure.py` | — | support matrix, rank, weight multiplicities |
| `scripts/check_avg.py` | — | translation/swap/full-group average energies |
| `scripts/validate_deliverables.py` | — | submission/artifact validation |

**Exact vs numerical:** exact rational KKT m and weights from Phase 9 are exact
(verified on rational s); K1 lower bounds are exact rational only at s=.60
(.092765173); K1 at .56/.58 and DNN at all s are numeric SDP values. All other
reported structure values are float64.
