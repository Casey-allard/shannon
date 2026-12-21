# lq-p4u-w05 (seat 5) — CLARABEL conditioning, phase-I, and bisection/decision for m=11

**Status: numerical, partial (root wrap-up stopped the m=11/degree-4 solves).**
No SCS was used. No claim is made that m=11 is infeasible or feasible at degree 4;
this seat produced no dual certificate, no infeasibility direction, and no
bisection bracket for m=11 before the wrap-up order.

## Files

| file | purpose |
| :--- | :--- |
| `direct_sdp.py` | Direct CLARABEL Python API SDP layer (no CVXPY canonicalisation). Sparse conic assembly for `ZeroCone`, `NonnegativeCone`, `PSDTriangleConeT`; complex-Hermitian realification; √2-scaled upper-triangle svec verified against CLARABEL 0.11.1; primal/dual residuals, block eigenvalues, dual stationarity, `bᵀz`, normalized Farkas margin. Includes variable/row/block scaling, diagonal block congruence, phase-I, and a tiny selftest. |
| `npa3_data.py` | Read-only reuse of the exact old-campaign degree-3 NPA-2 reduced formulation (`2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py`) converted to direct-CLARABEL data (392 vars, 12 realified PSD blocks, 53 equality rows, 44 inequalities). |
| `clique_data.py` | Read-only reuse of the upper-half degree-4 clique-localizer formulation (`lq-p4u-w06/clique_localizers.py`): old degree-3 system plus valid degree-4 localizers. Modes: `X` (L_{H²}, 20 X vars), `E` (L_{B₀(Q₀)²}, 1463 E vars), `HE`, `HmB` (L_{(H−B₀(Q₀))²}, adds T 3082 vars), `K` (full w06 2×2 master block). Builds sparse svec block data for the direct pipeline. |
| `d4_conditioning.py` | Driver: degree-3 validation stage, degree-4 reduced-instance stage (`maxp`, `phase1`, `fixedp` grid), settings/scaling sweep presets, incremental JSON receipts. |
| `outputs/conditioning.json` | Complete captured record: problem sizes, solver-convention selftests, the degree-3 m=10 positive-control run, reproduction checks, and explicit aborted-run entries for m=11. |

## Normalization / validity (per w06 correction)

`tau(X)=Tr(X)/d`, `tau(1)=1`, `Tr(H)=1`, `tau(H)=1/d ≤ 1`. **`tau(HX)=tau(X)` is
NOT valid** and is not used. Valid consequences imposed on the reduced system:
`p≥0`, `Np≤1`, `S_a=S_b`, `S≤p`, `0≤a_d,b_d≤S`, `b_d=0` on the three closed
vertex-pair orbits. Clique operators: `B_i(Q)=Σ_{u∈Q} A_i^u`, `0≤B_i(Q)≤H`,
`H−B_i(Q)≥0`, `B_i(Q)B_j(Q)=0 (i≠j)`. **`Σ_i B_i(Q)≤H` (R_Q≥0) is false for
non-uniform H and is not imposed anywhere.** The only degree-4 localizers built
are PSD squares: `L_{H²}`, `L_{B_i(Q)²}`, `L_{(H−B_i(Q))²}`, and the master
`K_i(Q)=[[L_{H²},L_{H B_i(Q)}],[L_{B_i(Q)H},L_{B_i(Q)²}]]⪰0`.

## What was actually captured

### Degree-3 m=10 positive control (direct CLARABEL, unscaled, tol 1e-9, max_iter 300)

* status `AlmostSolved`, 16 iterations, 92.15 s wall (3 cores shared by the
  campaign; an old-CVXPY rerun took 77.8 s vs the historical 10.7 s).
* `p = 0.02040816340791271` vs exact `1/49 = 0.0204081632653061…`
  (difference `1.43e-10`).
* primal residuals: max equality `4.29e-13`, max inequality violation
  `6.99e-9`; min block eigenvalue `−1.217e-12` (M2_std); smallest localizing
  block min eig `−6.0e-19` (A1_triv, realified 42).
* dual: `obj_dual = −0.020408171415539248` (`bᵀz = 0.020408171415539248`,
  an upper bound on `p` exceeding it by `8.3e-9`); min dual PSD block eig
  `−1.199e-6`; dual stationarity residual `1.000e-4`.
* **Honest reading:** this is a valid numerical calibration of the direct layer
  (kernel of the KKT system matches the old campaign), but the dual point is
  *not* a certified exact receipt (dual PSD min eig −1.2e-6, stationarity 1e-4,
  status AlmostSolved).

Also verified: dense vs sparse conic A assembly gave the identical point
(wall 129.0 s vs 92.1 s; nnz 142,839 of 6041×392).

### Degree-4 reduced instance (built; solve aborted at wrap-up)

`clique_data.py --mode X --m 11` (old degree-3 SDP + `L_{H²}`) built in 83.6 s (standalone) and 116.3 s (background run, captured log):
**412 variables** (392 old + 20 X), **22 PSD blocks** (old realified sizes
`42,20,12,6,24,12,24,12,48,24,50,49`; X-block real sizes
`21,10,6,3,12,6,12,6,24,12`), coefficient svec nnz **154,666**, 53 equality and
44 inequality rows. A background run (`max_p`, then phase-I) was started and
**cancelled by the root round-1 wrap-up before any solve completed**; no status,
`p`, residual, dual margin or time was captured. The full w06 master `K`
instance at m=11 has **4,957 variables** (392 + 20 X + 1,463 E + 3,082 T) and 10
doubled Hermitian blocks (complex sizes `42,20,12,6,24,12,24,12,48,24`, largest
realified 96); its new T/E coefficient columns are dense in the reduced svec
blocks (expected ~10⁷ nonzeros), so it was not attempted.

### m=11 degree-3

Not completed by this seat before wrap-up. The prior old-campaign CLARABEL
`NumericalError` at m=11 is prior art, **not** an infeasibility certificate.
No m=11 status, objective, dual inclusion or SCS diagnostic is claimed here.

## Conditioning machinery implemented (self-tested)

* **Variable equilibration:** `none`, `column_norm` (`x_i = y_i / sqrt(Σ_k
  ||B_{k,i}||_F² + Σ E_{ji}² + Σ G_{ji}²)`), `column_norm_blocks_only`,
  `column_max`.
* **Block scaling:** scalar block weights `w_k = 1/max|block k coefficients|`
  (Frobenius-style), diagonal congruence `M_k ↦ w_k D_k M_k D_k` (implemented
  for both dense and sparse-svec blocks; preserves PSD exactly), equality and
  inequality row scaling.
* **PSD cone / settings:** direct CLARABEL `tol_gap_abs/rel`, `tol_feas`,
  `max_iter`, `presolve_enable`, `equilibrate_enable/max_iter/min_scaling/
  max_scaling`, `iterative_refinement_enable`, static/dynamic regularization
  flags; presets `default`, `tight_1e-9`, `loose_1e-7`, `no_presolve`,
  `no_equilibrate`, `no_iter_refine`, `equilibrate_30`, `max_iter_500`.
* **Phase-I:** minimize `t≥0` subject to `M_k(x)+t α_k I ⪰ 0` (normalized
  blocks), `Gx≤h+t`, equalities kept hard. If `t*>0`, the CLARABEL dual `z`
  restricted to original rows satisfies `A_origᵀ z ≈ 0`, cone feasibility
  (`Z_k⪰0`, `λ≥0`) and `bᵀz = −t* < 0`; the receipt records `||Aᵀz+q||∞`,
  dual-block min eigenvalues, `min z_ineq`, `bᵀz`, normalized Farkas margin
  `−bᵀz/||z||`.
* **Bisection/decision:** `--stage deg4 --mode X --m 11 --tasks maxp,phase1,fixedp
  --p-grid ...`; fixed-p feasibility grid and max-p. Not run to completion.
* **Selftest (`direct_sdp.py`):** bounded Hermitian SDP → Solved with exact
  x=1.9, dual min eig 1e-11, stationarity 1e-16, `bᵀz=1.9`; infeasible linear
  problem → `PrimalInfeasible` with `bᵀz=−1.0`, Farkas margin 0.1379;
  phase-I on it → Solved with `t=0.5`, `bᵀz=−0.5`. This validates sign and
  sqrt(2) conventions of the direct layer.

## Reproduction

All Python runs used
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
(no package installation, no git, no writes outside this directory).

```bash
cd .../upper/agents/lq-p4u-w05
python3 -B -W error direct_sdp.py                                  # convention selftests
python3 -B -W error d4_conditioning.py --stage deg3 --which m10    # positive control (CPU heavy)
python3 -B -W error d4_conditioning.py --stage deg4 --mode X --m 11 --tasks maxp,phase1
```

`--stage deg3 --which m11` would run the m=11 degree-3 fixed-p/phase-I/settings
sweep; it was not completed before roll-up. No output is SCS-derived.

## Honest gap / next runs

1. Run the built mode-X instance at m=11 (and m=10) with the implemented
   `maxp`/`phase1`/fixed-p grid under lighter load; then mode `E`, `HE`, `HmB`
   and the full w06 `K` (requires ~10⁷-nnz sparse assembly and is heavy).
2. Extract an infeasibility certificate only if phase-I returns `t*>0` with
   small `||A_origᵀz||`, PSD dual blocks, and `bᵀz<0`; otherwise report the
   numerical gap, never an SCS-only claim.
3. The degree-3 m=10 dual point is not a certified receipt (min eig −1.2e-6,
   stationarity 1e-4); exact dual polishing (w04) is needed for any certificate.

**Verdict of this seat:** numerical calibration and conditioning/phase-I
machinery completed, validated on degree-3 m=10 and on tiny analytic SDPs;
degree-4 reduced instance built and measured; **m=11 undecided** — no
certificate, no falsifier, no bracket.
