# A41-1 unconditional closure on $C_7^{\boxtimes 4}$

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2026-12-19 |
| Question | Close Stage 41 Audit A's A41-1 precision gap unconditionally on $C_7^{\boxtimes 4}$ (pos and sgn), promoting A41-4 to a 100% unconditional floor with zero $\theta$-loss |
| Builds on | `research/08_open_exploration/2026-12-19_a41-1-c7pow4-ternary-z256-projector/` (commit `015ea0e1`), Stage 41 Move 1 |
| Assumption it breaks | Replaces the unpersisted, float-block-only primal witness by a saved repaired $y$ and a zero-shared-code, bit-exact ternary-$U$ projection with an explicit Weyl/Cholesky margin |

## Result

**A41-1 is closed for both signs, with no $\theta$-loss.** The fresh run's repaired
primal vectors $y_{\rm pos},y_{\rm sgn}$ are saved in `a41_1_moment_vectors.npz`
(compressed, 38.3 MB; `theta_anchor_mix = 0` for both signs). The independent
standalone verifier passes **183/183 subblocks for each sign**, including the
augmented apex block. Exact integer projection gives generalized eigenvalues
of $U^T X U$ against $U^T U$ (with the Stage-41 per-block $\sqrt{\deg}$ factor).
All required margins are much larger than the A41-1 uniform perturbation
bound $\delta_{\max}=\delta_{\rm FFT}+\delta_{\rm quant}$.

| quantity | `C7_4_pos` | `C7_4_sgn` |
| :--- | ---: | ---: |
| repaired/strict certified objective (`lb_strict_pd_cert`) | 114.63027707743028 | 114.9550852129364 |
| exact rational (float64 value) | `8066388642676433/70368744177664` | `8089244983270687/70368744177664` |
| fourth root = unconditional $L_\infty$ floor | **3.272086948263063777…** | **3.274402377152655412…** |
| minimum generalized eigenvalue over 183 blocks | 1.033967243382021e−11 | 1.3225905942325847e−11 |
| $\delta_{\rm FFT}$ (A41-1 audit) | 7.89e−13 | 9.79e−13 |
| $\delta_{\rm quant}(2^{52})$ | 3.48e−14 | 3.48e−14 |
| $\delta_{\max}$ used per block | **8.238e−13** | **1.0138e−12** |
| minimum Weyl margin $\lambda_{\min}-\delta_{\max}$ | **9.51587243382021e−12** | **1.2212105942325848e−11** |
| $\lambda_{\min}/\delta_{\max}$ | 12.55× | 13.05× |
| shifted Cholesky (all blocks) | 183/183 pass | 183/183 pass |
| tightest block | `B3[0]([3]|1)x1x1x[1]`, k=(0,0,0,3), d=73 | same block |

The tightest blocks are the same for pos and sgn. The augmented apex block
$H=\bigl(\begin{smallmatrix}1&b^T\\ b&C\end{smallmatrix}\bigr)$ (31-dim state part + border)
has minimum eigenvalues **3.6404144807136404e−11** (pos) and
**2.382489962936521e−11** (sgn), so its margins are 3.5580e−11 / 2.2811e−11.
Both signs pass every check; the standalone result JSON records every block's
$k$-tuple, name, dim, $\lambda_{\min}$, $\delta$, Weyl margin, and shifted
Cholesky flag.

### Exact unconditional lower bounds

\[
\mathrm{Las}_2^{+}(C_7^{\boxtimes 4}) \ge 114.63027707743028,
\qquad
L_\infty^{+}(C_7) \ge 114.63027707743028^{1/4}
= 3.272086948263063777\ldots
\]
\[
\mathrm{Las}_2^{\mathrm{signed}}(C_7^{\boxtimes 4}) \ge 114.9550852129364,
\qquad
L_\infty^{\mathrm{signed}}(C_7) \ge 114.9550852129364^{1/4}
= 3.274402377152655412\ldots
\]

Thus the qualitative A41-4 consequence is now unconditional:
$L_\infty^+(C_7)>3.258840754748926697751510405924$ (the d=700 checkpoint)
and likewise for the signed floor. For readability, a five-decimal display of
the fresh positive bound is 3.27209 and of the signed bound is 3.27440; the
exact high-precision roots above are the values we claim.

**Rerun honesty note.** The fresh deterministic rerun is slightly different
from the old unpersisted Stage-41 float witness: the positive objective is
114.63027707743028 versus the old 114.63044418732723 (a 1.6671e−4 decrease,
root 1.19e−6 lower), while signed is 114.9550852129364 versus old
114.95502404377461 (+6.12e−5). The old values were not reproducible because
the primal vectors were not saved; the unconditional numbers above are the
fresh values. Both still dominate the prior C23 checkpoint.

## Method and evidence

1. **Baseline gate (wick, CPU-only).** Fresh checkout of `015ea0e1`; ran
   `c7_pow4_ternary_z256_projector.py --verify-stage41`:
   **183 subblocks, 161 pure ternary + 22 two-plane, 35/35 k-orbits matched,
   `max_bit_err=0`, `all_z256_safe=true`**, elapsed 373.13 s. Receipt:
   `baseline_gate_results.json`.
2. **Persist the primal witness.** Copied the Stage-41
   `m1_wp1_3_c7_pow4_solve.py` into this campaign (the original read-only
   Stage-41 script was untouched); only output paths and extra saved fields
   were changed. Ran both `C7_4_pos_full183` and `C7_4_sgn_full183` on wick with
   `CUDA_VISIBLE_DEVICES=""`. Total elapsed **13,879.8 s** (pos ADMM 1200 it,
   6069.2 s; sgn ADMM 800 it, 6272.7 s). `theta_anchor_mix=0` for both;
   `lb_strict_pd_cert` equals the repaired objective. Saved
   `a41_1_solver_results.json` and `a41_1_moment_vectors.npz` (compressed;
   `y_pos`, `y_sgn` = repaired = strict-PD-certified vectors; raw vectors and
   certificate scalars also included).
3. **Standalone verifier, zero shared code.**
   `checks/verify_a41_1_unconditional.py` does not import either producer
   module. It loads only serialized structural data (`verifier_metadata.npz`,
   21 MB; the orbit/FFT maps) and the exact projector table
   (`projector_basis.pkl.gz`, 196 KB). It independently:
   - rebuilds $M_{\rm full}(k)$ from $y$ via a 4D FFT over all 35 $k$-orbits
     (4881 orbit rows × 7⁴; u,v maps loaded as arrays);
   - forms $X=\mathrm{round}(2^{52}M_{\rm full})$ (integer, no matrix-matrix
     rounding);
   - for each of the 183 ternary tables builds $U$, and computes the **exact
     integer** $A=U^T X U$ and $G=U^T U$ (int64; observed maxima |X| 4.78e15
     and 4.81e15, safely inside int64);
   - checks all generalized eigenvalues of $(A/2^{52},G)$ scaled by
     $\sqrt{\deg}$ and an explicit shifted Cholesky of
     $A/2^{52}-(\delta_{\max}/\sqrt{\deg})G$;
   - handles the apex block explicitly by orthonormalizing the ternary $U$
     basis and forming the 32×32 augmented border matrix
     $[[1,b^T],[b,C]]$, then checking its eigenvalue and shifted Cholesky.
   The script runs with `python3 -B -W error`; result:
   **`ALL_POSITIVE True`, 183/183 pass for both signs**, receipt
   `checks/a41_1_unconditional_verification.json`.
4. **Why this is unconditional for the A41-1 gap.** The ternary $U$ has
   integer entries, so the basis-rounding and matrix-multiply overheads are
   zero; quantizing at $2^{52}$ leaves only entrywise quantization plus the
   audited 4D-FFT rounding. The A41-1 audit's uniform per-block bound
   $\delta_{\rm FFT}+\delta_{\rm quant}$ is 8.238e−13 (pos) and 1.0138e−12
   (sgn). Every block's generalized $\lambda_{\min}$ exceeds this by the
   margins in the table; the shifted Cholesky factors are positive for every
   block. The fresh traces are well below the audit's trace ceilings
   ($\mathrm{Tr}(M_{\rm full}(0))=2.0419245988$ pos, 2.0822190802 sgn).
   Therefore exact $U^T M_{\rm full}U\succ0$ for all 183 blocks, and by
   Sylvester's law of inertia the strict-PD primal certificates are valid.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| $C_7^{\boxtimes4}$ pos primal strict PD for the saved repaired $y$; $\mathrm{Las}_2^+\ge114.63027707743028$ | computer-assisted (exact integer projection + audited float bound) | `checks/a41_1_unconditional_verification.json`; `a41_1_solver_results.json` | zero-shared-code verifier: 183/183 blocks + apex, min Weyl margin 9.516e−12 | not applicable to $\Theta$ UBs; finite Las2 primal |
| signed primal strict PD for the saved repaired $y$; $\mathrm{Las}_2^{\rm sgn}\ge114.9550852129364$ | computer-assisted (same) | same | same verifier: 183/183, min margin 1.221e−11 | same |
| $L_\infty^+(C_7)\ge3.272086948263063777…$, $L_\infty^{\rm sgn}(C_7)\ge3.274402377152655412…$ | proved from the above + Stage-41 supermultiplicativity | fourth roots recorded above; `checks/a41_1_unconditional_verification.json` | independent fourth-root computation | both are $>3.25884$ C23 floor; do not assert any $\Theta$ upper bound below $\vartheta$ |

`A41-1` has no remaining precision caveat for $C_7^{\boxtimes4}$. The protected
Stage-41 files were not modified.

## Files

- `a41_1_run_solver.py` — campaign-local copy/wrapper of the Stage-41 primal solver
- `a41_1_solver_results.json` — solver outputs (old/new roots, timings, certificates)
- `a41_1_solver.log` — full solver stdout with iteration/dual/repair trace
- `a41_1_moment_vectors.npz` — compressed repaired $y_{\rm pos},y_{\rm sgn}$ plus raw/auxiliary data
- `baseline_gate_results.json` — Stage-41 ternary projector gate receipt
- `checks/verify_a41_1_unconditional.py` — standalone independent verifier
- `checks/a41_1_unconditional_verification.json` — all-block verifier receipt
- `projector_basis.pkl.gz`, `verifier_metadata.npz`, `export_projector_basis.py`, `dump_verifier_metadata.py` — serialized basis/structural data and their dumpers
