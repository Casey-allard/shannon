# qd-p2-w09 — small-m calibration of the V_Q Gram-localizer reduction

**Agent:** `qd-p2-w09` (Pod 2, Round 2 task-42)
**Assignment:** small-m calibration of the V_Q reduction for m=2,3,4,10:
independently rebuild orbit bases / block decomposition, verify block dims,
copy counts and total dimension `2(1+49m)`, verify reduced union spectrum
equals the full `2(1+49m)` K_V spectrum at random symmetric moment vectors
and at feasible moment points, and verify m-dependent multiplicity / factor
coefficients.

## Headline

- **Reduction geometry and spectrum: PASS at m=2,3,4,10.**
  - D4 vertex multiplicities verified: `(A1,A2,B1,B2,E)=(10,3,6,6,12)`.
  - For every m the complex-block copies satisfy
    `Σ copies·(2b) = 2(1+49m)` exactly:
    m=2: 198; m=3: 296; m=4: 394; m=10: 982.
  - m-dependent triv/std counts verified: m=2 has 5 triv blocks and 0 std;
    m=3,4,10 have 5 triv + 5 std. Std copies are `(m−2)·dimρ`
    (m=3:1; m=4:2; m=10:8 for 1D irreps; E std: 2,4,16 respectively).
  - For random symmetric moment vectors x (3 trials per m), the union of the
    reduced block spectra (copies-weighted) equals the full complex
    `2D × 2D` K_V spectrum with **max abs eigenvalue error 5.00e-11**
    (m=2: 7.3e-12, m=3: 3.9e-12, m=4: 1.27e-11, m=10: 5.00e-11).
  - Direct `Q_full^† K_V Q_full` compression equals the formulas-evaluated
    reduced blocks with **max element error 1.14e-11**.
  - Thus the m=11 dimension/copy/factor reduction pattern is systematically
    consistent with m=2,3,4,10; **no mismatch was found in the reduction
    identity or multiplicities**.
- **Feasible moment point: NOT CERTIFIED — flagged.**
  A deterministic classical zero-error protocol (H=1 scalar, one support
  vertex per message; m=2,3,4 and a 10-vertex independent set in C7⊠²) was
  used to construct an orbit-averaged candidate x. The reduced-vs-full
  spectrum identity still holds at that x to `≤1.06e-14`, and degree-2 M2
  blocks are PSD (`min eig ~±7e-18`), **but the full K_V built from this x
  has negative minimum eigenvalue** (m=2: −0.2172, m=3: −0.4433,
  m=4: −0.5154, m=10: −1.3567), as do the old localizer blocks. Therefore
  this constructed x is **not** a certified feasible protocol moment point
  (the orbit-average mapping of old degree-3/T3 or T/E moments in my
  prototype is not yet validated; flag for lead/Pod1 follow-up). It must not
  be used as feasibility evidence or as an m=11 exclusion.
- **No m=11 claim / no certificate.** This is a calibration-only deliverable.
  `alpha*(C7⊠²) ∈ {10,11}` unchanged.

## What was built (`scripts/`)

- `vq_helpers.py`: generalized orbit enumeration `build_orbits_general(m)`
  (handles m=2 missing category 4: nte=1300 vs 1625 for m≥3; m=3,4,10
  nte=1625); generalized old functional builder (skips the m=3-only
  message-index-2 sanity check at m=2); `build_feasible_x` prototype.
- `vq_eval.py`:
  - `full_KV_direct(m,layout,orb,funcs,x)`: independently assembles the full
    `2D × 2D` K_V(x) from moment definitions:
    `HH=L_{H²}` (old392+X20),
    `HA=L_{H V_Q}` with
    `τ(HV_Q)=m cHA`, `τ(HV_Q A_t)=cHA1_rel[0,v]+(m−1)cHA1_rel[1,v]`,
    `T_V[s,t]=Σ_i τ(A_s H B_{0}(Q0) A_t)` via
    `val0+(m−1)val3` (same message) or `val1+val2+(m−2)val4` (different);
    `AA=L_{V_Q²}` analogously with E values.
  - `reduced_KV_at_x(...)`: Pod1-style H0=S_{m−1}×D4 basis reduction formulas
    evaluated at x, with `R[0..4]` message-category projectors and explicit
    `(m−1)`, `(m−2)` factors.
  - `direct_compression(...)`: `Q_full† K_V(x) Q_full` with
    `Q_full=diag(Q,Q)`, independent check of all block coefficients.
- `calibrate_vq.py`: runs the full calibration and writes
  `outputs/calibration_vq_m2_m3_m4_m10.json`.
- `feasible_x` construction verifies:
  code vertices pairwise non-confusable; B0 indicator; T/E orbit-average
  reproduction error 0.0; zero-orbit triple count 0 for all m.

## Verified numbers (`outputs/calibration_vq_m2_m3_m4_m10.json`)

| m | D=1+49m | npar | nte | blocks triv/std | Σcopies·2b | max rng spec err | max compression err | constructed-x K_V min eig |
|---:|---:|---:|---:|:---:|---:|---:|---:|---:|
| 2 | 99 | 4037 | 1300 | 5 / 0 | 198 = 2D | 7.28e-12 | 3.41e-13 | −0.21721 (not PSD) |
| 3 | 148 | 4957 | 1625 | 5 / 5 | 296 = 2D | 3.87e-12 | 4.55e-13 | −0.44327 (not PSD) |
| 4 | 197 | 4957 | 1625 | 5 / 5 | 394 = 2D | 1.27e-11 | 1.36e-12 | −0.51543 (not PSD) |
| 10 | 491 | 4957 | 1625 | 5 / 5 | 982 = 2D | 5.00e-11 | 1.14e-11 | −1.35670 (not PSD) |

Block sizes `b` (complex block `2b`): A1_triv 21(42), A1_std 10(20),
A2_triv 6(12), A2_std 3(6), B1_triv 12(24), B1_std 6(12), B2_triv 12(24),
B2_std 6(12), E_triv 24(48), E_std 12(24). Realified `nreal=4b` matches
Pod1's `VQ_blocks_meta.json` table at m=11. Copies:
triv: A1/A2/B1/B2 =1, E=2 for every m; std: 1D irreps `m−2`, E `2(m−2)`.

## Honesty / caveats

- Random-x tests use arbitrary real x in the symmetric moment parameter
  space (not required to be PSD protocol moments); they establish the linear
  identity of the reduction matrices/spectra.
- Feasible-point test is partial: the constructed deterministic-protocol x
  fails localizer PSD, so it is NOT a verified feasible moment point. No
  feasible-point spectrum pass is claimed beyond the algebraic identity
  (which holds at that x).
- No files outside this agent directory were modified; no protected paths
  touched; no subagents, git, installs, or binaries. All commands used
  `CUDA_VISIBLE_DEVICES=""` and `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
