# `p6_w16` — Deterministic Duplicate/Kill Detector: Buckets 25–28

**Pod:** `pod6_redteam` | **Subteam:** `duplicate_kill_detectors` | **Candidate?** `false` (red-team infrastructure)

## Overview

[`script.py`](script.py) implements a deterministic, non-executing duplicate/kill detector and certificate verifier for **Buckets 25–28** of [`MASTER_OBSTRUCTION_MAP_2026-12-20.md`](../../../../../../01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md). It inspects candidate manifests, submissions, outputs, READMEs, and Python source files purely via JSON parsing, regex/numeric fingerprinting, and `ast.parse` (it never executes or imports candidate code).

Primary proposal fields (`claim`, `definitions`, `metric_name`, `readme`, `script_source`, `values`) are separated from novelty-attestation fields (`why_not_any_closed_bucket`, `falsifier`) so citing a closed bucket solely to rule it out produces `CLEAN` rather than a false kill. Conversely, unconditional numeric kill fingerprints (e.g., exact Bucket 25 RLT-2 curve, Bucket 26 `7/λ_max(G^{∘2}) ≈ 4.3318`, or Bucket 28a `minrk(C7²) ≤ 12`) defeat rhetorical escape language and return `DUPLICATE_KILL`.

## Usage

```bash
# Run full mathematical certificates + 19 deterministic controls (~2.05 s)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --json-out output.json

# Scan an arbitrary candidate directory or JSON file (zero execution)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --scan <candidate_dir_or_json>
```

## Exact & Numerical Kill Certificates Verified ([`output.json`](output.json))

| Bucket | Verification Type | Verified Result |
|---|---|---|
| **25** (Deg-2 RLT-2 + Shor/PSD + Edge-Zero) | Numerical (`scipy`/`HiGHS` LP) + exact `Q(s)` algebraic reference | `s³ + s² - 2s - 1 = 0` residual `8.88e-16`; `U = 157 - 38s - 70s² = 0.767705812620250 < 76783414913/100000000000`. LP `base`: `0.603875, 0.767706, 0.978161, 1.000000` (`d=1..4`); `+C×C`: `0.506041, 0.671096, 0.939356, 1.000000`; `+edge0`: `INFEASIBLE` for `d=1,2,3`, **`1.000000` at `d=4`**. |
| **26** (UOR Deg-4 Frame Superoperator & 2-pt Cuts) | Numerical (`CLARABEL` SDP + `HiGHS` LP) | Schur-product `G^{∘2}`: `C5` gives `5/λ_max(G^{∘2}) = 2.834576`; `C7` gives `G_edge = 0.554958`, `G²_edge = 0.307979`, `7/λ_max(G^{∘2}) = 4.331798 > ϑ(C7)`. Adding subcube-`α` `{3,10,33}` and `7,092` unique orbit-reduced Padberg triangle cuts on `d=4` still yields **`Φ_4 = 1.000000`** with max fiber sums `{1D: 1.6537, 2D: 4.4893, 3D: 17.3075} * c`. |
| **27** (Fixed-Level Terwilliger / Lasserre-`k`) | Exact formula evaluation + §6 E1 erratum detector | `(1 - (3/7)^d) ϑ(C7)^d` evaluates to **`8.985237, 33.642745, 117.065010`** at `d=2,3,4` (old pre-erratum printed values `9.985, 34.643, 118.065` were each `+1` too high; detector emits `ERRATUM_E1_STALE_VALUE`). Fixed `k=10` floor reaches `> 1 - 1e-12` by `d=40`. |
| **28a** (`C7²` Rank-11 / Catalytic Haemers) | **Exact rational arithmetic** (`Fraction`) | Bukh–Cox multiplicativity gives `H_f^F(C7²) = (7/2)² = 49/4 = 12.25`, forcing integer `minrk_F(C7²) ≥ 13` (kills rank 11 and 12) and catalytic ratio `≥ 7/2 = 3.5`. |
| **28b** (UPB / Product-State Separability) | Numerical (`float64` eig/SVD) | Pentagon UPB in `ℂ³ ⊗ ℂ³` (embedded in `(ℂ⁵)^{⊗2}`): max orthogonality error `9.71e-17`, `ρ = (I - P_UPB)/4` has rank `4`, `min_eig(ρ^{PT}) = -8.86e-17` (PPT), and CCNR realignment norm `‖R(ρ)‖_1 = 1.097537 > 1` (bound entangled). |
| **28c** (Signed Tropical Hyperfield `rk_TS`) | **Exact finite hyperfield arithmetic** | Explicit symmetric `4×3` matrix `A = [[1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1]]` with `B = A^T` gives unanimous `+1` on all 4 diagonals and balanced `{+1,-1}` (containing `0`) on all 12 off-diagonals ⇒ `rk_TS(I_4) ≤ 3` (fails Gate 1). |
| **28d** (Lee–Yang / `Z(C7²; x)` Zeros) | **Exact integer transfer-matrix DP** + `float64` roots | Exact coefficients `[1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]` (`deg = 10`, `i_10 = 980`); `0/10` complex roots (`max|imag| = 0.0`), `min|r| = 0.073150`. |

## Control Test Suite (`19 / 19` Passed)

- **12 positive controls** across Buckets 25, 26a, 26b, 27 (`vartheta_3`, fixed Lasserre-4, and §6 E1 stale-value flag), 28a (`minrk <= 11`, catalytic Haemers), 28b (UPB), 28c (signed tropical), 28d (Lee–Yang), including disguised code-only Bucket 25 detection.
- **2 rhetorical-escape defeat controls** verifying exact Bucket 25 curve and `minrk(C7²) = 11` still return `DUPLICATE_KILL` despite escape language.
- **2 genuine-escape controls** (`k = k(d) -> ∞`, non-degree-2 global analytic inequality) properly returning `POSSIBLE_ESCAPE_NEEDS_PROOF` rather than blind auto-kill.
- **2 clean controls** verifying bucket names solely inside `why_not_any_closed_bucket` and an unrelated Species-1 claim return `CLEAN`.
- **1 `scan_path` no-exec smoke test** confirming directory ingestion works without executing a trap `evaluate.py`.

## Status Honesty

- **Proved (exact arithmetic / finite check / written proof):** Bucket 28a Bukh–Cox `49/4 → ≥ 13`, Bucket 28c `rk_TS(I_4) ≤ 3` witness, Bucket 28d exact integer `Z(C7²; x)` coefficients, Bucket 27 conditioning formula `(1-(3/7)^d)ϑ(C7)^d`.
- **Numerical only (`float64` LP/SDP/eig/SVD):** Bucket 25 `HiGHS` LP table, Bucket 26 `CLARABEL` Gram `G^{∘2}` & `d=4` cuts LP, Bucket 28b Pentagon UPB PPT/CCNR float witness, Bucket 28d polynomial root extraction.
- **Killed:** All four closed families represented in Buckets 25–28 (subject to the explicit escape conditions flagged for proof review).
- **Overall `submission.json` status:** `numerical` (conservative label covering the combined exact + floating-point suite).
