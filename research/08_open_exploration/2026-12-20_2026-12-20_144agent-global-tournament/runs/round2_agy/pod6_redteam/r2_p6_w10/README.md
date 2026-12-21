# `r2_p6_w10` — Deterministic Duplicate Detector: Buckets 32–34

**Pod:** `pod6_redteam` | **Target Buckets:** `32`, `33`, `34` (`MASTER_OBSTRUCTION_MAP_2026-12-20.md` §8)  
**Deliverables:** `detector_b32_34.py`, `script.py`, `output.json`, `submission.json`, `README.md`  
**Status:** `computer-assisted (exact arithmetic)` — `is_candidate: false`, `gate_passed: false` (audit tool, not a $\Theta(C_7)$ candidate).

## What It Detects

- **Bucket 32** (5 sub-families `32a`–`32e`): Vinberg homogeneous cones (`V_5`, `V_5^*`, `V(m,r)`), power/exponential cones (`K_alpha`, `K_exp`, `DD_alpha`, `P_alpha`, `SAGE-2/3`, `cp.ExpCone`, `cp.PowCone3D`), Jordan-free associative matrix algebras (`M_r(R[eps]/(eps^2))`, parabolic radical, Flor cone, accretive `Y`-fitting), octonions (`O`, `O_s`, `H_3(O)`, Cayley-Dickson, associator/triple brackets), and QI monotones / primal cones (`Max-Rains`, `FW_2^*`, `2x2-PSD`, `DD^*`, `LOC^(0)`, `Diag_PSD`, Werner-Holevo, `RoM`/Gross Wigner mana, `LN_2`, Belavkin-Staszewski/Petz/sandwiched Rényi over asymmetric cones).
- **Bucket 33** (4 sub-families `33a`–`33d`): Sign-flip pinching / `D_sigma`-invariance & Pietsch `p`-summing `pi_p`, nonlinear `p`-Laplacian Hoffman & Lumer-Bauer `r_p(B)`, continuous-torus `(R/3.5Z)^d` Riesz/Steiner/Barthe/Talagrand `T_2`/Cube-Zador, and non-Hermitian / real-spectrum hyperbolic fitting pencils `det(tI-M)` with girth odd-power-sum equations.
- **Bucket 34** (4 sub-families `34a`–`34d`): Hard-core polymer cluster expansions (`KP`, `Dob`, `FP`, `Shearer`, Mayer series, `lambda_u`, Vieta `N/R_u`, `F_lambda`), odd-order Sturm-certified cumulants `U_{2m-1}`, Pirogov-Sinai Bohr-box contours / neutral flips (`5^d-3^d`) / Sanov `delta_c=0.019251`, and Bethe/Möbius-Kikuchi/TRW/GTZ/Shearer-clique/Bregman-Minc/Chertkov-Chernyak loop series/Bethe-Hessian.

## Architecture (`detector_b32_34.py`)

Pure Python stdlib (zero external deps, zero randomness):
1. **LaTeX/Unicode/symbol normalization** (expands `O`, `FW_2^*`, `LOC^(0)`, `DD_alpha`, `K_exp`, `K_alpha`, `pi_p`, `Phi_p^Hof`, `V_5^*`, `T_2`, `Cbar_7`, etc.).
2. **Contrast-clause separation** (prevents false `CLOSED_DUPLICATE` flags when terms appear exclusively inside rebuttal/contrast clauses such as `"Unlike Vinberg V_5 cones..."`, `"Distinct from..."`, `"Does not use..."`, while stopping at `"via"`/`"using"` so `"breaks Bucket 24 via Vinberg's V_5"` is still caught).
3. **Python AST extraction** (imports, identifiers split on camelCase/snake_case, function/class names, attributes, docstrings, short string literals; syntax errors are recorded without crashing).
4. **Contextual numeric-fingerprint matching** (deduplicated; single bare numeric hits never trigger `CLOSED_DUPLICATE`).
5. **Deduplicated scoring & transparent verdicts**: `CLOSED_DUPLICATE`, `NEEDS_MANUAL_REVIEW`, `ADJACENT_NOT_DUPLICATE`, `NO_MATCH`, plus required rebuttal burden and `rebuttal_metadata`.

## CLI Usage

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w10/detector_b32_34.py \
  --manifest <manifest_or_submission.json> [--files <README.md> <evaluate.py> ...] [--json-out <out.json>]
```

Re-run full 41-case positive/negative/edge test suite:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w10/script.py
```

## Exact Test Results (`output.json`)

41 total cases (`missing_real_cases: []`), exit code `0`, Python 3.15 (`-B -W error`):

| Bucket | TP | FN | FP | TN | Recall | Precision | FPR |
|---:|---:|---:|---:|---:|---:|---:|---:|
| **32** | 11 | 0 | 0 | 30 | `1.0` | `1.0` | `0.0` |
| **33** | 9 | 0 | 0 | 32 | `1.0` | `1.0` | `0.0` |
| **34** | 7 | 0 | 0 | 34 | `1.0` | `1.0` | `0.0` |

- **Real Round-1 positives (15/15 exact bucket, 0 cross-bucket hits):**
  - B32: `p2_w13` (`meta` `28.0`, `full` `40.0`), `p2_w14` (`29.0`), `p2_w15` (`31.0`), `p2_w16` (`26.5`), `p1_qi_w2` (`full` `15.0`), `p1_qi_w3` (`full` `59.0`).
  - B33: `p1_sl_w2` (`39.0`), `p1_sl_w3` (`21.0`), `p2_w12` (`22.5`), `p2_w21` (`14.0`), `p2_w22` (`13.5`).
  - B34: `p1_sm_w1` (`49.0`), `p1_sm_w2` (`28.5`), `p1_sm_w3` (`38.0`).
- **Disguised synthetic positives (12/12 exact bucket, 4 per bucket, 0 cross-bucket hits):** scores `5.5`–`15.0`, including AST-only `cp.ExpCone`/`cp.PowCone3D` detection.
- **Cross-bucket Round-1 negatives (0/6 FP):** `p1_os_w1` (B29), `p1_ag_w2` (B30), `p2_w10` (B31), `p1_ac_w1` (B35), `p1_sl_w1` (B36) all `NO_MATCH (0.0)`; `p2_w11` (B37) returns `NEEDS_MANUAL_REVIEW (1.5)` on B33 due to an explicit `"gurvits"` reference (not `CLOSED_DUPLICATE`).
- **Synthetic negatives (0/8 FP):** `d=4` Terwilliger SDP, Lean `Z[rho]`, `d=8` witness verifier, bare numeric coincidence, and Unicode-only symbols are `CLEAN_B32_34`; the 3 rebuttal-only controls (`b32`, `b33`, `b34`) classify strictly as `ADJACENT_NOT_DUPLICATE`.
- **Edge & determinism checks:** `determinism_ok: true` (`0` SHA-256 mismatches across all 41 rerun cases), `latex_and_syntax_error_resilience_ok: true`, `empty_payload_ok: true`, `via_clause_positive_ok: true`, `unlike_before_via_negative_ok: true`.

## Proved / Exact vs. Heuristic Limits

- **Verified exact/deterministic:** All 41 test verdicts, confusion matrix counts, and SHA-256 rerun equality in `output.json`.
- **Heuristic (NOT a mathematical proof):** A `CLOSED_DUPLICATE` flag is a deterministic text/AST/fingerprint audit signal for sync review, not a formal reduction proof. A completely novel phrasing using none of the known mathematical primitives, symbols, or Python identifiers can evade detection, and an author who genuinely breaks a closed assumption of Buckets 32–34 must be reviewed manually against `required_burden`.
- **Killed / Refuted:** None (audit utility only).
