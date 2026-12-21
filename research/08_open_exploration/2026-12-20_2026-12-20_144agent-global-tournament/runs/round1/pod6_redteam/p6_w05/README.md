# p6_w05 — Species 1 Gate Stress Test & Adversarial Auditor

## What was built
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w05/script.py): runnable adversarial auditor for Species 1 submissions, plus a 13-case synthetic trap suite executed live against `checks/verify_candidate.py` (`2026-12-20-v7`) and `scripts/calibration_suite.py`.
- [`output.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w05/output.json): captured JSON output from running `script.py` with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`.
- [`submission.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w05/submission.json): tournament metadata (`is_candidate: false`, `gate_passed: false`).

## What is verified / numerical / killed
- **Proved (from obstruction map & exact arithmetic):**
  - Exact rational baseline $(3/7)^d$ at $d=4,5,6,7$: `81/2401`, `243/16807`, `729/117649`, `2187/823543` (`0.03373594`, `0.01445826`, `0.00619640`, `0.00265560`).
  - Bucket 27 $O(1)$-conditioning lower bound $(1 - (3/7)^d)\vartheta(C_7)^d$ at $d=2,3,4$: `8.985237`, `33.642745`, `117.065010` (matching erratum E1).
  - Exact `exp121` sign flip: $4^{d-1} \cdot 4\cos^2(3\pi/7)$ is `12.675985 < 16` at $d=4$ and flips to `50.703940 > 32` at $d=5$ (`202.815759 > 64` at $d=6$, `811.263034 > 128` at $d=7$).
- **Numerical / verified by script execution (`STATUS: PASS`, exit 0, zero warnings):**
  - Loaded and zero-conflict-verified all 5 staged `stage22` record codes (`d=4 M=108`, `d=5 M=367`, `d=6 M=1109`, `d=7 M=3670`, `d=7 M=3686`) and computed exact full-grid FFT shells ($b(\chi) = \#\{j : \chi_j \in \{3,4\}\}$):
    - `d=4 M=108`: deficit `0.108559`, `b0=0.072497`, `b1=0.637228`, `b1..3=0.925109`, `max|x̂|/M=0.682408`
    - `d=5 M=367`: deficit `0.086934`, `b0=0.060585`, `b1=0.532723`, `b1..3=0.915027`, `max|x̂|/M=0.681036`
    - `d=6 M=1109`: deficit `0.168361`, `b0=0.044355`, `b1=0.386619`, `b1..3=0.890550`, `max|x̂|/M=0.527448`
    - `d=7 M=3670`: deficit `0.170462`, `b0=0.017495`, `b1=0.196750`, `b1..3=0.884381`, `max|x̂|/M=0.711264`
    - `d=7 M=3686`: deficit `0.166845`, `b0=0.020461`, `b1=0.241865`, `b1..3=0.893687`, `max|x̂|/M=0.692482`
  - **13/13 synthetic test expectations met:**
    - `11/11` red-flag traps **passed `verify_candidate.py` v7** (`gate_v7_passed: true`), exposing the exact v7 Species 1 blind spots.
    - `11/11` red-flag traps were **rejected by `script.py`** across R1 (`O(1)` conditioning, `1-(1-(3/7)^d)^4`, `d*(3/7)^d`, disguised Terwilliger metadata), R2 (staged record-code size deficit, explicit `all_7d_coordinates=false`, empirical `b=1` DFT share), R3 (missing `C_5` calibration, `C_5^2` false positive, nonlinear keyed-flat `C_5^4`-only failure), and R4 (`exp121` `d>=5` sign-flip claim).
    - `1/1` negative control (`0.5*(3/7)^d`) rejected by both v7 and `script.py`.
    - `1/1` synthetic specificity control passed both v7 and `script.py` (`0/1` false positive, verifying negation-aware text screening). Note: this fixture is **not** a mathematical theorem on $P_d$.
- **Killed / Refuted (not a candidate):**
  - No $\Theta(C_7)$ upper bound is claimed. Any Species 1 submission beating $(3/7)^d$ at $d=5,6,7$ purely via constant-factor/polynomial multiples of $(3/7)^d$, fixed-level conditioning, finite record-code statistics without a dual certificate on all $7^d$ coordinates of $P_d(\rho)$, or metrics failing $C_5$ (including nonlinear keyed-flat $C_5^4$) is **rejected** as invalid.

## Re-run commands
```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --audit-manifest path/to/manifest.json
```

## Caveats
- Static AST/regex checks on `source_code` and JSON metadata catch common conditioning/empirical patterns but are not a formal proof verifier; passing `script.py` only means `PASS_AUDIT_ELIGIBLE_FOR_PROOF_CHECK`, never that a claim is proved.
- `output.json` computes exact `d=4..7` DFT shells for the 5 staged files listed in the task brief; note per obstruction map §6 E3 that the true current $d=6$ record is `M=1118` (not `1109`).
