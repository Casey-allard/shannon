# qd-p4-w23 — Independent Pod-4 audit & numerical verification

Agent: `qd-pod4/qd-p4-w23` (Pod 4, upper-frontier independent auditor).
Timeline: `tree-a7e8c2de89848c9d`, `task-38`.

## Deliverables (all in this directory)

- [`AUDIT.md`](AUDIT.md) — human-readable audit ledger, pass/fail per claim,
  errata, verified kills and limitations.
- [`AUDIT.json`](AUDIT.json) — machine-readable audit ledger.
- [`submission.json`](submission.json) — assignment/verdict/key numbers.
- [`scripts/verify_pod4_audit.py`](scripts/verify_pod4_audit.py) — self-contained
  runnable verifier (no Pod-4 worker imports).
- [`outputs/verify_output.txt`](outputs/verify_output.txt) and
  [`outputs/verify_output.json`](outputs/verify_output.json) — captured output of
  the last full run.

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/verify_pod4_audit.py --out outputs/verify_output.json
```

Runtime ~30 s (C7^2 MILP 0.6 s; C7^3 MILP capped at 20 s; LP/SDP anchors fast).
No package installs, no `__pycache__`, no binaries.

## What the script verifies

1. `theta(C7)=3.3176672073940954` to 90-digit decimal precision and exactly in
   `Q(rho)`, `rho=2cos(pi/7)`; `theta^2=11.006915699018135`,
   `theta^3=36.517283269183725`; minimal polynomial `x^3+7x^2-49x+49`.
2. `alpha(C7^2)=10` by HiGHS MILP (optimum, gap 0) + exact 0-conflict witness;
   `alpha(C7^3)=33` via the prior certified 33-point witness (exact check).
3. `theta` and Schrijver `theta'` on `C5, C5^2, C7, C7^2, C7^3` by the
   translation-averaged Fourier LP (theta'(C7^3)=theta(C7)^3).
4. Group orders: `|C7 wr S3|=2058`, `|D7 wr S3|=16464`, `|B3|=48`, B3 orbit
   counts 20 vertex / 17 two-point / 406 three-point / 423 SDP variables.
5. `exp168-173` absence in the archive index (max exp=133) and raw repo text.
6. Available Pod-4 worker certificates (w01 F2 witness rank, w03 F5 certificate
   structural checks) and hygiene scan (file counts, zero-byte files,
   `__pycache__`/binary check, submission/README presence).

## Bottom line

- **No Pod-4 claim moves the corridor**; all checked mechanisms are KILLED/CLOSED
  or finite-d numerical diagnostics; **zero live candidates**.
- **Bucket-27 printed anchor `theta_3(C7^3)=35.127881` is NOT reproduced**:
  primary Stage-32 receipts give 35.12751009 / 35.12750861 / 35.12730932, worker
  w12 gives [35.12750681, 35.12730684], worker w21 CLARABEL gives
  35.127306891554696 (Delta 5.74e-4); qualitative conclusion unchanged.
- **Brief erratum:** `theta(C7)^3 = 36.517283269183725`, not `36.517666`.
- **Group-order discrepancy resolved:** 2058 = `|C7 wr S3|`; 16464 =
  `|D7 wr S3|`; the brief mislabels 2058 as D7 wr S3.
- **exp168-173 absent** from the checkout (archive ends at exp133); citation is
  dangling/vacuous.

## Limitations

- `theta_3(C7^3)` was not re-solved with my own independent SDP in this window;
  the discrepancy is established from primary receipts + two independent worker
  reruns, but the exact value is quoted to ~1e-6 only.
- `alpha(C7^3)=33` upper bound is the known Lean-certified result; my
  time-limited MILP did not re-prove it (only verified the 33-point witness).
- F3/F7/F11 certificates and exotic tensor workers were not recomputed
  line-by-line; their claims agree with closed prior results.
- LP/MILP numbers are float64 solver outputs; theta anchors use high precision.
