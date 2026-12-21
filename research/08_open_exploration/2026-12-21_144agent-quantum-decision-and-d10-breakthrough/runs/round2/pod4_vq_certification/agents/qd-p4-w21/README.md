# qd-p4-w21 — Round-2 independent audit of Pod-4 V_Q certification outputs

**Stage:** AUDITED (FINAL SNAPSHOT): 23/23 worker dirs populated, 0 empty

## What this directory contains

- `vq_audit_harness.py` — reusable audit library: reference V_Q block re-verification (hash, shape, row-count, independent svec-inverse eigenvalue replay at both saved candidates), Round-2 worker inventory/hash/JSON-parse/deliverable completeness, overclaim language scan, numeric cross-checks.
- `run_round2_audit.py` — rerunnable driver; regenerates `AUDIT.json`, `AUDIT.md`, `submission.json` and `outputs/`.
- `AUDIT.json`, `AUDIT.md` — latest audit snapshot.
- `outputs/audit_snapshot.json`, `outputs/audit_stdout.txt`, `outputs/audit_stderr.txt` — captured runs.

Reproduce:

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod4_vq_certification/agents/qd-p4-w21
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_round2_audit.py
```

## Independently verified reference V_Q facts

- Reference verification: **PASS** (25 checks, 0 failed).
- V_Q Gram localizer: **10 blocks**, **13,552 svec rows**, row-major sqrt2 realified svec, on the **4,957-variable** tightened K-lift (22 old PSD blocks = 19,496 rows + 10 V_Q blocks = 13,552 rows → 33,048 PSD rows; +746 augmented equalities +44 inequalities → y length 33,838).
- Independent replay at the saved SCS candidate `scs_vq_x.npz` reproduces all 10 reported V_Q block minimum eigenvalues (**abs diff < 1e-11**; exact to print); V_Q-only min = `-2.1264925190153423e-06` (A1_triv), global min_psd_eig `-1.2767528853957488e-05` is the old `K0_old:M2_triv` block.
- Independent replay at the earlier pre-V_Q candidate gives union V_Q min eig `-0.042622297525739636` vs printed `-0.042622297477293514` (float32 storage, diff 4.8e-11).
- **ERRATUM (confirmed independently):** the first Round-2 Pod-1 export (and Round-1 `scs_vq_probe.py`) stored the 13,552 V_Q rows as A=+R instead of A=-R, so the conic slack was −K_V(x) and the exported constraint enforced the INVALID K_V(x)⪯0. Its SCS p≈1.6974e-4 diagnostic is **WITHDRAWN**. Post-fix export (manifest ab7f1a54…, 16:23:35Z) verifies A=-R exactly (max|A+R|=0; slack=+svec(K_V(x))). Corrected-sign SCS (w12: p≈0.02041, pres 1.54e-3, inaccurate/time-limited) returns to the ~1/49 baseline and is still far from feasible; **not a certificate**.
- Corrected-sign diagnostics reported by workers: w12 SCS p=0.020410 (inaccurate); w07 SCS corrected p≈0.020403 (inaccurate); w16 CVXPY-SCS p≈0.020408 (optimal_inaccurate, min PSD eig −1.324e-4); w16 HiGHS diagonal-relaxation LP attains p=1/49 exactly (LP ignores PSD blocks). All are diagnostics; none is a certificate or an exclusion.
- Consolidated worker status: 23/23 worker dirs populated, 23/23 with submission.json + README.md; no certificate, no α*(C7²)≤10 claim, no accepted rational Farkas manifest; α*(C7²)∈{10,11} remains OPEN; Θ(C7) corridor unchanged.

## Round-2 worker audit snapshot

- Worker dirs expected: 23; with files: **23**; missing/empty: **0**.
- Overclaim scan: 182 file(s) contain unqualified claim-word candidates — manual review required.

## Honest verdict

ERRATUM CONFIRMED AND FIXED at this snapshot: pre-fix export had VQ rows = +R (invalid K_V<=0 overconstraint; Round-1 SCS p~1.70e-4 withdrawn); post-fix export rows = -R exactly (max|A+R|=0), slack=+svec(K_V(x)); corrected-sign SCS diagnostic returns p~0.02041 (inaccurate/time-limited, not feasible). Reference V_Q artifacts independently re-verified: PASS (25 checks, 0 failed); Round-2 VQ_MODEL_INTERFACE.md/model: PASS (20 checks, 0 failed). AUDITED (FINAL SNAPSHOT): 23/23 worker dirs populated, 0 empty. No certification of alpha*(C7^2)<=10 may be inferred from any numeric/diagnostic SCS or CLARABEL point (p~1.7e-4 diagnostic is not a certificate); an exact rational Farkas dual would be required. 182 file(s) contain unqualified claim-word candidates — manual review required.

