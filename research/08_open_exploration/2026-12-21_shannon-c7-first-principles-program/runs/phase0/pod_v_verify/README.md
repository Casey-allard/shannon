# Pod V — independent adversarial verification and synthesis (phase 0)

**Campaign:** `2026-12-21_shannon-c7-first-principles-program`
**Tree / task:** tree-6be26c8968d658d3 · shared task-51 (`solve-pod-v`)
**Headcount:** 6 = lead `c7-pod-v` + direct workers `c7-v-w1` … `c7-v-w5` (no further agents)
**Write scope:** this directory only; all other pods read-only; no git, no installs, no pycache, no protected paths.

## Final verdict

**No complete solution of Theta(C7) was produced or accepted in phase 0; the corridor is unchanged:**
`3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
The ledger contains **100 entries** and **0 solution claims**. Live conditional fragments
are G_p, Theta_box, F_2, Q~ on sound pattern-fitting tensors, VBP/L*, and the entropy
EOH/TRMI candidates; every one carries an explicit missing all-n lemma. **Programme-level
correction PV-CORR-WC5-01:** the inherited weighted-C5 strict-gap => Theta(C7)<theta
implication is reversed/not established (Pod S S0 and Pod E's weighted-C5 track are
not-a-proof-route; TRMI/EOH unaffected). Exact calibration (C5, G27, C7, alpha(C7^2)=10, floor(theta^d)) was independently
reproduced; MS-QUAD-47 `phi_{4/7}` was exactly refuted on strong-product submultiplicativity.

## Deliverables

| File | Contents |
| :--- | :--- |
| `CLAIM_LEDGER.md` / `.json` | 100 candidates/claims with laws, status, exact checks, proof gaps, prior art; 11 lead-curated + 89 worker-audited entries; raw per-worker verdict wording preserved; includes PV-CORR-WC5-01 correction |
| `VERIFICATION.md` | Reproducible harnesses/receipts, per-pod verdict summary, prior-art register, root-failure taxonomy, sharpened live proof obligations |
| `ROSTER.json` | 6 members, roles, dirs, artifact presence, environment |
| `POD_REPORT.md` / `.json` | Phase report: verdict, counts, live candidates/obligations, missing root docs at snapshot |
| `lead/` | Lead harnesses, exact receipts, ledger/report builders, README, submission |
| `c7-v-w1/` … `c7-v-w5/` | Each: `README.md`, `submission.json`, `submission.md`, `scripts/`, `outputs/` |

## Reproduce the lead receipts

From `lead/`:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/pod_v_harness.py > outputs/calibration_receipt.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/check_pod_l_constants.py > outputs/pod_l_constants_audit.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/check_msquad47.py > outputs/msquad47_counterexample.json
```

From this directory: run `lead/scripts/build_ledger.py` then `lead/scripts/build_report.py` with the same pinned interpreter.
