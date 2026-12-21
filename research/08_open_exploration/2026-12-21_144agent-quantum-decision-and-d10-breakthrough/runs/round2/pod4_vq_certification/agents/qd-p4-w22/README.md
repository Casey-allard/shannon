# qd-p4-w22 — Consolidated MODEL_VALIDITY report (Round 2, task-44)

**Agent:** `qd-p4-w22` (Pod 4 V_Q certification) · **Round:** 2 · **Task:** `task-44`
**Write scope:** only `runs/round2/pod4_vq_certification/agents/qd-p4-w22/`. No git, no installs, no protected paths; read-only inputs; `CUDA_VISIBLE_DEVICES=""`; pinned Python `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Deliverables

| File | Contents |
|---|---|
| `MODEL_VALIDITY.json` | machine-readable consolidated model-validity report: exact definitions, operator checks, svec convention, dimension/block/hash tables, verified vs unverified, invalidity risks, worker evidence, independent checks |
| `MODEL_VALIDITY.md` | full prose report with tables |
| `submission.json` | worker submission: verdict, model state, key findings, verified checks, risks, evidence, limitations |
| `README.md` | this file |
| `scripts/model_validity_checks.py` | independent read-only checks H1–H10 on the current model (hashes, dims, svec perm, equalities/T, reduced models, VQ block identity, SCS candidate evaluation, weak-candidate VQ spectra, top-left H² reuse, sign/erratum/interface table) |
| `scripts/build_model_validity_report.py` | builds `MODEL_VALIDITY.json/md`, `submission.json`, `README.md` from current manifest + captured checks |
| `captured/model_validity_checks.json` | captured results of `model_validity_checks.py` (12/12 PASS) |

## Headline verdict

- **Intended model valid:** `K_V = [[L_H², L_HV_Q],[L_VQH, L_VQ²]] ⪰ 0` is the Gram matrix of `{H w, V_Q w}`; equivalently `L_(cH+dV_Q)² ⪰ 0`. `V_Q ⪯ H` / `L_RQ` is **false** and not imposed.
- **Initial export invalid (sign bug):** first re-export (16:11:21Z) stored VQ rows as `+R` instead of `−R` under `A x+s=b`; that enforced `K_V ⪯ 0`. Superseded hashes: rowmajor `d31132f7…`, colmajor `e856cdd3…`, red rowmajor `df0cd59a…`, red colmajor `ff7e1246…`. Round-1 `scs_vq_probe.py` `p≈1.697e-4` is **WITHDRAWN**.
- **Resolved erratum:** Pod1 re-exported corrected `−R` model at **16:23:35Z**, manifest sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`. Current VQ rows `= −Rstack` exactly (diff nnz 0); old rows unchanged. All 12 independent checks PASS.
- **No certificate:** no exact rational/interval Farkas or primal certificate; no CLARABEL/high-precision solution. Corrected-sign SCS diagnostic (w12: 401 iters/215.8 s, inaccurate/time-limit, `p≈0.020410`, min PSD slack eig `−9.67e-5`, ineq violation `0.0204`) is neither a feasible point nor a certificate. `alpha*(C7⊠2) in {10,11}` remains **OPEN**.
- **Pending:** first-principles coefficient rebuild (w02 census present; w03/w13 not complete at snapshot), exact rational export, high-precision solve/Farkas, independent audit of corrected blocks.

## Reproduce

```bash
cd <repo root>/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod4_vq_certification/agents/qd-p4-w22
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/model_validity_checks.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_model_validity_report.py
```

`model_validity_checks.py` reads the current `runs/round2/pod1_quantum_upper_vq/model/` and Round-1 artifacts read-only; it writes only `captured/model_validity_checks.json`. `build_model_validity_report.py` reads the current manifest and captured checks, writes `MODEL_VALIDITY.json/md`, `submission.json`, `README.md`.

## Key evidence (worker artifacts, read-only)

- `runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md` (erratum + corrected hashes; sha256 `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`).
- `runs/round2/pod1_quantum_upper_vq/model/VQ_MODEL_SHA256.json` (current manifest; sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`, exported `2026-12-21T16:23:35Z`).
- `runs/round2/pod4_vq_certification/agents/qd-p4-w12/out/audit_export_sign.json`, `operator_validity.json`, `scs_corrected_sign.json`.
- `runs/round2/pod4_vq_certification/agents/qd-p4-w08/outputs/vq_model_meta.json`, `scripts/build_vq_model.py` (caught sign; corrected A_vq = −R).
- `runs/round2/pod4_vq_certification/agents/qd-p4-w20/outputs/model_validity_checks.json` (exact m=2 counterexample; corrected export structure).
- `runs/round2/pod4_vq_certification/agents/qd-p4-w01/INTERFACE_AUDIT.md`, `qd-p4-w04/outputs/audit_report.json`, `qd-p4-w17/outputs/svec_audit_ledger.json`, `qd-p4-w11/outputs/part1_counts.json`, `qd-pod4/lead_model_linalg_audit.json`.
- `runs/round2/pod4_vq_certification/agents/qd-p4-w07/outputs/sign_audit.json` (dual candidate bTy=+8.491e-5 > 0; not an exclusion).
- `runs/round2/pod4_vq_certification/agents/qd-p4-w16/outputs/direct_clarabel_corrected.json` (CLARABEL NumericalError, no result).
