# `r2_p3_lead` — Pod 3 Round-2 AGY Lead Audit

See full pod synthesis at [`../POD3_R2_SUMMARY.md`](../POD3_R2_SUMMARY.md) and pod-level manifest at [`../submission.json`](../submission.json).

## Contents
- `audit_pod3.py` — reproducible read-only Python 3.15 audit script covering all 27 worker schemas/files, all 562 `CLARABEL` receipt records, all 4 Gate v8 manifest reruns, all 5 `r2_p3_w12` dual NPZ certificates (78 PSD dual blocks), headline `d=4` reconciliation, and stray `__pycache__`/binary check.
- `output.json` — machine-readable audit output produced by `audit_pod3.py`.
- `gate_reruns/` — fresh Gate v8 (`2026-12-20-v8`) outputs for `r2_p3_w19`, `r2_p3_w20`, `r2_p3_w21`, and `r2_p3_w27`.
- `submission.json` — agent submission record (`is_candidate: false`, `gate_passed: false`, `status: "numerical"`).

## Evidence Separation
- **Proved / exact arithmetic audited:** `w01`–`w04` `B_4` orbit/Wedderburn identities; `w20`, `w22` 100–140-digit integer-$M$ Donsker–Varadhan intervals; `w20`, `w21`, `w26`, `w27` $M=\lceil\vartheta^d\rceil$ Lovász/Galois infeasibility.
- **Numerical (`CLARABEL`-audited):** `w18` $P_4(\vartheta)$ (`cl=False` `0.9896307535`, `cl=True` `0.9418443019`, `minE=0.0422701089`, `Psi_4=0.9848608633`), `w18` $P_4(3.30)$ (`minE=-2.046e-13`, `maxPhi=0.999999999917` `AlmostSolved`), $\vartheta_3(C_7^{\boxtimes 4})\approx 119.5367$ (`w10`, `w14`, `w17`, `w19`), `w12` `78/78` dual PSD blocks PD, `w18` (`d=1..3`) & `w06` (`C_5^4`) live re-executed.
- **Numerical (`SCS`, non-certified):** `w07` projected dual brackets (`0.99028562`, `0.94324009`, `0.04162185`), `w09` `d=4` active-`clq3` sweep (`0.90881023` at $\vartheta$, `1.00000071` at `3.30`), `w11` `d=4` combined runs.
- **Killed / refuted:** All 4 Gate v8 manifests fail (`0/4` pass); Bucket 27 asymptotic fixed-level kill stands; no corridor move.

## Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_pod3.py
```
