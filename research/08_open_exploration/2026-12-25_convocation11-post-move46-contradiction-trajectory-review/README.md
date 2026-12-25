# Convocation 11 — Post-Move 46 Full Repository, History & Contradiction Trajectory Review

_Date: 2026-12-25 · Status: `closed` · Anchor: `origin/main` `43c46a775` (post-Move 46) · `A1` Probe: `AST=0`, `0.0599 s` local re-verified (`-B -W error`)_

## Question Audited

> "bring the councel chairs in for a full review of the repo and the history and the trajectory for these contradiction proofs we are building to make sure we are still on the right track"

## Verdict Tally (Reconciled across 22 Audited Rows by Chair `A2`)

- **`6 SURVIVES (proved)`:** `T4-KILL-1A` (`Phi_Sh(eta>0) -> 0`), `T4-KILL-1B` (`psi_n(beta>0) -> 0`), `M45-B-LAW` (`(q/2)^{d-k} alpha(C_q^k)` exact, `max_abs_err=1.705e-13`), `H9-H12-TRAP` (4-locked finite-`k` / wrong-direction polish trap), `S29-PRIOR` (Stage 29 `Thm S29-A1.2`: `C_7^2=10.063046 [UB 10.067017]`, `Cbar_7^2=4.054443 [UB 4.054515]`, exact `alpha(Cbar_7^2)=4`), `C5-FORENSIC` (`M41B–M46A` + `LEAN4_SPECS.md §4` linear-subgroup substitution in `KF_chiral`/`I_3(f)`).
- **`7 SURVIVES`:** `M44A-MISS` (`H_3`-product overshoot `+51.59%`/`+78.67%`), `RADER7-SIGN` (`eta=0` exact face), `H0-PERP-H3` (`H_0^\perp == H_3` exact), `S1-EQUICONT` (`OBSTRUCTION_MATRIX.json` `S1` missing equicontinuity), `T2-2` (Fourier `B_0`-vs-complement split of `exp206/exp211` + `alpha_qc(G_27)`), `M-T3-2` (`(Q_H^+)^2` `core_NPA2`/$\vartheta_3^{S_3}$ + fiber MILP), `T4-C11-2` (`Q_H`/`Q_H^+` closure + `H`-coset `graphop` census).
- **`5 WOUNDED`:** `C5-M46A-DROP` (`m46a` L274 retained buggy `KF_chiral`, dropped only `I_3(f)`), `T2-1-SPIKE` (threshold formula true, `Phi_{R_alpha}` itself killed), `T1-1` (Stage 29 `d=3` one-shot kill test, fixed-`k` supermultiplicative by `S29-A1.5`), `T1-2` (prior art: `Bucket 12`, `S29-A3.1`, `33-C3`), `T4-C11-1` (prior art: `F16-C1`, `<10 s` finite gate only).
- **`4 KILLED`:** `QH-B0-MODES` (true DFT: `17` active / `32` zero on `Q_H, Q_H^+`; `5`/`20` on `Q_{H_5}`), `T2-1` (`Phi_{R_alpha}(eta>0)` killed by `T4-KILL-1`, including `G_27` control), `M-T3-1` (`psi_k^{Q_H^+}(beta>0)` killed by `T4-KILL-1`), `PHI-SH-PSI` (`M44-A` `Phi_Sh` & `M45-A/M46-A` `psi_n`).

## Key Course-Corrections & Portfolio Rebalance

1. **HALT `H_9^4 / H_9^5 / H_12^3` Schrijver dual polish** (wrong direction `H_9 <= H_12 <= C_7`, supermultiplicative $\vartheta'$, `B10`, `dc_3_to_4` drops `>55%`).
2. **RETIRE `Phi_Sh(eta>0)`, `psi_n(beta>0)`, `Phi_{R_alpha}(eta>0)`, and `psi_k^{Q_H^+}(beta>0)`** (`T4-KILL-1` uniform random-subset collapse at $s=u_1$).
3. **HALT duplicate weaker `B49` polishing** on `C_7^2 / Cbar_7^2` (trails Stage 29 `Thm S29-A1.2`).
4. **REPAIR `C_5` calibration scripts** (`assert len(periods) == 1` on true `KF_chiral` and `I_3^{ch}(f)`) + flag `LEAN4_SPECS.md §4` & `OBSTRUCTION_MATRIX.json` `S1` errata.
5. **Rebalance active portfolio:** **Branch A `30%`** (random-set-immune `s > u_1` only) · **Branch B `30%`** (`T1-1`, `T2-2`, `<10 s` `T4-C11-1` gate) · **`S4` (`Q_H / Q_H^+`) elevated to `40%`**.

## Closed Buckets / Assumptions Referenced

Explicitly audits all `51` closed buckets (`B10, B12, B16, B20–B22, B25–B27, B29, B32, B38, B39, B41–B45, B47–B49, B51`, `S29-A1.2/A1.5/A3.1`, `33-C3`, `F16-C1`, `ConicSubmultCollapse.lean`) and open seams `S1–S6`. See [`06_A2_conv11_trajectory_blueprint.md`](memos/06_A2_conv11_trajectory_blueprint.md) for the complete Closed-Bucket Escape Table, 5-Graph Calibration Proof Table, Distance-to-Proof Scorecard, and strictly zero-matmul **Moves 47–49 Build & Test Plan**.

## Artifacts

- [`memos/00_BLACKBOARD_BRIEF.md`](memos/00_BLACKBOARD_BRIEF.md) — Shared brief & 3 audit questions
- [`memos/01_T1_conv11_algebraic_audit.md`](memos/01_T1_conv11_algebraic_audit.md) — Chair `T1` (Algebraic Operator Theorist)
- [`memos/02_T2_conv11_analytic_audit.md`](memos/02_T2_conv11_analytic_audit.md) — Chair `T2` (Analytic Fourier Theorist)
- [`memos/03_T3_conv11_equality_audit.md`](memos/03_T3_conv11_equality_audit.md) — Chair `T3` (Constructive Equality Theorist)
- [`memos/04_T4_conv11_provocateur_audit.md`](memos/04_T4_conv11_provocateur_audit.md) — Chair `T4` (Cross-Domain Provocateur)
- [`memos/05_A1_conv11_redteam_audit.md`](memos/05_A1_conv11_redteam_audit.md) — Chair `A1` (Adversarial Red-Team Auditor)
- [`memos/06_A2_conv11_trajectory_blueprint.md`](memos/06_A2_conv11_trajectory_blueprint.md) — Chair `A2` (Chief Synthesis Architect & Moves 47–49 Blueprint)
- [`checks/a1_conv11_probes.py`](checks/a1_conv11_probes.py) · [`checks/a1_conv11_probes.json`](checks/a1_conv11_probes.json) — Pure stdlib zero-matmul verification probes (`AST=0`, `0.0599 s`)

## Reproduce

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_convocation11-post-move46-contradiction-trajectory-review/checks/a1_conv11_probes.py
```
