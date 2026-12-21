# qd-p1-w12 — Round-2 calibration of the VQ-strengthened model (task-41)

**Agent:** `qd-p1-w12` · **Pod:** `pod1_quantum_upper_vq` · **Lead:** `qd-pod1` · **Tree:** `tree-a7e8c2de89848c9d` · **Task:** `task-41`
**Status:** numerical calibration, honest negative on m=11 exclusion. Diagnostics only, **no certificate**.
**Scope:** wrote only under `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w12/`; no git, no installs, no protected paths, no `__pycache__`/`.pyc`.

## TL;DR (corrected-sign model)

1. **K_V is PSD on explicit valid protocols.** Verified exactly (fp) on the m=10 Hales classical protocol (d=1, 10-vertex independent set; full 982×982 K_V, min eig −5.6e−15) and on 6 random valid **noncommuting** POVM tuples (m=2,3,4; d=2,3,4; max commutators 0.05–0.38; all protocol axioms verified; K_V min eig ≥ −6.1e−16).
2. **m=10 remains feasible at p=1/49.** Classical Hales protocol (α(C7⊠C7)=10) gives a valid protocol; K_V is PSD on it; symmetrization gives a feasible reduced moment vector with p=1/49. SCS on the m=10 VQ model (built at 32 blocks / 13,552 VQ rows) reaches p=0.02040934 with max_p and p=0.02040816327 with fixed p=1/49 (both time-limited/inaccurate; cap 1/49=0.02040816, within 1.2e−6 / 8e−12), confirming the calibration.
3. **Corrected-sign m=11 VQ SCS does NOT exclude m=11.** On the lead's corrected reduced 4208-variable model, SCS max_p reaches **p = 0.02040712968** (dual bound on p = 0.0204066003), within **1.03e−6 of 1/49**, with all 10 VQ blocks PSD to **−4.67e−10** (K_V satisfied), augmented eq residual 6.2e−16, ineq violation 0. Time-limited at 501 iters / 236.8 s, old22 min eig −9.08e−5 (inaccuracy). The fixed p=1/49 run reaches p=0.0204081632286 (within 3.7e−11 of 1/49), VQ min eig −9.3e−10, old22 min eig −1.89e−4. This is essentially the same p cap as m=10 ⇒ the valid VQ Gram localizer does **not** separate m=11 from m=10 at this relaxation level.
4. **Sanity checks passed:** corrected VQ rows are `-R` (slack `b−Ax = +svec(K_V) ≥ 0`; hashes match corrected manifest `ab7f1a54…`); full 1080×1080 K_V(x) at random x has the same spectrum as the weighted union of the 10 reduced VQ blocks (copies 1,9,1,9,1,9,1,9,2,18; weighted dim 2160; min eig match exact; max sorted eig diff 1.7e−5/3.7e−5 on ~1e3 scale from float32 block coefficients). K_V is a Gram matrix (valid without V_Q≤H) and is not implied by the ten K_i blocks (m-times sharper Schur complement).

## Sign erratum (resolved; documented for the record)

The initial VQ export (~11:11 ET) stacked the 13,552 VQ rows as `+R` in an `A=−R` export, so the conic slack `b−Ax` was `−svec(K_V)` and the solver enforced **K_V⪯0** (invalid). The Round-1 `scs_vq_probe.py` p≈1.70e−4 result was therefore an artifact and was withdrawn by the lead. The lead fixed the export ~11:23 ET (VQ rows now `−R`; hashes: full rowmajor `51caee1a…`, red4208 rowmajor `3d1a3a2d…`, manifest `ab7f1a54…`, interface `6b2f83ff…`). w12 audited the corrected files: hashes match, `A_vq = −R_V` exactly (rel. err 0.0 on random probes). All results below use the corrected model.

## (1) K_V on explicit valid protocols

`outputs/kv_protocol_checks.json`. Full K_V built directly from operators via
`L_{XY}[w,w'] = Tr(O_w† X Y O_w')/d`, W = {1} ∪ {A_{i,u}}, V_Q=Σ_iΣ_{u∈Q0}A_i^u.

| protocol | m | d | protocol valid | K_V dim | K_V min eig | max eig | max commutator |
|---|---:|---:|---|---:|---:|---:|---:|
| Hales classical (10-vertex IS, d=1) | 10 | 1 | yes | 982 | −5.56e−15 | 22.0 | 0 |
| random, 5 outcomes/msg on IS supports | 2 | 2 | yes | 198 | −1.49e−16 | 1.534 | 0.090 |
| random, 5 outcomes/msg on IS supports | 2 | 3 | yes | 198 | −3.92e−16 | 1.463 | 0.054 |
| random, 5 outcomes/msg on IS supports | 2 | 4 | yes | 198 | −1.41e−16 | 1.444 | 0.080 |
| random, 3 outcomes/msg on IS supports | 3 | 2 | yes | 296 | −4.09e−16 | 3.049 | 0.138 |
| random, 3 outcomes/msg on IS supports | 3 | 3 | yes | 296 | −4.50e−16 | 2.288 | 0.214 |
| random, 2 outcomes/msg on IS supports | 4 | 2 | yes | 394 | −6.06e−16 | 3.642 | 0.382 |

Random tuples: vertices of the verified 10-vertex independent set are partitioned into supports S_i; each S_i carries a random K-outcome POVM summing to I_d. All cross pairs between distinct S_i are non-confusable, so all cross-message orthogonality constraints are vacuous; random POVM effects are genuinely noncommuting (max commutator 0.054–0.382). Protocol axioms (H≥0, A_i^u≥0, Σ_u A_i^u=H, A_i^u A_j^v=0 on confusable pairs) were verified numerically for every tuple.

## (2) m=10 feasibility with VQ blocks

- Exact HiGHS MILP (Round-1): α(C7⊠C7)=10, witness `[[0,0],[0,2],[1,5],[2,1],[2,3],[3,5],[4,1],[4,3],[5,6],[6,4]]`.
- The Hales d=1 deterministic protocol is valid and K_V is PSD on it (above). Symmetrized orbit moments give a feasible reduced moment vector with p=1/49; since every true protocol satisfies K_V⪰0 (Gram proof), the 32-block VQ model is feasible at p=1/49, and `49p≤1` caps max p at 1/49.
- m=10 VQ model built independently (`outputs/vq_blocks_m10.npz`, 10 VQ blocks, 13,552 rows; 22 prior blocks built via w06 `assemble_direct_model(m=10, mode="K")`; total 32 PSD blocks / 33,048 svec rows, 53 eq, 44 ineq, 4,957 vars). SCS (corrected sign):
  - max_p: `solved (inaccurate - reached time_limit_secs)`, 2,626 iters/153 s, **p=0.02040933557** (cap 1/49=0.02040816327, +1.17e−6 solver overshoot), min old eig −3.54e−5, min VQ eig −2.36e−5, eq residual 1.46e−9, ineq violation 5.7e−5.
  - fixed p=1/49: `solved (inaccurate - reached time_limit_secs)`, 1,632 iters/153.4 s, **p=0.0204081632734** (within 8e−12 of 1/49), min old eig −9.36e−5, min VQ eig −8.27e−6, res_pri 5.9e−5.
  Both time-limited/inaccurate but consistent with feasibility at p=1/49.

## (3) m=11 corrected VQ SCS calibration

Lead's corrected reduced 4208-variable model (`VQ_red4208_Apsd_rowmajor.npz` hash `3d1a3a2d…`), SCS 3.4.0, eps 1e−5, max_iters 30000, time limit 200 s:

| task | status | iters | p | dual bound on p | min VQ eig | min old22 eig | res_pri | aug793 res | ineq viol |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| max_p | solved (inaccurate, time limit) | 501 | **0.02040712968** | 0.02040660030 | **−4.67e−10** | −9.08e−5 | 1.44e−3 | 6.2e−16 | 0 |
| fixed p=1/49 | solved (inaccurate, time limit) | 401 | **0.0204081632286** | — (c=0, dobj≈5.1e−7) | **−9.32e−10** | −1.89e−4 | 1.14e−3 | — | — |

Reading: p is within 1.03e−6 of the 1/49 cap and the VQ blocks are essentially PSD (min −4.7e−10). The remaining negative eigenvalue is in old blocks (`old:E_triv` −9.08e−5) from time-limited SCS inaccuracy, not in K_V. The corrected K_V constraint is satisfied at an m=11 point with p≈1/49, so **the valid VQ strengthening does not exclude m=11**. (The initial apparent drop to p≈1.7e−4 was the sign-flip artifact K_V⪯0.) The fixed p=1/49 run reaches p=0.0204081632286 (within 3.7e−11 of 1/49) with VQ min eig −9.3e−10 (K_V satisfied) and old22 min eig −1.89e−4, again time-limited/inaccurate: strong numerical evidence the p=1/49 slice at m=11 is feasible even with the corrected VQ blocks.

## (4) Sanity checks: K_V is valid, not an accidental invalid constraint

- **Proof:** K_V is the Gram matrix of the 2(1+49m) operators {H w} ∪ {V_Q w} under ⟨U,V⟩=τ(U†V); PSD needs only H=H†, V_Q=V_Q† and positivity of τ. It does **not** use V_Q≤H or H−V_Q≥0.
- **Not redundant:** summing the ten K_i gives [[m L_H², L_HV],[L_VH, L_V²]]⪰0 ⇒ L_V² ⪰ (1/m) L_VH L_H²⁻¹ L_HV; K_V gives L_V² ⪰ L_VH L_H²⁻¹ L_HV (m-times stronger). Lead-reported full K_V min eig at the old K-lift candidate was −0.042622.
- **Reduction validated:** at random x∈R^4957, full 1080×1080 K_V(x) min eig matches weighted reduced union exactly (−2837.9675, −3616.9864); weighted dim 2160 matches the realified full K; max abs sorted eig error 1.7e−5/3.7e−5 (float32 coefficients).
- **Sign/export validated:** VQ rows = −R; corrected hashes match manifest; the model's other blocks are the prior 22 (old 12 + K 10).

## Honest limitations

- All SCS results are diagnostics, time-limited and inaccurate (not certificates, no exact/rational Farkas dual).
- All m=10/m=11 runs (max_p and fixed p=1/49) are time-limited/inaccurate; minima −3.5e−5…−1.9e−4 in old blocks reflect solver inaccuracy, not certification. No exact/rational dual exists on this evidence.
- Float32 storage of VQ block coefficients limits the random-x spectrum check to ~1e−5 absolute on ~1e3 eigenvalues; min eigenvalues match.
- No claim that K_V is useless: it is a valid strengthening that cuts the old candidate; it simply does not remove the near-p=1/49 m=11 pseudo-moment in this relaxation.

## Files

| path | content |
|---|---|
| `scripts/kv_protocol_checks.py` | full K_V on explicit valid protocols (Hales m=10, random POVMs) |
| `scripts/check_vq_reduction.py` | corrected hash/sign audit; full-vs-reduced K_V spectrum at random x |
| `scripts/scs_vq_m11.py` | corrected m=11 reduced-4208 SCS driver (max_p, fixedp) |
| `scripts/build_and_scs_vq_m10.py` | builds m=10 VQ model (22+10 blocks) and runs SCS |
| `scripts/build_calibration_vq.py` | assembles `outputs/calibration_vq.json` |
| `outputs/kv_protocol_checks.json` / `.log` | explicit-protocol checks |
| `outputs/check_vq_reduction.json` / `.log` | hash/sign/reduction checks |
| `outputs/scs_vq_m11.json` / `.log` / `_x.npz` | m=11 corrected SCS receipts + candidate x |
| `outputs/vq_blocks_m10.npz` / `_meta.json` | m=10 VQ blocks (R rows) |
| `outputs/scs_vq_m10.json` / `.log` | m=10 SCS receipts |
| `outputs/calibration_vq.json` | machine-readable summary of everything |

## Reproduce

```bash
cd .../runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w12/scripts
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error kv_protocol_checks.py
$PY -B -W error check_vq_reduction.py
$PY -B -W error scs_vq_m11.py --tasks max_p --time-limit 200 --eps 1e-5
$PY -B -W error build_and_scs_vq_m10.py --m 10 --tasks max_p --time-limit 150 --eps 1e-5 --rebuild
$PY -B -W error build_calibration_vq.py
```
