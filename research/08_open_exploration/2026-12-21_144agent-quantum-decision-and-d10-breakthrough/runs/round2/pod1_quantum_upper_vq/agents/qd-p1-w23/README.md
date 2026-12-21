# qd-p1-w23 — Round-2 independent Gap-track auditor and evidence ledger

**Pod 1 V_Q track · Round 2 · tree `tree-a7e8c2de89848c9d` · task `task-41`**
**Write scope:** only `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w23/`.

## Status (finalize snapshot)

- **V_Q Gram localizer `K_V` independent verification: PASS.**
  - Corrected export (post sign-erratum) audit: **21/21** model files match the SHA-256 manifest
    and the corrected interface table; interface sha256 `6b2f83ff…`; VQ tail in `Apsd_rowmajor`
    equals `-R0..R9` with maxdiff **0**; all structure/reduction/equality/permutation checks pass.
  - **K_V PSD on explicit valid protocols**: m=10 Hales classical (d=1, W dim 491, 982×982 K_V,
    min eig −5.6e−15 ≈0) and **5 random non-commuting valid POVM tuples** (m∈{2,3}, d∈{2,3,4},
    random non-scalar H, protocol axioms verified; K_V min eig −1.4e−17…−2.7e−17).
  - **K_V violated at the Round-1 SCS candidate**: reconstructed `x_full = T_round1 x_red`
    (p=0.020405447160986193); union min eig over the 10 VQ blocks =
    **−0.042622297525739636**, bit-identical to Round-1 saved value; full-Apsd path agrees to
    2.2e−16. (Violation ⇒ that point is not a true protocol moment vector, not a certificate.)
- **Sign erratum recorded.** Initial ~11:11 ET export stacked VQ rows `+R` (enforced `K_V ⪯ 0`);
  found by Pod2/Pod4, fixed ~11:23 ET. Corrected hashes verified; early runs
  (`WITHDRAWN_prerratum`, Round-1 `scs_vq_probe` p≈1.70e−4) are withdrawn and NOT evidence.
  Corrected-sign SCS `scs_corrF1` (lead) gives p≈0.0204074 — **no exclusion, no certificate**;
  channel Gram probe violated at that point; **M3={H,B0,VQ}** Gram strengthening built but only
  probed (min eig −2.48e−4 at corrected candidate), no SCS solve, no claim.
- **Gap workers Round 2 (ledger):** w19 **PROVED** sharp `f(d)=⌊7d/2⌋` (matching upper bound +
  exact integer constructions/reverified exact base blocks); w18 proved scalar `K_V` consequences
  `ac≥b²`, `c≤b≤a`, strip-sum `Tr(HV_P)≤(7/2)Tr(H²)` + exact m=11 scalar obstruction; w22 proved
  CTI equivalence, Lemma 3/4 (`0≤Tr(S^bS^{b+1})≤¼Tr(H²)`), exact rational operator counterexamples;
  w21/w20 numerical/search evidence only (no feasible strip-local T>3 found). **General strip
  inequality `Tr V_{P_a}≤3` remains OPEN; no `alpha*(C7⊠²)≤10` claim.**
- **Overclaims:** none material; minor issues documented (w18 vs w21/w22 normalized w19-ray
  objective 2.01368 vs 2.32901, both <3; w19 H14 omega/chi not independently re-run; w20/w21
  README/submission absent at the 12:00:37 finalize snapshot).
- **Deliverables at latest finalize snapshot (12:05:01):** README **22/24**, submission **21/24**, both **21/24**
  (not 24/24); pending: qd-p1-w05 (submission missing), qd-p1-w06, qd-p1-w16; list in `outputs/round2_inventory.json` / report §5. No `__pycache__`/`.pyc`/
  binaries in any of 24 agent dirs; kill-list keyword scan hits are only "no git"/"no circulant"
  disclaimer phrases (no violations). Protected paths: 0 files newer than Round-2 start in all
  scanned protected dirs (mtime only; no git commands run).

## Deliverables

| file | content |
|---|---|
| `ROUND2_AUDIT_REPORT.md` | full Round-2 audit report |
| `outputs/audit.json` | machine-readable Round-2 audit ledger |
| `outputs/vq_model_audit.json` + `.log` | hash/structure/candidate/explicit-protocol evidence |
| `outputs/round2_claim_checks.json` + `.log` | independent rechecks (w19 exact bases/sum14, w22 SDP, w21 numerics) |
| `outputs/round2_inventory.json` + `.log` | 24-agent deliverables/hygiene/kill-list/protected scan |
| `scripts/audit_vq_model.py`, `audit_round2_claims.py`, `audit_round2_inventory.py`, `build_round2_audit.py`, `round2_ledger.json` | runnable audit scripts |
| `submission.json` | machine-readable seat submission |

## Reproduce

```bash
cd runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w23
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/audit_vq_model.py        # 5/5 pass
$PY -B -W error scripts/audit_round2_claims.py   # 8/8 pass
$PY -B -W error scripts/audit_round2_inventory.py
$PY -B -W error scripts/build_round2_audit.py
```
