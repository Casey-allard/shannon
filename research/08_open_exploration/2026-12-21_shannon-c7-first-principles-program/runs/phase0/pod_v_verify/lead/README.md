# c7-pod-v — Pod V lead: independent adversarial verification and synthesis

**Campaign:** `2026-12-21_shannon-c7-first-principles-program`
**Pod:** `pod_v_verify`; **lead:** `c7-pod-v`; **workers:** `c7-v-w1` … `c7-v-w5` (6 total)
**Timeline:** tree-6be26c8968d658d3 · **Shared task:** task-51 (`solve-pod-v`)
**Write scope:** `runs/phase0/pod_v_verify/**` only. Other pods read-only; no git/installs/protected paths/pycache.

## What this directory contains

| Path | Purpose |
| :--- | :--- |
| `scripts/pod_v_harness.py` | Lead exact calibration harness: stdlib Fraction/int re-derivation of alpha(C5)=2, alpha(C7)=3, alpha(C7bar)=2, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7, C5^2 code 5, C5^4 nonlinear keyed-flat code 25, G27 alpha=6/omega=3/rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta(G27); 200-bit exact brackets for sqrt5 and vartheta(C7) (root of x^3+7x^2-49x+49 in (3,4)); W32.3 window; self-tested candidate screen `classify_upper_candidate`. |
| `scripts/check_pod_l_constants.py` | Exact audit of Pod L constants: cubic irreducibility (no rational root), discriminant 153664, three isolated real roots (-11.5918, 1.2741, 3.31767), non-Perron Galois conjugate modulus >11>theta, floor(theta^d) d<=10 = 3,11,36,121,401,1333,4424,14677,48696,161557, theta^d irrational. |
| `scripts/check_msquad47.py` | Exact refutation of MS-QUAD-47 `phi_{4/7}` on strong-product submultiplicativity: q(C5)=3/7, q(C7)=61/201, q(C7bar)=61/140, q(C5[Kbar2])=1/4 (exhaustive 1023-support Fraction KKT, 0 singular), phi(C5[Kbar2])=4, 20-point independent set in G boxtimes G gives phi(G^2)>=20>16=phi(G)^2. |
| `scripts/archive_fts.py` | Read-only SQLite FTS5 prior-art recall (same index as repo `scripts/archive_search.py`, which hard-codes `/home/callard/shannon` and cannot run here). |
| `scripts/build_ledger.py` | Assembles `../../CLAIM_LEDGER.json/.md` from curated `CLAIM_ENTRIES.json` + five worker submissions. |
| `scripts/build_report.py` | Generates `../../ROSTER.json`, `../../POD_REPORT.json/.md`. |
| `CLAIM_ENTRIES.json` | Lead-curated entries: calibration anchor, Pod E constants, dissociated-code prior art, T_cover, MS-QUAD-47 exact refutation, and per-pod headline syntheses with law status + minimal proof obligation/obstruction. |
| `outputs/calibration_receipt.json` | Lead harness receipt (`ALL_EXACT_SELFTESTS_PASSED`). |
| `outputs/pod_l_constants_audit.json` | Exact Pod L structural constant audit (`PASS`). |
| `outputs/msquad47_counterexample.json` | Exact MS-QUAD-47 L3 counterexample receipt. |
| `outputs/prior_art_scan.txt`, `outputs/prior_art_scan_gp.txt` | FTS prior-art receipts (`G_p` novelty check included). |
| `outputs/weighted_c5_reduction_audit.md` / `.json` | Program-level correction receipt (PV-CORR-WC5-01): weighted-C5 -> Theta(C7) implication is reversed/not established; exact primary Step-19/21 source lines. |

## Reproduce

From this directory (`.../runs/phase0/pod_v_verify/lead`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/pod_v_harness.py > outputs/calibration_receipt.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/check_pod_l_constants.py > outputs/pod_l_constants_audit.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/check_msquad47.py > outputs/msquad47_counterexample.json
```

From `pod_v_verify/`: run `lead/scripts/build_ledger.py` then `lead/scripts/build_report.py` under the same pinned interpreter.

## Headline verdict

No complete solution was produced in phase 0; the corridor `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954` is unchanged. The final ledger has 100 entries (0 solution claims). It also records the programme-level correction **PV-CORR-WC5-01**: the inherited weighted-C5 strict-gap => Theta(C7)<theta implication is reversed/not established; Pod S S0 and Pod E's weighted-C5 track are relabelled not-a-proof-route, while TRMI/EOH C1 candidates are unaffected. Live conditional fragments: G_p (new Schatten-p block relaxation), Theta_box (box-secant capacity closure + power-law obligation), F_2 (Lasserre-2 tensor-power closure), Q~ on sound pattern-fitting tensors (only unsealed functional), VBP/L* (equality-branch architecture), plus entropy EOH/TRMI candidates. The weighted-C5 S0 'reduction' is NOT a proof route for C7 (PV-CORR-WC5-01). See `../VERIFICATION.md`, `../CLAIM_LEDGER.md`, `../POD_REPORT.md`.
