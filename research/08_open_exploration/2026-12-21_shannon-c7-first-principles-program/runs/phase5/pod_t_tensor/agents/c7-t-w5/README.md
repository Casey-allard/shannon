# c7-t-w5 — Phase 5: audit, exact certificates, threshold/obstruction

Phase-5 worker of Pod T (`c7-pod-t`, task-76). Writes only here; phases 0–4 read-only.
Pinned Python 3.15 `-B -W error`, `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`;
no installs/git/network/pycache/binaries/.npy/.npz.

## Deliverables
- `OBSTRUCTION_P5.md` — full Phase-5 audit/obstruction report.
- `CLAIM_LEDGER_P5.md` — claim ledger.
- `submission.json` — machine-readable status/evidence.
- `scripts/{audit_w2_all_phase5.py, audit_w2_phase5.py, exact_audit_E77_17.py, lib_exact.py}`.
- `outputs/` JSON/log evidence.

## Headline results
1. **w2 Phase-5 exact certificates audited: 11/11 exact over Q** — P3rec6,8,10,11,13,15,
   E77_2, coordblock_p3_23_ones, P3rec9, E77_7, E77_17 (A=B or partial A=B block partitions).
   Hence **all 7 hard P3 now sealed**; hard 77 sealed E77_2,7,8,9,17,20,30. Remaining
   certificate-less set (9): E77_0,6,10,11,13,16,24,28, F567 O34_allones. No Q(T)=3/Q~<theta.
2. **E77_17 Krawczyk64 exact-rational audit ACCEPTED** (`outputs/exact_audit_E77_17.json`):
   support index17, 32 offdiag, nnz37, ranks (7,7,7), escape-free; exact full J rank mod two
   primes [64,64]; exact-rational Fraction interval Krawczyk inclusion on all 64 equations
   (64 free/20 fixed) at radius 1/1e8 with exact min margin `7.396319396551111e-09` → Q>=4
   exact; maps-only rank64 ⇒ generic Q>=4 on its 39-dim support stratum.  (Also matches w2's
   independent exact block certificate.)
3. **Support-size threshold (all-T):** min coordinate-blocking set =7 in P3 and F357 offdiag;
   every tensor with ≤6 nonzero off-diagonal triples (support ≤13) is coordinate-sealed ⇒
   Q(T)≥4 for all T on that support with nonzero diagonal (any field; sharp at O7).  Attempts
   to extend to 7 offdiag: fixed block ansatz fails for random coefficients on P3 idx25/28, but
   deeper numeric D4 solves still succeed; no all-T proof beyond ≤6.  All-T Q>=4 for size-21
   slice strata over F2 exhaustively (min rank4 of 2^14 cyclic-tridiagonal matrices).
4. **Audit of w4 Phase-5 flags:** extend_screen flagged alg_p3_2_prod_linear (7.9e-6),
   alg_p3_2_poly_ijk (3.3e-7), alg_p3_3_prod_linear (1.04e-8); our deeper solves find
   residuals 6.6e-17 / 1.1e-15 / 5.2e-16 / 1.7e-16 → shallow-optimization false alarms, not
   D4 failures/Q=3 candidates.  enum_blocking7_escapefree still running at finalisation.
5. **Hard status:** F567 O34 numeric-only (general maps max numeric rank 58–59, no rank64;
   symmetric 37–39).  w3 Phase-5 only new rank64 was E77_17; other candidates remain numeric
   ranks 51–60.  w1 search numeric only; E77_2 own Krawczyk failed but w2 exact cert proves it.
6. **Errata reconciled:** w2 phase-4 "exhaustive block scan" invalid (bug, retracted);
   original 36×36 O34 Krawczyk withdrawn; repaired 40×40 F357/F367 only; containment tangent-only
   retracted; combined-rank wording invalid; hard-screen exact-per-log unverified; Koszul/border
   LBs not subrank bounds; rank-count slip fixed; F567 O34 numeric-only.

Reproduce:
```bash
cd runs/phase5/pod_t_tensor/agents/c7-t-w5
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/audit_w2_all_phase5.py > outputs/audit_w2_all_phase5.log 2>&1
$PY -B -W error scripts/exact_audit_E77_17.py > outputs/exact_audit_E77_17.log 2>&1
```
