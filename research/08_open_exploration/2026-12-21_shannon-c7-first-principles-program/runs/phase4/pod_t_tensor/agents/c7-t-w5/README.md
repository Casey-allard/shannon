# c7-t-w5 — Phase 4: audit, lower bounds, hard-candidate certificates

Phase-4 worker of Pod T (`c7-pod-t`, task-69). Writes only here; phases 0–3 read-only.
Pinned Python 3.15 (`-B -W error`, `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`);
no installs/git/network/pycache/binaries/.npy/.npz.

## Deliverables
- `OBSTRUCTION_P4.md` — full Phase-4 report (theorems, audits, errata, blocker).
- `CLAIM_LEDGER_P4.md` — updated claim ledger.
- `submission.json` — machine-readable claims/status/evidence.
- `scripts/{audit_krawczyk64.py, exact_audit_E77_9.py, audit_E77_20.py, lib_exact.py}`.
- `outputs/` evidence JSON/logs (`audit_krawczyk64_E77_9.json`, `exact_audit_E77_9.json`,
  `exact_audit_E77_20.json`, `E77_9_numeric_fullrank_point.json`, `E77_20_xstar.json`, logs).

## Headline results
1. **New all-`T` lower bound (support-size threshold):** independent MILP shows minimum
   coordinate-blocking set of the 35 four-subsets W has size **7** in both the 56 P3-offdiag
   and 70 F357-offdiag universes.  Hence every sound P3/77 fitting tensor with **≤6 nonzero
   off-diagonal triples (support ≤13)** is coordinate-sealed: `Q(T)>=4` for **all** tensors on
   that support with nonzero diagonal (coordinate projection onto an unblocked W, any field).
2. **E77_9 and E77_20 hard 77 escape certificates accepted (exact rational audit):**
   - E77_9: support index 9, 33 offdiag, nnz 40, ranks (7,7,7), escape-free; numeric
     maps-only Jacobian rank 64 (smallest sv 0.01037); our independent binary64 Krawczyk
     reproduced w3 margin 9.5471e-11; our **exact-rational Fraction interval audit** gives
     inclusion on all 64 equations, 64 free/20 fixed, exact margin **9.5567914e-11** → ACCEPT.
     `Q(T)>=4` computer-assisted exact; maps-only rank 64 ⇒ generic `Q>=4` on Zariski-open
     dense subset of the 40-dim support stratum.
   - E77_20: support index 20, 34 offdiag, nnz 41, ranks (7,7,6), escape-free; numeric
     full-rank solution reproduced (seed65, res 6.26e-16, rank64); our exact-rational audit
     gives inclusion all 64 equations, exact margin **9.9893508e-11** → ACCEPT; `Q(T)>=4`
     exact, maps-only rank64 ⇒ generic `Q>=4` on the 41-dim support stratum.
   - PodV `c7-v-w1`/w1 exact audits independently accepted both.
3. **Hard-screen status:** w3 p4_screen_all (34 candidates) had 9 exact P3 (rec0/1 coordinate,
   rec2/3/4 block A=B, rec5/7/12/14 coordinate); 25 numeric-only then.  After repairs:
   O34 F357/F367 accepted via Pod-V-audited repaired 40×40 Krawczyk; O34 **F567 remains
   numeric-only** (general maps numeric max rank 59 in our/w1 searches; symmetric 37–39;
   no rank40).  Still numeric-only: hard P3 rec6,8,9,10,11,13,15; E77 0,2,6,7,8,10,11,13,16,
   17,24,28,30; O34 F567.  w3 p4_screen_all.json is stale for E77_9/E77_20 (says false before
   Krawczyk64).
4. **w2 audit:** complete coordinate screen of 26 hard candidates — only P3rec0 (W=[1,3,4,6])
   and P3rec1 (W=[1,3,5,6]) have coordinate certificates (2/26); other 24 none.  Block scan
   partial (P3 rec0,1,2,3,6 no A=B/random-AB); LS residuals tiny.  w3 p4_screen_all has the
   remaining exact P3 statuses (9 exact P3 total).
5. **w4 audit:** 420-candidate D4-failure screen 0 flagged >1e-11 (rms min 2.6e-17, median
   4.2e-15, max 4.5e-12); new 30+30 coordinate-blocking P3/77 supports all ranks (7,7,7),
   escape-free; block certs 29/30 P3 and 30/30 77; new hard candidate
   `coordblock_p3_23_ones` (7 offdiag, no coord/block cert, ranks (7,7,7), D4 rms 3.44e-16);
   rank-count erratum corrected (10 `(7,6,7)` + 2 `(7,7,6)` =12); Rényi entropies fail M1
   (increasing under restriction); Koszul LBs border-rank only (do not lower-bound Q~).
6. **Errata reconciled:** 36×36 O34 Krawczyk withdrawn, repaired 40×40 valid F357/F367 only;
   containment tangent-only retracted (maps-only rank64 valid); "combined rank64" wording
   invalid; hard-screen "exact per log" maps not persisted → reported-unverified; w4 rank-count
   slip fixed; border-rank LBs not subrank bounds; F567 O34 numeric-only.

## Reproduce
```bash
cd runs/phase4/pod_t_tensor/agents/c7-t-w5
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/audit_krawczyk64.py > outputs/audit_krawczyk64.log 2>&1
$PY -B -W error scripts/exact_audit_E77_9.py > outputs/exact_audit_E77_9.log 2>&1
$PY -B -W error scripts/audit_E77_20.py > outputs/audit_E77_20.log 2>&1
```
