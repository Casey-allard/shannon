# p2-w23 — Round-2 final independent audit (PO-1 / PO-2 refutations)

**Agent:** `p2-w23` (`pod2_vrana`, subteam `audit_kill_ledger`) · **Gate mirrored:** `2026-12-20-v7` · **Status:** `final_audit_complete`
**Verdict:** both Round-1 provisional tables are proof-level refuted; all Round-2 refutation-audit deliveries audited; no new Θ(C₇) bound claimed.

## Final counts

| Metric | Count |
|---|---:|
| Proof-level verification entries (all checks ok) | **8 / 8** |
| Distinct PO-1 refutation mechanisms independently verified | 6 |
| Distinct PO-2 refutation mechanisms independently verified | 1 |
| PO-1/PO-2 contrib submissions found | 14 |
| → verified refutations | 12 |
| → consistent refutation claim (primary witness verified) | 1 (`p2-w09`) |
| → killed stop note | 1 (`p1c-w2`) |
| → pending | 0 |
| Refutation-audit worker dirs | 33 |
| Refutation-audit submissions / complete deliverables / consistent | **32 / 32 / 32** |
| Refutation-audit dirs still in progress | 1 (`p3-w16`) |
| Round-1 candidates independently copied and re-audited under v7 | **2 / 2 failing** |
| `P2-W04-CLOSEDWALK-FCC` failed v7 checks | **4** |
| `P2-W22-MS-QUAD-47` failed v7 checks | **1** |

## 1. Gate v7 on independent copies (`copies/`)

Both Round-1 candidates were copied into `copies/P2-W04-CLOSEDWALK-FCC/` and
`copies/P2-W22-MS-QUAD-47/` and re-run through the clean-room `audit_gate_v7.py`
(and, for cross-check, the shared `checks/verify_candidate.py` v7 with `--json-out`
under this directory). Exact results:

**P2-W04-CLOSEDWALK-FCC** — fails exactly 4 co-homomorphism checks:
- `gate0.monotonicity.P3_le_Kbar_2`: 2.4369773604518072 > 2, excess **0.43697736045180724**
- `gate0.monotonicity.C4_le_Kbar_2`: 2.068510089292281 > 2, excess **0.06851008929228097**
- `gate0.monotonicity.P6_le_Kbar_3`: 3.373720863910995 > 3, excess **0.3737208639109948**
- `gate0.monotonicity.P6_le_C7`: 3.373720863910995 > 3.278602262107158, excess **0.0951186018038368**

**P2-W22-MS-QUAD-47** — fails exactly 1 check:
- `gate0.monotonicity.P6_le_Kbar_3`: φ(P6)=201/61=3.295081967213115 > 3, excess **18/61 = 0.2950819672131151**
- P6≤C7 holds with equality (q(C7)=q(P6)=61/201); P3≤Kbar_2, C4≤Kbar_2, Cbar7≤C5≤C7 all hold.

Clean-room and shared v7 failed-check sets agree; both candidates now fail the formal gate.

## 2. Independent proof-level verifications (exact arithmetic)

All entries `all_checks_ok=true` in `ROUND2_AUDIT.json → proof_level_verifications`:

- **PO-1 co-homomorphism P4 refutation** (`po1.pod1limits...`): four complement-hom maps
  P3≤Kbar_2 `[0,0,1]`, C4≤Kbar_2 `[0,0,1,1]`, P6≤Kbar_3 `[0,0,2,2,1,1]`, P6≤C7 `[0,0,4,4,2,2]`
  verified edge-preserving; own LP reproduces φ(P3)=2.4369773605, φ(C4)=2.0685100893,
  φ(P6)=3.3737208639, φ(C7)=3.2786022621; exact integer certificates
  `21^223 > 729^100` and `61^223 > 21^300` both True.
- **PO-1 C7×C7 algebraic counterexample** (`po1.p2w11...`): w=19³·51^(-2.23)=1.067528..., bracket
  `133441/125000 < w < 1067529/1000000` via 100th powers; b=(H,L,L,L,L,L,H), H=5−4w, L=2w−2 ∈ C(C7)
  (STAB max 1; edge-cover certificate); independent 10-set J with weight
  `1+4(w−1)² ≥ 1+71250481/3906250000 ≈ 1.018240123 > 1`.
- **PO-1 C7×C7 rational counterexample** (`po1.p2w06...`, also covers p2-w05/p1a-w3 variants):
  b=(27/200×5, 73/100×2); STAB max 1; exact edge-cover total 427/400 = 1.0675 < w certified by
  `(400·19³)^100 > 427^100·51^223`; independent 10-set weight 40729/40000 = 1.018225 > 1
  (excess 729/40000).
- **PO-1 swapped C7×C7 counterexample** (`po1.p2w08...`, also p1a-addcomb): b=(2(w−1)×5, 5−4w×2),
  independent 10-set J, weight 1+4(w−1)² > 1, same exact margin 71250481/3906250000.
- **PO-1 C9×C9 counterexample + six co-homomorphisms** (`po1.p1fw2...`): C9 c4=19,c5=51,
  b=(2w0/9)1∈C(C9) via edge cover and α(C9)=4 / `8^100·6859^100 < 9^100·51^223`; 18-set J in
  C9⊠C9 with weight (8/9)w0²>1 certified by `8^50·6859^100 > 9^50·51^223`; extra maps
  Kbar_2≤C4, Kbar_2≤P3, Kbar_3≤P6 verified; p2-w02 integer certificate True.
- **PO-1 C17×C17 uniform counterexample** (`po1.p2w04...`): C17 c4=19,c5=51, α(C17)=8,
  b=(1/8)1∈C(C17) using w≥17/16 certified by `(16·19³)^100 ≥ 17^100·51^223`; explicit 68-set I
  independent in C17⊠C17, weight 68/64=17/16>1.
- **PO-2 co-homomorphism refutation** (`po2.p1fw1_p1fw3...`, also p2-w22): exact Fraction KKT
  support enumeration gives q(P6)=61/201 → φ(P6)=201/61, q(Kbar_3)=1/3 → φ=3,
  q(C7)=61/201, q(C5)=3/7. Hom \bar(P6)→K3 `[0,0,1,1,2,2]` and independent 3-set `{0,2,4}`
  (Kbar_3→\bar(P6)) hold; strict excess 18/61.
- **Gate-v7 composite** (`gate_v7.both_round1_candidates_refuted`): exact expected failure sets
  confirmed on both copied candidates, clean-room and shared v7.

## 3. Submission audits

- **PO-1/PO-2 contrib:** 14 submissions: 12 verified refutations, 1 consistent refutation claim
  (`p2-w09`, primary P4 witness independently checked), 1 stopped-with-kill note (`p1c-w2`).
  Remaining 29 agent dirs have no submission (in-progress/stop).
- **Refutation-audit contrib:** 33 worker dirs, 32 complete submissions, all 32 classified
  `verified_reproduction_consistent`; every reported v7 failed-check set matches the expected
  sets (W04 four co-hom checks; MS-QUAD one P6_le_Kbar_3 check). One dir (`p3-w16`)
  had incomplete/unsubmitted work at scan time. Full table in `ROUND2_AUDIT.md` /
  `ROUND2_AUDIT.json → refutation_audit_scan`.

## 4. Files & reproduction

- [`audit_gate_v7.py`](audit_gate_v7.py) — clean-room v7 verifier (14 keys, gate0 lower bounds,
  6 monotonicity checks, exact rational margins, safe-margin screen).
- [`witness_verify.py`](witness_verify.py) — exact PO-1/PO-2 witness helpers.
- [`round2_audit.py`](round2_audit.py), [`script.py`](script.py) — audit logic and entry point.
- [`ROUND2_AUDIT.json`](ROUND2_AUDIT.json), [`ROUND2_AUDIT.md`](ROUND2_AUDIT.md), [`output.json`](output.json).
- [`copies/`](copies/), [`v7_shared_P2-W04-CLOSEDWALK-FCC.json`](v7_shared_P2-W04-CLOSEDWALK-FCC.json),
  [`v7_shared_P2-W22-MS-QUAD-47.json`](v7_shared_P2-W22-MS-QUAD-47.json).

```bash
cd runs/round2/pod2_vrana/contrib/p2-w23
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --write > output.json
```

No protected/Round-1 files modified; no commits; no `__pycache__`.
