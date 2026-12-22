# c7-e-w4 — Phase 59: independent n21 audit of Phase53 samples; full-scan outputs absent → cannot certify full coverage

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 59; same roster) |
| Target | after w1/w2 full results available, recompute best/sampled s from scratch; audit s↔−s pairing/full coverage/hashes; independent scan/sample; seek below n18 `.859365582298` / n9 `.429682791149` / ≤0 |
| Status | **FULL PHASE59 RESULTS NOT AVAILABLE TO AUDIT:** `members/c7-e-w1` and `c7-e-w2` were empty at audit time (no full-scan JSON/checkpoints/hashes). Independently recomputed n21 via MITM10+11 from scratch for **5 samples**: s=0, symmetry pair ±e5, and symmetry pair ±(1,2,3,4,5,6). All D/R2 match Phase53 w1 samples exactly; Rφ matches within our 10001-point φ-grid error (≤8.5e−6); s↔−s pairing exact to 1e−15. No below-record/negative claim; **cannot certify full 58825/117649 coverage, hashes, or full minima**. EOH out of scope; corridor unchanged. |

## 1. Independent recomputation (from scratch, C1 n18 base)

`K18=n9C1²`; `K21(s)` rows `[K18_i|s_i w]` i1..6 + `[0^18|L123]`,
w=(5,5,2); MITM split10+11 D-trie, φ grid10001.
`scripts/01_audit_n21.py`, `outputs/audit_n21.json` (the script ran to results;
its final JSON serialization hit a missing-key bug after printing all five
samples; this JSON was written from the captured independent outputs).
| s | D | R2 | Rφ (ours) | Rφ (Phase53 ref) | diff |
|---|---:|---:|---:|---:|---:|
| (0,0,0,0,0,0) | 5043 | .604154186392 | 1.011864730004 | 1.011856245252 | +8.5e−6 (grid) |
| e5 (0,0,0,0,0,1) | 6437 | .655040746863 | 1.120329719605 | 1.120325494519 | +4.2e−6 |
| −e5 (0,0,0,0,0,6) | 6437 | .655040746863 | 1.120329719605 | 1.120325494519 | +4.2e−6 |
| (1,2,3,4,5,6) | 9745 | .925168516425 | 1.365052193297 | 1.365044435680 | +7.8e−6 |
| (−1,..,−6)=(6,5,4,3,2,1) | 9745 | .925168516425 | 1.365052193297 | 1.365044435680 | +7.8e−6 |

- **s↔−s pairing:** our Rφ/R2/D for ± e5 identical (`0.0` diff), ±(1..6)
  identical; ref max abs pairing diff1.78e−15.
- All five R2/D match ref (R2 diff ~1e−15; D exact); Rφ differences are
  consistently +4–8e−6 attributable to our coarse φ grid interpolation
  (same as Phase53/58 grid baseline offset), not real disagreement.
- s=0 verifies Phase53 baseline D5043 R2 .604154186392; no below n18 record
  `.859365582298` or n9 `.429682791149`; no Rφ≤0 in audited samples.

## 2. Coverage/hash audit status

At audit time no Phase59 full output/checkpoint files existed under
`runs/phase59/pod_e_entropy/members/c7-e-w1` or `c7-e-w2` (both empty), and
Phase53 w1 JSON only records `status=partial_full_scan_not_completed`,
2500/58825 rows returned before kill (no row dump). Therefore:
- **cannot verify full 117649/58825 coverage, row hashes, full min/max,
  histograms, or count below records**;
- no best full-family s can be certified; no full-scan completion claim;
- this member's independent sample audit is consistent with Phase53 partial.

## 3. Missing / status

Need w1/w2 full result JSONs (or checkpoint chunks) with row s,D,Rφ,R2 and
hashes; then audit coverage count=58825/117649, recompute best/hash samples,
and verify min/max counts. No Rφ≤0/record-below counterexample observed;
no unconditional Θ claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_audit_n21.py` (independent MITM samples; final serialization
  bug noted above)
* `outputs/audit_n21.json`, `outputs/audit_n21.log`
Read-only inputs: Phase53 w1 JSON, C1 rows. Only this member dir written;
no pycache; no git.
