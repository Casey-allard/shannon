# c7-e-w1 — Phase 53: n21 F7^6 shear setup/verification and partial canonical scan (2500/58825)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 53 (`task-227`) |
| Target | Locate n18 n9C1² rows and F7^6 shear construction to n21; adapt efficient exact Phase52 evaluator/parallel; full117649 or canonical58825 systematic scan; verify s=0 n21 record Rphi1.011856245252,D5043,R2.604154186392; seek below record/n9/≤0; report best s/D/Rphi/R2/count/range/timing |
| Status | **PARTIAL: baseline/construction/hitting/symmetry fully verified; full canonical scan NOT completed.** Baseline s=0 verified exactly: D5043, R2 `.604154186392`, Rphi **`1.011856245252`**, RJ `.486510357364`, Rfull `−.013037673952`; K18 D1681,Rphi `.859365582298`. Brute hitting K18 all117648 and K21base all823542 true. 5 symmetry samples confirm s↔−s invariance (max diff1.8e−15), canonical count **58825**. Parallel scan returned **2500/58825 canonical rows (4.25%; ~2.13% of all117649) in38.1s**, then was killed for finalization; best Rphi seen remains baseline s=0 `1.011856245252`; best R2 seen `.539781145691053` (s not captured); observed D sample range5043–9745; no below-record/n9/≤0 seen in covered rows. Full best s/range/hist not obtained; no proof; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase52.md](README_phase52.md), [README_phase51.md](README_phase51.md).
Natural logs.

---

## 0. Verified construction and baseline

- **K18 = K9C1⊕K9C1** (block diag of K9 rows in two 9-coordinate blocks):
  D **1681**, R2 `.522902975303`, **Rphi `.859365582298268`**.
- **F7^6 shear to n21:** K21(s) rows i=0..5 `[K18_row_i | s_i·w]`,
  row7 `[0^18 | L]`, L=(1,2,3), v=(1,1,6), w=3^{-1}v=(5,5,2),
  s∈F7^6 (117649 shears). D21(s) built from K18 syndrome groups:
  syndrome0 with d3'=0; syndrome−s with d3'=v; syndrome+s with d3'=−v.
  K18=K9⊕K9 syndrome groups are cartesian products of D9 groups
  (343 groups, sizes39–58, kernel41); D21 size =41² + |G(−s_a)||G(−s_b)|
  +|G(s_a)||G(s_b)|, baseline 1681+2·1681=5043. No 3^18 enumeration.
- **s=0 K21 product K18⊕L3:** D **5043**, **R2 `.604154186391611`**,
  **Rphi `1.011856245253`**, RJ `.486510357364`, Rfull
  `−.013037673952462`. Verified both by `trie21.trie_eval` and by
  independent optimized DP (agreement ≤1e−13). Matches target
  `.604154186392` / `1.011856245252` /D5043.
- **Rank7/hitting823542:** K18 verified brute hitting all `7^6−1=117648`
  nonzero coefficient words true; K21base brute all `7^7−1=823542` true.
  For any shear s, coefficient (a∈F7^6,t∈F7): t=0,a≠0 first18 word
  a·K18 hits; a=0,t≠0 last3 t·L hits; a≠0 any t first18 hits; rank7
  because top6 rows K18 independent on first18 and last row `[0|L]`
  independent. Thus all shears structurally rank7/hitting823542.
- **s↔−s symmetry:** negating all offsets maps D21(s)↔D21(−s), weights
  invariant, trie collision sequence invariant. Five sample pairs
  (including random/generic) gave Rphi/R2 equal to ≤`1.78e−15` and equal
  D sizes. Canonical count `1+(117649−1)/2 = 58825`.

---

## 1. Partial scan coverage (honest)

Script `scripts/n21_shear_scan.py` builds optimized exact prefix DP
(int64 prefix codes, unique-C φ cache), 8-process Pool (chunk500), canonical
s<s↔−s. Baseline setup/checks wall<2s; D9 groups build `.14s`.

- Parallel scan progress: **5 chunks ×500 =2500 canonical rows** returned
  at wall **38.1s** after scan start. Job was **killed at FINAL SOON**
  before completing remaining canonical shears; output JSON is therefore
  marked `status: partial_full_scan_not_completed`.
- **Coverage:** 2500/58825 canonical = **4.25%** (~2.13% of all117649
  shears). Not full; no claim about unscanned shears.
- **Best Rphi seen:** baseline s=(0,0,0,0,0,0), **`1.0118562452519053`**;
  no scanned row below it. **Best R2 seen in partial:** `.539781145691053`
  (s not captured because job killed before aggregation/writing; only
  progress summary value available).
- **Observed D:** baseline5043; sampled/training shears gave D up to9745
  and others5289–8409; partial observed D sample range **5043–9745**
  (not a full-family D range).
- **Below-target counts in covered rows:** below n18 record
  `.859365582298`:0; below n9 `.429682791149`:0; Rphi≤0:0; R2≤0:0.
- **Timing:** 2500 rows/38.1s ≈15.2ms per row wall on8 workers; projected
  full58825 ≈900s (~14–15min); this is why full scan was not finished
  before finalization. Full best s/Rphi/R2 range/histogram for all58825
  were **not obtained**.

---

## 2. Artifacts / what is not done

- `scripts/n21_shear_scan.py`: construction, baseline trie21/optimized
  checks, brute hitting K18/K21base, symmetry samples, canonical list
 58825, 8-process parallel scan (would finish if run longer / allowed).
- `outputs/n21_shear_scan.json`: K18/K21base values, hitting/symmetry
  checks, partial scan coverage/best seen/D observations, status partial.
- Uses copied `trie21.py`, `phi_collision.py`, `entropy_lib.py`.
- **Not completed:** remaining canonical shears; exact full best s/D/Rphi/
  R2 ranges/histogram; order variants/twists; no proof; no below-n18-
  record/n9; no Rphi≤0/R2≤0; no unconditional Theta claim; EOH out of scope.

---

## 3. Handoff to lead

- Baseline verified exactly: K18 D1681,Rphi `.859365582298268`; K21 s=0
  D5043,R2 `.604154186392`,Rphi **`1.011856245252`**,RJ `.486510357364`,
  Rfull `−.013037673952`; brute hitting K18/K21base true; structural proof
  all shears rank7/hitting823542.
- Symmetry s↔−s verified (5 sample pairs, diff≤1.8e−15); canonical count
  58825.
- **Partial only:** 2500/58825 canonical rows (~2.13% all shears) in38.1s
  before kill; best Rphi seen baseline `1.011856245252` at s=0; best R2
  seen `.539781145691053` (s not captured); observed D5043–9745; zero
  below-record/below-n9/≤0 in covered rows. Full scan/best s/full range/
  histogram NOT obtained. No proof; no unconditional Theta claim.
