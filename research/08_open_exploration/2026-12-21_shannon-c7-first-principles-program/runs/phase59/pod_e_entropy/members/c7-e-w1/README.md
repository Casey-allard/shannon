# c7-e-w1 — Phase 59: COMPLETE full F7^6 Base1 n21 scan (58,825 canonical / all117,649 shears)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 59 (`task-236`) |
| Target | COMPLETE full Base1 n18 n9C1² F7^6 shear scan to n21; exact Rphi/R2/D-trie for all117,649 shears via s↔−s canonical58,825; verify s=0; full min/max/best s/D/Rphi/R2/hist/count below n18 `.859365582298`/n9 `.429682791149`/≤0; NO PARTIAL |
| Status | **COMPLETE — ALL 58,825 canonical rows (= ALL117,649 shears by exact s↔−s symmetry), verified unique and exactly matching the canonical set. Global min Rphi = baseline s=0 `1.0118562452516464`, D5043, R2 `.604154186391364`. No shear below s0; no row below n18 record `.859365582298` or n9 `.429682791149`; zero Rphi≤0, zero R2≤0. Rphi range `.1.0118562452516464–1.4695540215336331`; R2 min `.5397811456906769` at s=(1,2,5,0,0,0),D5945; D range4723–9873,268 distinct. Full rows/checksums/coverage proof below. No unconditional Theta claim** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase58.md](README_phase58.md), [README_phase53.md](README_phase53.md).
Natural logs.

---

## 0. Final full-scan results (EXACT, COMPLETE)

- **Count:** 58,825 canonical rows = s=0 plus one representative of each
  nonzero pair {s,−s}; symmetry maps s↔−s to equal Rphi/R2/RJ/Rfull/D
  (proved by negating all offsets; Phase53 verified5 pairs max diff1.8e−15;
  C++ canonical coverage verified below). Full family count
  `1+2*(58825−1)=117,649`.
- **D range:** **4723–9873**, **268 distinct D values** (exactly matches
  independent Phase53/59 D enumeration).
- **Rphi range:** **min `1.0118562452516464`** at **s=(0,0,0,0,0,0)**;
  **max `1.4695540215336331`**.
- **R2 range:** min **`.5397811456906769`** at
  **s=(1,2,5,0,0,0)**, D5945, Rphi `1.0980035482345922`,
  RJ `.4022549251178411`, Rfull `−.17562828389489438`;
  max `1.088406851537826`.
- **RJ range:** `.3928066256408762–.7820151987522097`.
- **Rfull range:** `−.6293552113296159–−.0130376739526623`.
- **Counts vs thresholds:** below n18 record `.859365582298`: **0**;
  below n9 `.429682791149`: **0**; Rphi≤0: **0**; R2≤0: **0**; below
  baseline `1.0118562452516464`: **0**. **No shear beats s0; no lower
  Rphi; only s0 attains the minimum** (all other canonical rows >
  baseline).
- **Histogram Rphi (canonical rows):**
  `[1.0,1.1):21`, `[1.1,1.2):3714`, `[1.2,1.3):23268`,
  `[1.3,1.5):31822`; none below1.0 or ≥1.5. Sum=58,825.
- **Bottom rows:** s0 `1.0118562452516464`; then s=(3,5,1,0,0,0)
  `1.059784213047266`; s=(0,0,0,3,5,1) same; s=(0,0,0,2,0,0)
  `1.065573791656612`; s=(2,0,0,0,0,0) same; etc. Full `bottom10` in JSON.
- **Conclusion:** The Base1 F7^6 shear family does **not** lower Rphi
  below s0 product; all shears are ≥ baseline; no below-n18-record
  (`0.859365582298`) or n9 or nonpositive; nothing reaches the global n18
  record. Earlier Phase53 partial s=(0,0,0,0,0,1)/(0,0,0,0,0,2) etc
  values consistent; full best-R2 s now identified as (1,2,5,0,0,0).

---

## 1. Baseline verification and accuracy

- Python exact (Phase53 independent optimized DP/trie):
  s=0 D5043, **Rphi `.1.0118562452519155`**, R2 `.6041541863916184`,
  RJ `.4865103573639282`, Rfull `−.013037673952461581`.
- C++ full-scan s=0 row: **D5043**, Rphi `1.0118562452516464`,
  R2 `.604154186391364`, RJ `.48651035736396064`,
  Rfull `−.01303767395266231`; difference from Python exact:
  Rphi `−2.69e−13`, R2 `−2.54e−13`, RJ `+3.2e−14`, Rfull `−2.0e−13`.
  This is double-precision/φ-cache (C rounded12 decimals) agreement
  ~3e−13; ordering/minima unaffected. Best-R2 C++ `.5397811456906769`
  agrees Phase53 partial `.5397811456910526` to3.8e−13.
- K18 baseline (verified Phase53/Python): D1681, Rphi
  `.859365582298268`, R2 `.522902975303`. K18 rank6 hitting117648;
  K21base rank7 hitting823542 brute true; structural proof all shears
  rank7/hitting823542 (K18 hitting covers a≠0; line covers a=0,t≠0;
  rank top6 independent + line row independent).
- K15/old records irrelevant to this base; n18 record stays
  `.859365582298`.

---

## 2. Coverage proof and checksums

**Coverage verification (Python set check on final rows):**
- Rows: 58,825; unique s tuples: 58,825.
- Expected canonical set `{s: s=0 or s <lex −s}` from all `7^6=117,649`
  tuples: size 58,825. `missing=0, extra=0` — the rows are **exactly**
  the canonical set, no duplicates, none omitted.
- All nonzero canonical s have noncanonical −s; canonical∩negative set
  only {s=0}; full count =1+2·58,824=117,649. s↔−s values equal by exact
  offset-negation symmetry (Phase53 sample verification diff≤1.8e−15).
- Per-chunk CSV files persisted: `outputs/cpp_chunks/chunk_0..7.csv`
  each exactly7,353 rows (chunk7 7,354); {sum} =58,825. This round did
  NOT stop early; run completed successfully (`ALL_DONE fail=0`,
  per-chunk DONE processed=7,353/7,354, rate ~79–81 rows/s per process).

**SHA-256:**
```
8ce28bce179a03fd3ef177b50ca674dd09570217b48675994c56e43f327f3b1a  outputs/n21_shear_scan.json
37b20605832f1c77369589303c378c6fed3c0cc401ad832b626d471ad5c9d388  outputs/cpp_chunks/chunk_0.csv
07ca02df137a3ed64ee7a5bf62d6564736f1f8d560bfe22d563b3585597c0e54  outputs/cpp_chunks/chunk_1.csv
5b94bccb906dca513883491ab03fe5744f145f95ec9bd3447c6fbbbdd7857e71  outputs/cpp_chunks/chunk_2.csv
bcd87e360ba1c713a2bcac09e36ab4b2db35dd925b46fbe28c21472f0c4b5f05  outputs/cpp_chunks/chunk_3.csv
88d18240a6936d4d2f513decc1988651f4b1f820d367db6e081a65c5c2e98d26  outputs/cpp_chunks/chunk_4.csv
51d1d71a3bca7e0bd24abf91dec7aa079d6b0005628f306aa78ff4357dbcf686  outputs/cpp_chunks/chunk_5.csv
48ecde8f73dc56adc63c3f7af03cbf8a82621d34c71e1d98171259eff5286fea  outputs/cpp_chunks/chunk_6.csv
67e84258e27a243c545590342d1dcbf82a0640f0ef40f85ab4c9805865dd2da5  outputs/cpp_chunks/chunk_7.csv
4a077b56b6ca90339ba938f3de5d227f7fce28a5311b9ad027dff984c64efff3  scripts/n21_scan_fast.cpp
```

---

## 3. Method / timing / artifacts

- Starting Python Phase53 evaluator was too slow (~15min projected; 2500
  rows/38s with8 workers under CPU contention). Rewritten in optimized
  C++ (`scripts/n21_scan_fast.cpp`): D9 syndrome groups precomputed
  (343 groups, sizes39–64, kernel41); D21(s) built by cartesian products
  for three branches (kernel×kernel last3=0; neg-syndrome last3=v;
  pos-syndrome last3=−v); trie DP over group indices with three symbols
  per parent (O(D) per coordinate, no sorting); exact φ two-level m=1..7,k
  with cache rounded to1e−12; 21 levels all processed (including
  deterministic last3).
- **Timing:** 8 C++ chunk processes ran concurrently; per-chunk wall
  **90.47–93.69 s**, total wall ≈**100 s** for all58,825 canonical
  evaluations (~590 rows/s aggregate). Binary was compiled in the member
  directory for the run and **removed after completion** (ELF hygiene);
  source and all chunk CSVs/checksums remain. No pycache/network/installs/
  git; writes only member directory; checkpoints `outputs/progress_n21.json`
  updated.
- Artifacts:
  - `outputs/n21_shear_scan.json` (5.4 MB): metadata, baseline Python/C++
    comparisons, full58,825 rows (`s0..s5,D,R2,R_phi,R_J,R_full`), full
    min/max/best/D-distinct/histogram/counts/timing, bottom10, checksum
    reference.
  - `outputs/cpp_chunks/chunk_0..7.csv`: persisted raw rows (CSV).
  - `outputs/cpp_chunks/log_0..7.txt`: per-chunk completion logs.
  - `scripts/n21_scan_fast.cpp`: C++ evaluator source (compiled binary
    removed).
  - `scripts/n21_shear_scan.py`: Phase53 Python setup/baseline/symmetry
    verification code retained.
  - `scripts/trie21.py`, `phi_collision.py`, `entropy_lib.py`.
- **Limits:** this is the complete Base1 F7^6 shear family only; no
  Base2/other n18 bases, no order variants/local search beyond family;
  no proof; no Rphi≤0; corridor unchanged; no unconditional Theta claim;
  EOH out of scope.

---

## 4. Handoff to lead

- **FULL COMPLETE**: all58,825 canonical rows=Rphi/R2/RJ/Rfull/D for
  all117,649 shears via exact s↔−s symmetry; canonical set verified
  exactly (missing0/extra0/unique58825); chunks persisted; no partial.
- s=0 verified D5043, Rphi `1.0118562452516464`, R2
  `.604154186391364`, RJ `.486510357363961`, Rfull
  `−.013037673952662` (Python exact agreement~3e−13).
- **Full Rphi min =1.0118562452516464 at s=0 (global minimum); max
  1.4695540215336331.** R2 min `.5397811456906769` at
  s=(1,2,5,0,0,0),D5945,Rphi1.0980035482345922,RJ.4022549251178411,
  Rfull−.175628283894894. D range4723–9873,268 distinct.
- Histogram: [1.0,1.1):21,[1.1,1.2):3714,[1.2,1.3):23268,
  [1.3,1.5):31822. **Zero** rows below n18 record `.859365582298` or n9
  `.429682791149`; zero Rphi≤0/R2≤0/below baseline. No shear improves
  s0; no below-record counterexample.
- Timing8 C++ chunks concurrent ~90–94s each,total~100s; SHA-256
  `8ce28bce...f3b1a` for final output. No proof; no unconditional Theta
  claim.
