# Pod 6 pre-sync adversarial findings and recommendations

Owner: `pod6-redteam` (task-6). Scope: frozen gate `checks/verify_candidate.py`, Buckets 1–28 duplicate audit,
d=1..7 kill/audit scripts, evidence rules. No Θ(C₇) candidate is declared here. Full evidence lives in
`p6-w01/` … `p6-w23/` (each has `submission.json`, runnable script, exact `output.json`, `README.md`)
and the lead's `pod6-redteam/` (two runnable scripts + outputs).

## 0. Gate version history (changed five times mid-flight; v5 is FINAL)
The verifier was patched by the root while Pod 6 audited it. All worker probes in `p6-w01..w23` were
executed against **v1** (the gate shipped with COMMON_BRIEF at Round-1 start) and record v1 hashes.
Their v1 findings are historical/prepatch; the lead re-ran its own audit against **v5** and records v5
verdicts. At hard sync **every** candidate must be rerun fresh against v5; all old `gate_result.json`
records are stale.

| version | sha256 (verify_candidate.py) | selftest | change |
|---|---|---|---|
| v1 | `d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539` | 8/8 | original nine-key Species-2 gate; raw float strict bounds |
| v2 | `9fe528bf202ba58158b5f914d065b560dbd6f5c22d287c575e637e276d1f3961` | 9/9 | `STRICT_MARGIN = 1e-9` on both Gate-3 strict inequalities |
| v3 | `a179bd4c02fb57930ba647a4b6cf6a4df850582306cbd3966ce4510acad86589` | 10/10 | gate0 lower bounds: C5_sq≥5, C7≥3.258840066218353, C7_sq≥10, C7_x_Cbar7≥7 |
| v4 | `18030cef1e1c5c53b0dd76c942454caad5a37f341281de13c3df25f638e78a8a` | 13/13 | requires P3,C4,P6 keys with α anchors P3≥2, C4≥2, P6≥3 |
| **v5 FINAL** | `cbd50cc967643b5dd8b4ec091935e6dd594942cd99ebfb6f2b07ddc01093fd0e` | **15/15** | additionally requires C9, Pet keys with α≥4 → 14 required Species-2 keys |

v5 Species-2 key set (verified from source): `Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9, Pet, C5, C7, Cbar7,
C5_sq, C7_sq, C7_x_Cbar7`. Gate0 anchors: C5_sq≥5−1e-12, C7≥3.258840066218353−1e-12, C7_sq≥10−1e-12,
C7_x_Cbar7≥7−1e-12, P3≥2−1e-12, C4≥2−1e-12, P6≥3−1e-12, C9≥4−1e-12, Pet≥4−1e-12. Species-1 is unchanged
across v1–v5.

### What v3–v5 fixed (verified by lead re-run under v5)
- Tiny-C7/huge-Cbar7 tables (e.g. C7=0.07) now fail `gate0.known_lower_bound.C7`, `.C7_sq`.
- Negative C5_sq/C7_sq/C7_x_Cbar7 values now fail gate0 lower bounds.
- C7 clearly below the certified Lean lower bound (e.g. 3.2588) now fails gate0.
- Float-rounding-equality Gate-3 passes (root-reported p2_w12 C7=3.317667207394095, nearest-binary64
  vartheta, nextafter boundaries) now fail via `STRICT_MARGIN=1e-9`.
- Old 9-key / 12-key tables now fail `output.values_present`/`output.values_finite`.

## 1. Named strict-margin gate test (root-requested after p2_w12 finding)
File: `pod6-redteam/strict_margin_test.py`; exact output `pod6-redteam/strict_margin_test_output.json`
(10/10 assertions pass, exit 0, recorded against **v5 FINAL** sha `cbd50cc9…`; tables carry the 14-key set). It runs the current verifier as a black-box subprocess on synthetic
Species-2 tables and compares with a named rule:

> **Named rule:** a strict-gate pass requires a scientifically meaningful positive margin beyond floating
> error: absolute margin ≥ 1e-9 **and** relative margin ≥ 1e-9 for both `C7 < ϑ(C₇)` and
> `Cbar7 > 1 + sec(π/7)`. Rounding equality is rejected.

| Case | Current v5 verifier | Named abs+rel rule |
|---|---|---|
| root-reported p2_w12 numbers, C7=3.317667207394095, Cbar7=threshold+2.7e-9 | **REJECT** (`gate3.C7_below_vartheta`) | REJECT (C7 rel margin 1.39e-16) |
| C7=3.3176672073940954 (nearest binary64; 1.83e-17 below true ϑ), Cbar7=7/C7 | REJECT | REJECT |
| C7=nextafter(frozen threshold,−∞)=3.3176672073940954 | REJECT | REJECT |
| Cbar7=nextafter(2.109916264174742,+∞)=2.1099162641747427 | REJECT | REJECT |
| equality C7=3.317667207394096 or Cbar7=2.109916264174742 | REJECT | REJECT |
| C7=ϑ−1e-8, Cbar7=7/C7 (rel margin 3.01e-9) | PASS | PASS |
| C7=ϑ−1e-7, Cbar7=7/C7 | PASS | PASS |
| C7=ϑ−1e-10 (abs 1e-10 < 1e-9) | REJECT | REJECT |
| **C7=ϑ−2e-9, Cbar7=7/C7** (abs 2e-9, rel 6.02e-10) | **PASS (residual gap)** | **REJECT** |
| C7 above ϑ; Cbar7 below 1+sec | REJECT | REJECT |

**Verdict on the root-reported candidate:** `p2_w12_nonhermitian_hyperbolic_pencil` is **NOT a survivor**.
Against v1 its `gate_result.json passed=true` was a floating-equality false positive (C7 only ~4.4e-16
below true ϑ, i.e. C7 printed 3.317667207394095; its own `output.json` says it fails Gate 3 strict
inequality). v5 rejects it on `gate3.C7_below_vartheta`. At sync we will re-read its artifacts and
verify the fresh v5 verdict; it must never enter SYNC_01 §1. (Pre-sync we did not open Pod 2 files;
the table above was reconstructed from the numbers in the root message.)
**Recommendation (not applied by Pod 6):** v5's absolute `STRICT_MARGIN=1e-9` fixes the rounding-equality
exploit. Strengthen it to require the relative margin too: `C7 <= ϑ − max(1e-9, 1e-9·ϑ)` and
`Cbar7 >= (1+sec) + max(1e-9, 1e-9·(1+sec))`, and record both `margin_abs` and `margin_rel` in the check
`observed`. Keep complement duality at `>= 7 − 1e-12` (equality is mathematically legitimate). At sync,
apply the named abs+rel rule in the independent audit: a candidate failing it is labelled
`FLOATING_EQUALITY_NO_MARGIN` and is not a survivor even if the shared gate passes.

## 2. Gate weaknesses: verified against v1, rechecked against v5 where stated
Worker evidence (v1-time, kept as history): `p6-w01/` 61 cases, `p6-w02/` 177 cases, `p6-w03/` 127 probes
(35 weaknesses), `p6-w04/` 53 tolerances tables (28 gate-passing), `p6-w05/` 27 cases (19 gate-passing),
`p6-w06/` 32 process probes (10 weaknesses), `p6-w13/` constants, `p6-w19/` 15 axiom-panel probes,
`p6-w20/` 26 mutants (7 killed, 19 survivors), `p6-w22/` 37 assertions (10 synthetic gate passes, 9 red-flagged).

1. **Species-2 remains an inequality table check, not a validity proof (v5).** Lead `pod6-redteam/output.json`
   (v5) confirms: `Cbar7=2.30 > C5=2.24` passes despite the map §4 co-order/squeeze; `C5=100, Cbar7=100`
   passes despite `φ(C5)≤2.5` and `φ(Cbar7)≤C5`; `Kbar_4=1e9` passes (no upper bound / Vrana S1-S2
   normalization); a C7 just below the certified Lean lower bound and C5_sq just below 5 pass inside the
   1e-12 gate0 tolerances; C5=√5−4e-13 with C5_sq=5−1e-12 passes; a true product 7−3.29e-13<7 passes
   the complement slack. No checks of C5³, C7³, C7⊠C5, Cbar7², no monotonicity chain, no upper cap;
   P3/C4/P6/C9/Pet anchors now block the minimal-poset invalidity that v1 allowed.
   - `p6-w05` (v1) proved-necessary violations of product lower bounds and negative products are now
     blocked by v3 gate0; inflated Kbar and missing chain/squeeze inequalities are still accepted (v5).
   - `p6-w19` (v1) W1/W2/W5/W6 on-window tables: W1 (`Cbar7=2.30>C5=2.24`) and W2 (`C5=2.6>2.5`) still
     pass v5 (lead probes); W5 (product below validity lower bound 5/10/7) is now rejected by gate0 unless
     within 1e-12; W6 (Kbar>m and strict submultiplicativity) still passes v5 (Kbar probe).
2. **Tolerances still permit mathematically invalid boundary values (v5).** 1e-12 absolute slack on
   gate0/Kbar/C5/submultiplicativity and 1e-9 on complement duality (practically narrowed to ≤2e-12 by
   gate0+submultiplicativity for the product). Lead v5 probes: `C7 = 3.258840066218353−5e-13` passes;
   `C5_sq=5−5e-13` passes; `C5=√5−4e-13, C5_sq=5−1e-12` passes; true product `7−3.29e-13` passes.
   `gate_result.json` never records a tolerance-exceeded flag; `required` strings omit epsilon (v1–v5).
3. **Species-1 unchanged and permissive (v5).** Any finite d=4..7 above `(3/7)^d` at d=5..7 passes:
   constant 0.1, local-decay+1e-6, linear `0.02d`, `ϑ^d` (≈121→4424), `0.5ϑ^d`, Bucket-27 conditioning
   scale. `d4=-1e9` passes (advisory only). Hardcoded literal tables pass; no units/derivation/7^d-scope.
   Float baseline `(3.0/7.0)**d` is below exact `(3/7)^d` at every d=1..7; at d=5,6,7 the correctly rounded
   equality float and `nextafter(baseline,+inf)` pass the shared strict `>` but do NOT strictly beat exact
   `(3/7)^d` (`p6-w11`, `p6-w02`, `p6-w13`). Evidence: `p6-w22/`, `p6-w11/`, lead probes.
4. **Metadata checks are length-only (v1–v5).** Boilerplate `a×20/b×20/c×40`, `[1,1]`, `["x"]` pass;
   U+200B zero-width strings satisfy every string check; `source.pod/agent` never cross-checked;
   `closest_buckets` never checked against definitions; README absent/contradicting manifest undetected;
   absolute/`../`/symlink evaluator paths accepted; non-`.py` evaluator accepted; duplicate JSON keys
   last-wins; `candidate_id:null`, `species` int coercion accepted. Evidence: `p6-w03/`, lead probes (v5).
5. **Process layer unchanged (v5).** Evaluator runs unsandboxed with inherited env; background descendant
   survives and gate can still pass; stdout uncapped (20 MB → 41.9 MB gate record); evaluator can modify
   manifest/evaluator during run undetected; forged `gate_result.json` persists if `--json-out` omitted;
   invalid UTF-8 fails closed unstructured; `--json-out` skipped on miss. Evidence: `p6-w06/` (v1; the
   process layer code paths are unchanged in v5).
6. **Selftest coverage was weak under v1:** mutation score 7/26 = 26.9% against 8 tests (19 survivors incl.
   removing complement duality, loosening tolerances, changing strict boundaries, dropping metadata
   lengths). The suite grew to 15 tests by v5 (added strict margin, gate0, P3/C4/P6/C9/Pet); Pod 6 has
   not yet mutation-tested v5. Evidence: `p6-w20/` (v1).
7. **Constants:** certified 60-digit values: √5 = 2.2360679774997896964…,
   ϑ(C₇)=3.3176672073940953927…, 1+sec(π/7)=2.1099162641747423828… = 7/ϑ(C₇) exactly.
   v1 float ϑ is +0.9588 ULP above true (prints `3.3176672073940958` vs brief `.0954`); Cbar7 float is
   −0.3972 ULP below true. Evidence: `p6-w13/`.

## 3. Duplicate / Bucket 1–28 audit kit
- `DUPLICATE_AUDIT_CHECKLIST.md` (lead): procedure + full 28-row bucket table + 5 auto-rejected families
  + gate loophole notes + rejection labels.
- `p6-w08/bucket_audit.py`: all 28 buckets + 5 families; 77/77 selftests, 1239/1239 assertions.
- `p6-w09/bucket_signatures.json`: 329 regexes, 198 negative controls, 0 cross-bucket hits; validation 24/24.
- `p6-w15/bucket_wash.py`: declared-vs-actual bucket-washing detector; 57/57 checks, 8/8 cases.
- `p6-w16/ast_audit.py`: evaluator AST integrity scan; 106/106 selftests, 8/8 CLI.
- `p6-w12/evidence_audit.py`: stale/forged/prose-only evidence detector; 20/20 selftests; only
  `VERIFIED_FRESH` admissible.

## 4. d=1..7 kill/audit scripts ready for sync
- `p6-w10/` exact d=1,2,3 independence certificates (d=1 α=3, d=2 α=10; d=3 best effort).
- `p6-w11/kill_local_decay.py`: exact `(3/7)^d` baselines; flags LOCAL_DECAY_ONLY / scaled_local_decay.
- `p6-w17/witness_check.py`: exact independent-set validator for d=1..7; validated 17 repo seed files
  (d4 M=108, d5 M=367, d6 M=1109, d7 M=3670 and M=3686) with 0 conflicts; exact α(C7)=3, α(C7²)=10.
- `p6-w21/record_kill.py`: `floor(ϑ^d)` = 3, 11, 36, 121, 401, 1333, 4424 for d=1..7; any claimed
  M above the ceiling is impossible; exact-known lower bounds (3,10,33,108,367,1109,3686); 78/78 tests.
- `p6-w22/scaling_audit.py`: 23-code red-flag taxonomy (hardcoded, negative, above-ceiling,
  scaled-local-decay, trivial scale, no global computation, missing units/theorem…).
- `p6-w23/sync_audit.py`: hard-sync driver (fresh gate, independent checks, determinism, evidence,
  duplicate scan, AST, pod summaries, reallocation orders R1–R3); selftests passed.
- `pod6-redteam/script.py`: lead gate audit, currently rerun against v5 FINAL (26 probes, selftest 15/15,
  roster headcount 24); prepatch v1 capture kept as `pod6-redteam/output_v1_prepatch.json`.
- `pod6-redteam/strict_margin_test.py`: named strict-margin test against v5 (10/10 assertions).

## 5. Prior-art / map errata noted for the append (not edited by Pod 6)
- `p6-w14/prior_art_audit.json`: 36 archive FTS queries + 11 ripgrep passes over research/docs/ShannonC7;
  all 11 closed mechanisms documented in the map; the only open overlap is Vrana Target (b).
  `scripts/archive_search.py` hardcodes `/home/callard/shannon` and fails on this macOS checkout; the
  read-only SQLite query replicated its scope (DB hash unchanged).
- **Map Bucket 27 parenthetical numeric slip (p6-w14):** the displayed bound
  `(1−(3/7)^d) ϑ(C₇)^d` evaluates to 8.985237, 33.642745, 117.065010 at d=2,3,4, while the map prints
  9.985, 34.643, 118.065 (= formula + 1.000000). The asymptotic `→1` conclusion is unaffected; the
  parenthetical needs correction or the missing +1 term.
- **Map/CLAUDE.md count mismatch (p6-w18):** comment-stripped scan finds 20,030 theorem+lemma
  declarations in 74 Lean modules (`sorry` 0, `admit` 0, `axiom` 0, `unsafe` 0, `native_decide` 0)
  vs the stated "20,010 theorems"; counting convention unresolved.
- `p6-w14` also confirms all record-code seed files line counts match (d4 108, d5 367, d6 1109,
  d7 3670/3686) and α(C₇)=3, α(C₇²)=10 are exact Lean theorems.

## 6. Sync-time audit rules distilled from the above
- Gate version at audit time must be recorded; v5 FINAL sha `cbd50cc9…`, selftest 15/15.
- A shared-gate pass is **necessary, not sufficient**; survivors must also pass: fresh-process rerun
  (deterministic, evidence hash-consistent), independent Species-1/2 recheck (strict exact arithmetic),
  named strict-margin rule (abs+rel ≥1e-9), Buckets 1–28 duplicate audit, definition/derivation audit,
  witness validator / Lean static audit, and no prose-only claims.
- Reject labels: `GATE_FAIL`, `FLOATING_EQUALITY_NO_MARGIN`, `DUPLICATE_BUCKET_k`, `PROSE_ONLY`,
  `STALE_OR_FORGED_EVIDENCE`, `NONDETERMINISTIC`, `DEFINITION_NOT_AUDITABLE`, `WITNESS_FAIL`, `LEAN_FAIL`.
