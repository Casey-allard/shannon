# p6-w14 — Prior-art / already-closed-mechanism search audit

**Agent:** `p6-w14` (Pod 6, `pod6_redteam`)  
**Status:** `computer-assisted (exact arithmetic)` — audit only, **no candidate proposed**.

## What is checked

Read-only prior-art audit of the 11 mechanism families assigned to this worker:

1. fixed-level Lasserre / Terwilliger `theta_k` on `C7` strong powers;
2. Hilbert-space / Lovasz theta and PSD relaxations;
3. fractional / non-commutative Haemers rank;
4. RLT-2 / Shor degree-2 optimal-face Booleanity;
5. scalar 3-tensor functors (strong-product / Strassen);
6. Schatten-`p` pinching (`p >= 1`) and the non-convex `p < 1` quasi-norm;
7. Borell / Bohr heavy-mode bias and reverse hypercontractivity;
8. additive energy / Gowers `U^3`;
9. Croot-Lev-Pach / Tao polynomial slice rank on `F_7^d`;
10. exact Vrana axioms / complement duality;
11. `alpha(C7^2)=10` and the record code sizes `M = 108, 367, 1109, 3670, 3686`.

Across these families the script runs **36 FTS5 queries**, records each query's exact
command, research-scope hit count (plus all-kind count), top-5 BM25 hits with
`file:line` and a short snippet, and the master-map documentation status
(`documented_in_master_map`, `bucket_ids`, `map_sections`, `closed_status`).
It also runs one live ripgrep pass per mechanism (11 regexes) over
`research/`, `docs/`, `ShannonC7/`, and verifies all gate constants and record codes
against independent Lean/doc/seed sources.

## Deliverables

- `script.py` — deterministic, self-contained; exits 0 under `python3 -B -W error`.
- `output.json` — exact captured stdout of `script.py` (identical to `prior_art_audit.json`).
- `prior_art_audit.json` — machine-readable audit (same content as `output.json`).
- `submission.json` — template-compliant submission record.
- `README.md` — this file.

Reproduce from the repository root:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w14/script.py > research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w14/output.json
```

Single-query checks:

```bash
python3 -B <script.py> --fts '"Lasserre" AND "Terwilliger"'
python3 -B <script.py> --live '(?i)lasserre|terwilliger|theta_k'
```

## Tooling notes (read-only compliance)

- **`scripts/archive_search.py` is not runnable on this macOS checkout.** It hardcodes
  `REPO_ROOT=/home/callard/shannon`; its probe exits 1 with
  `OSError: [Errno 45] Operation not supported: '/System/Volumes/Data/home/callard'`
  while `ensure_synced()` tries to create `.agents/state`.
- **Workaround:** the same local `memory/ARCHIVE_INDEX.sqlite` was opened strictly
  read-only (`mode=ro&immutable=1`, `PRAGMA query_only=ON`), replicating
  `archive_search.py`'s default scope (`kind IN ('doc','lean','tex')`), BM25 ordering,
  <=2 chunks per file, and `memory/WORKING_STATE.md` / `AGENTS.md` exclusion.
- **Index was rebuilt concurrently during the audit.** The initial snapshot was
  2026-12-17 20:12 UTC (5760 files). The captured `output.json` reflects a fresh
  snapshot: **last rebuild 2026-12-20T22:52:29Z**, 7318 files / 140,719 chunks
  (doc 1979, lean 1050, tex 19, code 4270), sha256
  `f48d96726bec67db6c1b199243341067eb66f0653d1bd3047dcc96af5e2afbb6`, and includes the
  master obstruction map. The DB sha256/size/mtime were identical before and after the
  script run (`read_only_db_verified_unchanged: true`).
- **Round-1 isolation:** the rebuilt index also indexed other pods' Round-1 outputs
  (1008 files under `runs/round1/`). Every FTS query therefore adds
  `c.rel_path NOT LIKE '%runs/round1/%'`, and the live ripgrep pass excludes
  `!**/runs/round1/**`. No `pod1_*` .. `pod5_*` (or pod6 peer) output was read.
- **Live ripgrep supplement:** ripgrep 16.0.0 over `research/`, `docs/`, `ShannonC7/`,
  globs `*.md, *.tex, *.lean, *.py`, excluding `runs/round1`. It is an independent
  cross-check that does not depend on index freshness.

## Query summary (research scope = doc + lean + tex; runs/round1 excluded)

| Mechanism | FTS queries (hits) | Master-map status | Live rg (files / lines) |
|---|---|---|---|
| Fixed-level Lasserre / Terwilliger | `"Lasserre" AND "Terwilliger"` 40; `"Terwilliger" AND "C7"` 29; `"theta_k" AND "C7"` 1 | **yes — Bucket 27** (auto-rejected family #1; related 20,25,26) | 435 / 1336 |
| Hilbert-space / Lovasz theta | `"Lovasz" AND "theta" AND "C7"` 152; `"Lovasz theta"` 90; `"Lovasz" AND "Hilbert"` 85 | **yes — Bucket 3** (auto-rejected #2; related 10,15,17,24) | 1272 / 3841 |
| Fractional / non-commutative Haemers | `"fractional Haemers"` 323; `"Haemers" AND "rank"` 716 | **yes — Buckets 16, 2** (auto-rejected #3; related 28,8,23) | 781 / 3408 |
| RLT-2 / Shor optimal-face Booleanity | `"RLT" AND "Shor"` 20; `"RLT-2"` 12; `"Shor" AND "C7"` 13; `"optimal face" AND "Booleanity"` 15 | **yes — Buckets 25, 20** (auto-rejected #4; related 26,27,21) | 95 / 351 |
| Scalar 3-tensor functors | `"3-tensor" AND "functor"` 7; `"Strassen" AND "functor"` 7 | **yes — Buckets 24, 14** (auto-rejected #5; related 2,10,6) | 317 / 893 |
| Schatten-`p` pinching | `"Schatten" AND "pinching"` 25; `"Schatten-p"` 162 | **yes — Bucket 13** (related 23,4,10) | 210 / 563 |
| Borell / Bohr heavy-mode bias | `"Borell"` 60; `"Bohr" AND "bias"` 11; `"Bohr" AND "heavy-mode"` 4; `"heavy-mode"` 13 | **yes — Buckets 17, 18, 9** (see Borell caveat below) | 70 / 131 |
| Additive energy `U^3` | `"additive energy" AND "U^3"` 28; `"Gowers" AND "U^3"` 86 | **yes — Bucket 12** (related 11,9,7) | 69 / 165 |
| Croot-Lev-Pach slice rank on `F_7^d` | `"Croot" AND "Lev" AND "Pach"` 27; `"slice rank" AND "F_7"` 17; `"slice-rank" AND "C7"` 80 | **yes — Buckets 11, 8** (related 12,6) | 277 / 690 |
| Exact Vrana axioms / complement duality | `"Vrana" AND "axiom"` 39; `"Vrana" AND "Kronecker"` 31; `"Vrana" AND "C7"` 132; `"complement duality"` 34 | **yes — §1 Gate 3, §4, §5 Target (b)**; Target (b) is **OPEN, not a closed bucket** | 273 / 809 |
| `alpha(C7^2)=10` & record codes | `"alpha(C7^2)"` 50; `"alpha(C_7^2)"` 97; `"3686" AND "C7"` 28; `"3670" AND "C7"` 4; `"1109" AND "C7"` 105; `"367" AND "C7"` 334; `"108" AND "C7"` 281 | **yes — Bucket 19, Bucket 18, Bucket 22, §5** | 775 / 3412 |

Every FTS entry in `prior_art_audit.json` contains the individual top-5 hits
(`file`, `line`, `snippet`, `heading`, `bm25`).

## Gate-constant verification (independent sources)

| Constant | Brief value | Computed | Independent source (`file:line`) |
|---|---|---|---|
| `sqrt(5)` | `2.23606797749979` | exact float64 match | `ShannonC7/Lovasz.lean:367` (`c5_shannonCapacity_eq_sqrt_five`); `docs/LEAN_VERIFICATION.md:34` |
| `vartheta(C7)` | `3.3176672073940954` | `3.317667207394096` (diff `~6e-16`, float64 rounding) | `ShannonC7/LovaszC7.lean:21-22` (`lovaszThetaC7`); `docs/LEAN_VERIFICATION.md:34`; `docs/RESEARCH_CHRONICLE.md:169`; numeric table `research/05_exact_theta_stages/stage26_theta_c7/dual/cycle14_quorum/CYCLE14_DUAL_REPORT.md:43` |
| `vartheta(Cbar7)` | `2.109916264174742` | `2.1099162641747427` = `1+sec(pi/7)` = `7/vartheta(C7)` (diff `~7e-16`) | `ShannonC7/LovaszC7.lean:554-555` (`c7_compl_upper_lovasz`); `docs/LEAN_VERIFICATION.md:34`; `CYCLE14_DUAL_REPORT.md:43` (`2.1099162641747425`) |
| `(3/7)^5` | — | `243/16807 = 0.014458261439...` | exact `Fraction(3,7)**5` |
| `(3/7)^6` | — | `729/117649 = 0.006196397759...` | exact `Fraction(3,7)**6` |
| `(3/7)^7` | — | `2187/823543 = 0.002655599040...` | exact `Fraction(3,7)**7` |
| `alpha(C7)=3` | — | exact Lean theorem | `ShannonC7/SmallPowers.lean:76` (`alpha_c7_pow1`) |
| `alpha(C7^2)=10` | — | exact Lean theorem | `ShannonC7/SmallPowers.lean:97` (`alpha_c7_pow2`) |
| complement duality | `phi(C7)phi(Cbar7) >= 7` | product `= 7.000000000000002` (float rounding) | `ShannonC7/ComplementDuality.lean:47,106` (`complement_duality_bottleneck`, `no_functional_le_lovasz_beats_c7`) |

All `contains_expected` source checks are `true` in `prior_art_audit.json`.

## Record-code corroboration

`alpha(C7)=3` and `alpha(C7^2)=10` are **exact** Lean theorems; `M=108, 367, 1109` are
Lean-certified **lower bounds**, and `M=3670, 3686` are computational **witness records**
(not exact alpha values):

- `M=108`: `ShannonC7/SmallPowers.lean:805` (`alpha_c7_pow4_ge`); historical seed
  `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` has 108 lines.
- `M=367`: `ShannonC7/SmallPowers.lean:837` (`alpha_c7_pow5_ge_367`); seed `seed_d5_367.txt` has 367 lines.
- `M=1109`: `ShannonC7/Main.lean:478-481` (`c7_pow6_lower`), `ShannonC7/Pow6Lower.lean:7`; seed `seed_d6_1109.txt` has 1109 lines.
- `M=3670`: `research/02_discovery_stages/stage22/cycle2/wedge_a_c2.md:83` (`367 * 10 = 3,670`);
  `research/08_open_exploration/2026-12-20_global-band-repacking-and-rank4-degeneration/README.md:46`;
  witness `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt` has 3670 lines.
- `M=3686`: `research/08_open_exploration/2026-12-19_chiral-nonproduct-d6-d7/README.md:73-74`
  ("3686 unique points, 0 conflicts"); seed `seed_d7_3686.txt` has 3686 lines.

## Findings, kills, and caveats

1. **Duplicate risk is high for all 11 families.** Every mechanism is already documented
   in the master obstruction map. Ten map to numbered closed buckets. The exception is
   **Vrana axioms / complement duality**: complement duality is a proved Lean gate, but
   the 5-axiom Vrana dual corner is explicitly **Section 5 Target (b)** — an open target,
   not a closed bucket. Any proposal in that space must still pass the five axioms and
   the Gate-3 complement squeeze.
2. **Borell caveat:** the literal word `Borell` occurs **0 times** in the master map,
   although Borell-Lieb reverse hypercontractivity has 60 FTS hits in the archive. The
   Bohr-bias / heavy-mode mechanism is explicitly documented in **Buckets 17-18**
   (Fourier hypercontractivity: Bucket 9).
3. **Map claim not corroborated as written (flag for root):** Bucket 27 line 46 says
   `vartheta(Nbar(0)) >= (1-(3/7)^d) vartheta(C7)^d (giving 9.985, 34.643, 118.065 at d=2,3,4)`.
   The displayed formula actually gives **8.985237, 33.642745, 117.065010**; the stated
   numbers equal the formula **+ 1.000000** exactly (within 0.0003 rounding) in all three
   cases. The asymptotic conclusion `ratio -> 1` is unaffected, but the parenthetical
   should be corrected or the `+1` term explained.
4. **No error found** in `sqrt(5)`, `vartheta(C7)`, `vartheta(Cbar7)`, `(3/7)^5..7`,
   `alpha(C7)=3`, `alpha(C7^2)=10`; all are corroborated from Lean/doc sources and exact arithmetic.
5. **Nothing new survived / nothing new was killed as a candidate:** this audit proposes
   no mechanism. It kills duplicate blind spots by showing which closed bucket each
   assigned mechanism already inhabits.

## Exact vs numerical

- **Exact:** Lean theorem statements (`Lovasz.lean:367`, `LovaszC7.lean:21-22,554-555`,
  `SmallPowers.lean:76,97`, `Main.lean:478-481`), rational powers `(3/7)^5..7`, seed-file
  line counts, and the `+1` discrepancy vs the map parenthetical.
- **Floating point (double precision):** `sqrt(5)`, `vartheta(C7)`, `vartheta(Cbar7)`,
  their product, and the Bucket-27 comparison values (`diff < 1e-15` for constants).
- **Search counts:** exact for the captured DB snapshot
  (`sha256 f48d9672...`, rebuild `2026-12-20T22:52:29Z`); a later index rebuild can
  change hit counts.
