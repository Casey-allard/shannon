# Worker p3-w13 — volume/entropy deficit candidate geometry (P3-SIZE-ENTROPY)

**Pod:** `pod3_globald` · **Worker:** `p3-w13` · **Candidate:** `P3-SIZE-ENTROPY`
**Status:** `numerical` · **Gate:** passed (`gate_passed: true`)

> **LABEL — finite-level, lower-bound-side entropy diagnostic (depends only on
> M).** A positive value is NOT an upper bound on $\Theta(C_7)$ and NOT an
> obstruction certificate.

## Assignment delivered

Built the Species-1 candidate at
`runs/round1/pod3_globald/candidates_lead/P3-SIZE-ENTROPY/` (manifest,
`evaluate.py`, `output.json`, `gate_result.json`, `submission.json`,
`README.md`), with this worker directory holding the fuller
`script.py` + `output.json` evidence.

## Metric

Natural-log per-coordinate entropy deficit of the uniform law on a code
$I\subseteq\mathbb{Z}_7^d$, $M=|I|$, relative to the uniform law on the full
grid $\mathbb{Z}_7^d$:

$$
\Delta_d(I)=\frac{1}{d}\log\frac{7^d}{M}=\log 7-\frac{\log M}{d},
\qquad
m_d=\min_{I\in\mathcal{R}_d}\Delta_d(I).
$$

`script.py` computes the correctly rounded double via 60-digit
`Decimal(7**d)/Decimal(M)).ln()/Decimal(d)` and also reports bits/coord.

## Input verification (all stored coordinates read)

| record | d | M declared | stored count | unique | adjacent pairs | independent | Δ (nats/coord) |
|---|---:|---:|---:|---:|---:|:---:|---:|
| `M108_d4` | 4 | 108 | 108 | 108 | 0 | yes | 0.7753773422742584 |
| `M367_d5` | 5 | 367 | 367 | 367 | 0 | yes | 0.7648377794443992 |
| `M1109_d6` | 6 | 1109 | 1109 | 1109 | 0 | yes | 0.7773744844969188 |
| `M3670_d7` | 7 | 3670 | 3670 | 3670 | 0 | yes | 0.7733463003340825 |
| `M3686_d7` | 7 | 3686 | 3686 | 3686 | 0 | yes | 0.7727248435939178 |

Checks per record: exact point count = declared M; every point has d
coordinates in {0,...,6} (from all coordinate tokens / JSON vertices);
all points distinct; independence via exact-rounded FFT autocorrelation
($\sum_{e\in\{0,\pm1\}^d} r(e)=M$, integer tolerance $10^{-6}$). All five
records have zero adjacent pairs.

## Per-dimension margins

| d | codes | argmin | m_d (nats) | m_d (bits) | (3/7)^d | m_d/(3/7)^d |
|---:|---|---|---:|---:|---:|---:|
| 4 | M108 | `M108_d4` | 0.7753773422742584 | 1.118633046516737 | 0.033735943356934604 | 22.98371603457401 |
| 5 | M367 | `M367_d5` | 0.7648377794443992 | 1.1034276714889615 | 0.014458261438686257 | 52.89970600461737 |
| 6 | M1109 | `M1109_d6` | 0.7773744844969188 | 1.1215143136973191 | 0.0061963977594369675 | 125.4558720529191 |
| 7 | M3670, M3686 | `M3686_d7` | 0.7727248435939178 | 1.114806299824645 | 0.0026555990397587 | 290.9794859935373 |

At d=7 the minimum is attained by the larger code M=3686; the M=3670 code
gives 0.7733463003340825. d=5,6,7 all strictly beat the local-conditioning
decay $(3/7)^d$ (required gate, all true). d=4 is also above it (advisory).

`output.json` contains the full per-record breakdown (`all_records_verified:
true`, `all_checks_pass: true`) and every baseline/excess/ratio.

## Gate and reproduction

`lib/gate_harness.py candidates_lead/P3-SIZE-ENTROPY` returned:
evaluator exit code 0, 0.616 s (gate run 0.687 s; limit 60 s), gate exit code 0,
`gate_passed: true`, `failed_checks: []`, 20/20 checks passed, gate version
`2026-12-20-v2`.

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error workers_lead/p3-w13/script.py > workers_lead/p3-w13/output.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-SIZE-ENTROPY
```

## Prior-art search log (diagnostic only)

The repo wrapper `scripts/archive_search.py` failed on this macOS checkout
because it hard-codes `/home/callard/shannon` and tries to create
`.agents/state`; to avoid writing outside the allowed scope, the same
`memory/ARCHIVE_INDEX.sqlite` FTS5 index was queried read-only
(`mode=ro`, same `chunks_fts` table, `bm25` ordering). Queries run:

1. `"entropy" AND "independent" AND "strong product"` — 6 hits; includes
   founding-lab entropy notes (Körner/complement/theta-corner collapses).
2. `"entropy" AND "Shannon capacity" AND "C7"` — 6 hits (mostly search-log
   records and evidence cards).
3. `"entropy" AND "independent set" AND "bound"` — 6 hits; includes
   `discovery_v5_archive/stage2_upper_report.md` M5 and founding-lab
   difference-entropy falsifier.
4. `"Shearer" AND "entropy" AND "independent"` — 6 hits; M5 Shearer
   clique-cover entropy capacity and `cycle25_packing.md` Thm P25.2b.
5. `"entropy method" AND "independence number"` — 1 hit (struct_stats README).
6. `"entropy" AND "Hamming" AND "code" AND "deficit"` — 4 hits (no matching
   deficit theorem; only general blackboard/archive records).
7. `"volume" AND "entropy" AND "independent set" AND "Z_7"` — 2 hits (ideas /
   theory ledger; no volume-entropy upper bound).
8. `"non-Shannon" AND "Ingleton" AND "C7"` — 6 hits; map Bucket 7 closure
   (Shannon/ZY/Ingleton LP collapses to 3.5).

Relevant prior results: M5 in
`research/01_spectral_and_upper_atlas/discovery_v5_archive/stage2_upper_report.md`
already shows the Shearer maximal-clique entropy rate converges to
$\bar\chi_f(C_7)=3.5$ (closed Bucket 7). `cycle25_packing.md` Thm P25.2b
tabulates $\log_2|I|$ for the same d=4,5,6 record codes
(`C7_p4_best108 = 6.754888`, `C7_p5_best367 = 8.519636`,
`C7_p6_best1109 = 10.115044` bits); our deficit in bits is
$\log_2 7 - \log_2 M/d$, matching those entries. Hence this candidate is a
finite-level diagnostic of existing record sizes, not new prior-art-free
mathematics and not an obstruction proof.

## Falsifier

Rerun `script.py` or `evaluate.py`. A stored code whose verified count differs
from its declared M, a duplicate or out-of-range coordinate, a nonzero
adjacent-pair count, a deficit off by more than 1e-12, or m_d <= (3/7)^d for
d in {5,6,7} would refute the candidate.

## Files

- `script.py` — full independent worker diagnostic (loads/verifies all five codes, emits JSON)
- `output.json` — exact captured output of `script.py`
- `submission.json` — worker-level evidence-contract record
- `README.md` — this file

Candidate deliverables live in `../candidates_lead/P3-SIZE-ENTROPY/`:
`manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`,
`submission.json`, `README.md`.
