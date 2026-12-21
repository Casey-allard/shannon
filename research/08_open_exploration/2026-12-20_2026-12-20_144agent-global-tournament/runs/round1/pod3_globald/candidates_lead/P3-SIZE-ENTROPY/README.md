# P3-SIZE-ENTROPY — finite-level volume/entropy deficit diagnostic (Species 1)

**Candidate ID:** `P3-SIZE-ENTROPY` · **species:** `species1` · **status:** `numerical`
**Source:** pod `pod3_globald`, worker `p3-w13`

> **LABEL — finite-level, lower-bound-side entropy diagnostic (depends only on M).**
> A positive value is **NOT** an upper bound on $\Theta(C_7)$ and **NOT** an
> obstruction certificate. It rules out no independent set, proves no all-$d$
> statement, and depends only on the verified code sizes $M$. It is a
> size/entropy gap diagnostic, not a proof that $\Theta(C_7) < \vartheta(C_7)$.

## Definition

For a code $I \subseteq \mathbb{Z}_7^d$ of size $M=|I|$ with uniform law $U$ on $I$,
the per-coordinate **volume/entropy deficit** (natural logs) is

$$
\Delta_d(I)
= \frac{H(\mathrm{Unif}(\mathbb{Z}_7^d)) - H(U)}{d}
= \frac{1}{d}\log\frac{7^d}{M}
= \log 7 - \frac{1}{d}\log M .
$$

The certified margin at dimension $d$ is the minimum over all staged record codes
at that dimension:

$$
m_d = \min_{I \in \mathcal{R}_d} \Delta_d(I).
$$

$\mathcal{R}_4=\{M{=}108\}$, $\mathcal{R}_5=\{M{=}367\}$,
$\mathcal{R}_6=\{M{=}1109\}$, $\mathcal{R}_7=\{M{=}3670,\;M{=}3686\}$.
The full $7^d$ grid is the ambient support; $M$ is verified from all stored
coordinates (exact point count, coordinates in $\mathbb{Z}_7^d$, uniqueness,
and independence by exact-rounded FFT autocorrelation). The value is computed
as `(Decimal(7^d)/Decimal(M)).ln()/Decimal(d)` at 60-digit precision and rounded
to double.

## Certified values (exact evaluator output)

| $d$ | staged records | $M$ | $\Delta_d(I)$ nats/coord | $M^{1/d}$ | beats $(3/7)^d$ |
|---:|---|---:|---:|---:|:---:|
| 4 | `M108_d4` | 108 | 0.7753773422742584 | 3.2237097954706257 | yes (advisory) |
| 5 | `M367_d5` | 367 | 0.7648377794443992 | 3.257865966783516 | yes |
| 6 | `M1109_d6` | 1109 | 0.7773744844969188 | 3.217278013254208 | yes |
| 7 | `M3670_d7` | 3670 | 0.7733463003340825 | 3.2302639388852024 | — |
| 7 | `M3686_d7` | 3686 | **0.7727248435939178** | 3.2322720320894334 | yes |

Per-dimension margin $m_d$ (the minimum over codes at that $d$):

| $d$ | argmin record | $m_d$ (nats/coord) | $m_d$ (bits/coord) | baseline $(3/7)^d$ | ratio $m_d/(3/7)^d$ |
|---:|---|---:|---:|---:|---:|
| 4 | `M108_d4` | 0.7753773422742584 | 1.118633046516737 | 0.033735943356934604 | 22.98371603457401 |
| 5 | `M367_d5` | 0.7648377794443992 | 1.1034276714889615 | 0.014458261438686257 | 52.89970600461737 |
| 6 | `M1109_d6` | 0.7773744844969188 | 1.1215143136973191 | 0.0061963977594369675 | 125.4558720529191 |
| 7 | `M3686_d7` | 0.7727248435939178 | 1.114806299824645 | 0.0026555990397587 | 290.9794859935373 |

Gate comparison: at $d=5,6,7$ the margin strictly exceeds the local-conditioning
decay $(3/7)^d$ by factors 52.9, 125.5 and 291.0 respectively. This comparison
is a formality: the margin is $O(1)$ in $d$ (about $0.77$ nats), while $(3/7)^d$
decays exponentially. Passing the Species-1 gate makes this candidate eligible
for adversarial verification only; it does not turn the diagnostic into a
bound.

## Gate result

`gate_result.json`: `passed: true`, `failed_checks: []`, 20/20 checks passed,
evaluator exit code 0, runtime 0.687 s (limit 60 s), gate version
`2026-12-20-v2`. `output.json` is the captured evaluator stdout.

## Inputs (read-only, existing repository records)

- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` (108 lines)
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` (367 lines)
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt` (1109 lines)
- `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` (3670 vertices)
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` (3686 lines)

For every input, `evaluate.py` checks: stored count equals declared $M$; every
point has $d$ coordinates in $\{0,\dots,6\}$; all points are unique; and the
code has zero adjacent pairs in $\{0,\pm1\}^d$ (rounded-FFT autocorrelation
integer check, tolerance $10^{-6}$, observed 0 adjacent pairs for all five).

## Provenance / novelty

Closest buckets: **7** (entropic / chain-rule / non-Shannon), **18** (multi-mode
Bohr-set dichotomy), **19** ($2^d$-cube hole-counting / parity defect).
This candidate breaks none of them and claims no upper-bound engine: it is a
finite-level, size-only entropy normalisation over the full ambient grid, with
no auxiliary variables or channel inequality, no Fourier mode, and no packing
defect bound. Prior art searched read-only in `memory/ARCHIVE_INDEX.sqlite`
(see `manifest.json` for the eight FTS queries); relevant hits are the closed
Shearer/clique-cover entropy capacity (map Bucket 7; `stage2_upper_report.md`
M5) and the `cycle25_packing.md` Thm P25.2b table of $\log_2|I|$ for the same
record codes. This candidate is a diagnostic repackaging of the stored sizes,
not a new upper bound.

## Falsifier and reproduction

Smallest falsifier: rerun `evaluate.py`; any stored code whose verified point
count differs from its declared $M$, has a duplicate or out-of-range
coordinate, or has a nonzero adjacent-pair count contradicts the evaluation; a
recomputed $\frac1d\log(7^d/M)$ differing from the reported value by more than
$10^{-12}$, or any $d\in\{5,6,7\}$ with $m_d \le (3/7)^d$, fails the gate.

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-SIZE-ENTROPY
```

Files: `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`,
`submission.json`, `README.md`. Worker copy of the fuller diagnostics:
`workers_lead/p3-w13/script.py` and `workers_lead/p3-w13/output.json`.
