# p3-w21 — spectral IPR per-coordinate margin on staged record codes (finite-level diagnostic)

**Agent:** p3-w21, Pod 3 (`pod3_globald`), worker directory `workers_lead/p3-w21/`.
**Candidate:** `candidates_lead/P3-IPR/` (candidate_id `P3-IPR`, species `species1`).
**Status:** `numerical`; gate `passed: true`, `failed_checks: []` (20/20 checks; evaluator
2.29 s, gate 3.13 s, exit 0).

## Metric

For each code $I\subseteq\mathbb{Z}_7^d$, $\hat x(\chi)=\sum_{v\in I}e^{-2\pi
i\chi\cdot v/7}$, $p(\chi)=|\hat x(\chi)|^2/\sum_{\chi'\ne0}|\hat x(\chi')|^2$ for
$\chi\ne0$, $\mathrm{IPR}=\sum_{\chi\ne0}p(\chi)^2$, per-coordinate root
$m_d=\mathrm{IPR}^{1/d}$, and candidate margin $M_d=\min$ over staged records at $d$.
Everything is computed from all $7^d$ frequency coordinates, excluding only $\chi=0$.

## Per-code results

| d | record | M | IPR decimal | root $m_d$ | $(3/7)^d$ | ratio |
|---|---|---|---|---|---|---|
| 4 | M108_d4 | 108 | 0.007568426888562119 | 0.29495204049769286 | 0.033735943356934604 | 8.7430 |
| 5 | M367_d5 | 367 | 0.002583127389819729 | 0.3036890722882482 | 0.014458261438686257 | 21.0045 |
| 6 | M1109_d6 | 1109 | 0.00029761308862154994 | 0.25838978336972096 | 0.0061963977594369675 | 41.7000 |
| 7 | M3670_d7 | 3670 | 0.00026627371323839036 | 0.30855501787506817 | 0.0026555990397587 | 116.1904 |
| 7 | M3686_d7 | 3686 | 0.0001485483707523261 | 0.2838729328341203 | 0.0026555990397587 | 106.8960 |

Exact rational IPR (integer autocorrelation formula):

- M108_d4: `464153084 / 61327550736`
- M367_d5: `94033278748 / 36402880910400`
- M1109_d6: `4971244766456 / 16703716860979600`
- M3670_d7: `2410757864051430 / 9053683274747888100`
- M3686_d7: `1356609246357718 / 9132441099738381604`

Gate margins (minimum per d): d4 `0.29495204049769286`, d5 `0.3036890722882482`,
d6 `0.25838978336972096`, d7 `0.2838729328341203` (M3686). All strictly exceed
$(3/7)^d$, verified by exact integer inequalities $\mathrm{num}\cdot7^{d^2}>\mathrm{den}\cdot3^{d^2}$.
Numerators/denominators in `output.json` are exact Python integers (strings); FFT IPR and
exact-rational IPR agree to relative error $\le4.1\times10^{-15}$; autocorrelation rounding
residuals $\le2.3\times10^{-12}$; all five codes verified independent (0 adjacent pairs).

## Files

- `script.py` — detailed worker computation; prints the JSON captured in `output.json`
  (per-code IPR, exact rationals, roots, baselines, residuals, prior-art queries).
- `output.json` — exact captured output of `script.py`.
- `submission.json` — submission record (`is_candidate: true`, `gate_passed: true`, `status: "numerical"`).
- `README.md` — this file.

Candidate copies (submission target): `../candidates_lead/P3-IPR/` containing `manifest.json`,
`evaluate.py`, `output.json`, `gate_result.json`, `submission.json`, `README.md`.

## Reproduce

```
cd runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error workers_lead/p3-w21/script.py > workers_lead/p3-w21/output.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-IPR
```

Seed inputs are the read-only staged records: `seed_d4_108.txt`, `seed_d5_367.txt`,
`seed_d6_1109.txt`, `seed_d7_3686.txt` under
`research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/`, and
`research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json`.

## Prior art, caveat, falsifier

Closest closed buckets **18** and **21**; not a relaxation/weighted-Parseval bound and no
all-$d$ claim. Prior-art terms: `inverse participation ratio spectral`, `IPR Fourier record
codes`, `participation ratio independent set Fourier`, `spectral sparsity C7 record codes`,
`inverse participation ratio`, `IPR spectral`, `participation ratio Fourier`, `spectral
sparsity Fourier`, `inverse participation`, `Fourier support sparsity record`. Because
`scripts/archive_search.py` hardcodes `/home/callard/shannon`, the same terms were run as
read-only SQLite FTS5 `MATCH` queries on `memory/ARCHIVE_INDEX.sqlite`; earlier IPR uses
(Stage 22 `wedge_d`, charter_p1 `anatomy_c7_ladder.py`, cycle33
`option1_markov_hypercontractivity.py`, Stage 41 M2 spectral primal, Stage 29 BEAT2) do
not compute this margin on the staged records.

**Not proved:** any all-$d$ obstruction or bound on $\Theta(C_7)$; values are finite-level
numerical diagnostics only. **No record killed:** all five clear their baseline.
**Falsifier:** independent recomputation disagreeing with any listed IPR/root/ratio, any
staged-code margin $\le(3/7)^d$ for d in {5,6,7}, or failure of the exact integer baseline
inequality for the argmin record.
