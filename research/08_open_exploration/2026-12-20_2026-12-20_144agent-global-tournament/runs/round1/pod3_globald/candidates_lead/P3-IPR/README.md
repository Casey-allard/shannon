# P3-IPR — non-principal Fourier IPR per-coordinate diagnostic (Species 1, pending adversarial audit)

**Agent:** p3-w21 (Pod 3, `pod3_globald`). **Status:** `numerical`, finite-level only.
**Gate:** `passed: true`, `failed_checks: []` (20/20 checks; evaluator 2.29 s, gate 3.13 s, exit 0).

## What is computed (and what is not proved)

For a code $I \subseteq \mathbb{Z}_7^d$ with indicator $x$, let
$\hat x(\chi)=\sum_{v\in I} e^{-2\pi i\,\chi\cdot v/7}$ be the unnormalised DFT over all
$7^d$ frequencies, and for $\chi\ne 0$ let
$p(\chi)=|\hat x(\chi)|^2 / \sum_{\chi'\ne 0}|\hat x(\chi')|^2$. Then

$$
\mathrm{IPR}_d(I)=\sum_{\chi\ne 0}p(\chi)^2,\qquad m_d(I)=\mathrm{IPR}_d(I)^{1/d},\qquad
M_d=\min_{I\in\text{staged records at }d} m_d(I).
$$

`metric_name = spectral_ipr_per_coord`, `direction = higher_is_better`. The quantity is
dimensionless, uses every one of the $7^d$ frequency coordinates (excluding only the
principal mode), and is larger when the non-principal Fourier spectrum is more concentrated
(sparser). **It is a global spectral-sparsity / participation-ratio diagnostic on stored
record codes; it proves no all-$d$ obstruction and gives no bound on $\Theta(C_7)$.**

## Finite-level numerical table

| d | record | M | IPR (exact rational from integer autocorrelation) | IPR decimal | root $m_d$ | baseline $(3/7)^d$ | root / baseline |
|---|---|---|---|---|---|---|---|
| 4 | M108_d4 | 108 | 464153084 / 61327550736 | 0.007568426888562119 | 0.29495204049769286 | 0.033735943356934604 | 8.7430 |
| 5 | M367_d5 | 367 | 94033278748 / 36402880910400 | 0.002583127389819729 | 0.3036890722882482 | 0.014458261438686257 | 21.0045 |
| 6 | M1109_d6 | 1109 | 4971244766456 / 16703716860979600 | 0.00029761308862154994 | 0.25838978336972096 | 0.0061963977594369675 | 41.7000 |
| 7 | M3670_d7 | 3670 | 2410757864051430 / 9053683274747888100 | 0.00026627371323839036 | 0.30855501787506817 | 0.0026555990397587 | 116.1904 |
| 7 | M3686_d7 | 3686 | 1356609246357718 / 9132441099738381604 | 0.0001485483707523261 | 0.2838729328341203 | 0.0026555990397587 | 106.8960 |

**Reported gate margins** $M_d=\min$ over staged records at $d$ (d=7 takes the M3686 value):

- d=4: `0.29495204049769286` (M108_d4)
- d=5: `0.3036890722882482` (M367_d5)
- d=6: `0.25838978336972096` (M1109_d6)
- d=7: `0.2838729328341203` (M3686_d7, below M3670_d7's `0.30855501787506817`)

All five records strictly exceed the local-conditioning decay $(3/7)^d$ at d=4,5,6,7.

## Verification and reproduction

IPR is evaluated two ways: (i) directly from the float64 FFT probabilities, and (ii) exactly
as a rational via the integer autocorrelation $r(e)=\#\{(a,b)\in I^2:b-a=e\}$:
$\mathrm{IPR}=[7^d\sum_e r(e)^2-|I|^4]/[7^d|I|-|I|^2]^2$. The inverse FFT of $|\hat x|^2$ is
rounded to integers after checking max residual $<10^{-4}$ (observed $\le2.3\times10^{-12}$),
$r(0)=M$, $\sum_e r(e)=M^2$, and zero adjacent-pair autocorrelation (codes are independent).
The strict inequality $m_d>(3/7)^d$ is checked as the exact integer inequality
$\mathrm{IPR}_{\rm num}\,7^{d^2}>\mathrm{IPR}_{\rm den}\,3^{d^2}$. Float and exact IPR agree
to relative error $\le4.1\times10^{-15}$ for every code.

```
cd runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error candidates_lead/P3-IPR/evaluate.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-IPR
```

Inputs (stored, unmodified): `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`,
`seed_d5_367.txt`, `seed_d6_1109.txt`, `seed_d7_3686.txt`, and
`research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json`.
Full per-code rational numerators/denominators and residual diagnostics are in
`workers_lead/p3-w21/output.json` (produced by `workers_lead/p3-w21/script.py`).

## Prior art / Bucket check

Closest closed buckets: **18** (multi-mode Bohr-set dichotomy, blocked pending an inverse
theorem) and **21** (pure $g$-Parseval water-filling, an analytic weighted bound that blows
up for $d\ge2$). This candidate is neither: it is an empirical, exact-integer-checked
fourth-moment Fourier concentration diagnostic over all $7^d$ modes of the stored record
codes, and it explicitly claims no all-$d$ bound.

Queries recorded: `inverse participation ratio spectral`, `IPR Fourier record codes`,
`participation ratio independent set Fourier`, `spectral sparsity C7 record codes`,
`inverse participation ratio`, `IPR spectral`, `participation ratio Fourier`,
`spectral sparsity Fourier`, `inverse participation`, `Fourier support sparsity record`.
`scripts/archive_search.py` hardcodes `/home/callard/shannon` and could not run on this
macOS checkout; the same terms were run as read-only SQLite FTS5 `MATCH` queries against
`memory/ARCHIVE_INDEX.sqlite`. Prior IPR uses found: Stage 22 cycle2 `wedge_d`, charter_p1
`anatomy_c7_ladder.py`, cycle33 `option1_markov_hypercontractivity.py`, Stage 41
`M2_SPECTRAL_PRIMAL_AND_CUBE_GEOMETRY.md`, Stage 29 `BEAT2_HIGH_D_STRESS_PROBE.md`; none
computes this non-principal IPR per-coordinate margin on the staged d=4..7 records.

## Killed / not claimed

- No all-$d$ obstruction is proved; the finite-level excess over $(3/7)^d$ is **not** a
  theorem about $\Theta(C_7)$ and must not be quoted as a bound.
- No record was killed: every staged record has $m_d>(3/7)^d$ and exact-baseline check true.
- The only claim on offer is the finite-level numerical table and its re-runnable evaluator.
