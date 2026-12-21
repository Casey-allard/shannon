# p3-w05 — P3-L4-ENERGY (non-principal full-grid L4 additive-energy ratio)

**Status: `numerical`.** Gate-passing Species-1 candidate for adversarial verification only.
No Θ(C₇) upper bound, no corridor movement, no all-d theorem is claimed.

## Deliverables

- Candidate: `../../candidates_lead/P3-L4-ENERGY/`
  - `manifest.json` (candidate_id `P3-L4-ENERGY`, species `species1`)
  - `evaluate.py` (standalone evaluator; walks up to `lakefile.toml`)
  - `output.json` (exact captured evaluator stdout)
  - `gate_result.json` (frozen gate output: `passed: true`, 20/20 checks, `failed_checks: []`)
- Worker copies: this directory (`script.py` is byte-identical to `evaluate.py`; `output.json`,
  `manifest.json`, `gate_result.json` are exact copies; `submission.json`).

## Definition

For a code $I \subset \mathbb{Z}_7^d$ of size $M=|I|$ with indicator $x=1_I$,

$$\hat{x}(\chi)=\sum_{v\in I} e^{-2\pi i\,\langle\chi,v\rangle/7}
\quad\text{(unnormalised DFT on all }7^d\text{ frequencies, numpy \texttt{fftn})},$$

$$R(I)=\frac{1}{M^4}\sum_{\chi\neq 0}|\hat{x}(\chi)|^4
=\frac{E_{\mathrm{add}}^{L4}(I)}{M^4}-1,
\qquad E_{\mathrm{add}}^{L4}(I):=\sum_{\chi\in\mathbb{Z}_7^d}|\hat{x}(\chi)|^4
=7^d\#\{a+b=c+d:\ a,b,c,d\in I\}.$$

The principal term is $|\hat{x}(0)|^4=M^4$. The certified margin at dimension $d$ is the
**minimum over the staged record codes at that $d$**:
$R_d=\min_{I}R(I)$. Direction: `higher_is_better`; dimensionless ratio.

## Inputs and exact audits

All codes loaded from their stored coordinate files (paths resolved from the repository root):

| record | d | M | seed file | independence audit | R(I) |
|---|---|---|---|---|---|
| M108_d4 | 4 | 108 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` | 108 unique, adjacent_pairs=0, Parseval=1.0 | 3.4116637300753987 |
| M367_d5 | 5 | 367 | `.../seeds/seed_d5_367.txt` | 367 unique, adjacent_pairs=0, Parseval=1.0 | 5.183431007024935 |
| M1109_d6 | 6 | 1109 | `.../seeds/seed_d6_1109.txt` | 1109 unique, adjacent_pairs=0, Parseval=1.0 | 3.2865403012248553 |
| M3670_d7 | 7 | 3670 | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` | 3670 unique, adjacent_pairs=0, Parseval=1.0 | 13.288909234401403 |
| M3686_d7 | 7 | 3686 | `.../seeds/seed_d7_3686.txt` | 3686 unique, adjacent_pairs=0, Parseval=1.0 | 7.349088025258195 |

Independence is verified in the evaluator directly from the coordinates: the unnormalised
DFT gives the autocorrelation $r(e)=\#\{(a,b)\in I^2:b-a=e\}$ by inverse FFT; after rounding
(residual $<10^{-6}$) the sum over $e\in\{0,\pm1\}^d$ must equal exactly $M$ (only $e=0$
contributes). All five codes pass with 0 adjacent pairs. Parseval $\sum_\chi|\hat{x}(\chi)|^2/(7^dM)=1$
and $\hat{x}(0)=M$ are also checked.

## Output

```json
{"species": "species1", "metric_name": "nonprincipal_l4_additive_energy_ratio", "direction": "higher_is_better", "values": {"d4": 3.4116637300753987, "d5": 5.183431007024935, "d6": 3.2865403012248553, "d7": 7.349088025258195}}
```

| d | R_d | (3/7)^d | excess |
|---|---|---|---|
| 4 | 3.4116637300753987 | 0.033735943356934604 | 3.377927786718464 (advisory; gate requires d=5,6,7) |
| 5 | 5.183431007024935 | 0.014458261438686257 | 5.168972745586249 |
| 6 | 3.2865403012248553 | 0.0061963977594369675 | 3.2803439034654183 |
| 7 | 7.349088025258195 | 0.0026555990397587 | 7.346432426218436 |

Check that these agree with `canonical_stats.json`: `l4_energy_over_M4` minus 1 gives
3.411663730075399, 5.183431007024936, 4.286540301224855→3.286540301224855,
14.288909234401403→13.288909234401403 (M3670), 8.349088025258194→7.349088025258194 (M3686);
differences are at the $\sim10^{-15}$ floating-summation level only.

## Gate

Run from `pod3_globald/`:

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-L4-ENERGY
```

Harness result: evaluator exit 0 in 2.747 s (gate's own run: 2.252699 s), gate exit 0,
`gate_passed: true`, `failed_checks: []` (20/20 checks). Gate version `2026-12-20-v2`.
Evaluator stdout is only the one JSON object above. Standalone run ~1.9 s.

## What is proved / what is only numerical

- **Checked (exact integer audit in the evaluator):** each of the five stored coordinate
  sets is an independent set of $C_7^{\boxtimes d}$ (0 adjacent pairs), has size M, and
  satisfies Parseval = 1 and $\hat{x}(0)=M$.
- **Numerical (double-precision FFT):** the five ratios $R(I)$ and their per-d minima.
  These are finite-level evaluations on the staged record codes, not exact rational arithmetic
  and not universal statements over all independent sets.
- **Not claimed:** no lower bound for arbitrary independent sets of size $(\vartheta(C_7)-\varepsilon)^d$,
  no $\Theta(C_7)$ bound or corridor movement, no monotone-in-d law (the per-d minimum goes
  5.183 → 3.287 from d=5 to d=6 and is controlled at d=7 by M3686, with M3670 at 13.289).

## What was killed / honest limits

- The gate comparison $R_d>(3/7)^d$ is weak: $R_d$ is $O(1)$ on these records while
  $(3/7)^d\to0$, so it passes trivially; the gate is necessary, not sufficient for a proof.
- Reading $R_d$ as an asymptotic obstruction is killed by the data: non-monotone values and
  only five fixed codes; moreover historical Gate G1 controls (twisted/switch $C_5^{2m}$
  crystals) show additive-energy-based quantities can decay to the random floor while
  achieving $\vartheta$, and Keyed Selection preserves $E/|I|^3$ exactly (Stage 26 Cycle 3).
- Local $U^2$ Cauchy–Schwarz lower bound is vacuous as recorded in Bucket 12; this candidate
  is a packaged full-grid **measurement**, not a derivation of a new inequality.

## Prior art (queries actually run; grep/rg over research/ excluding runs/round1/pod*)

1. `additive energy|additive_energy|E_add|...|fourth Fourier moment|U^3` in `research/01_spectral_and_upper_atlas`
2. `additive energy|additive_energy|E_add|fourth Fourier moment|sum |xhat|^4` in `research/02_discovery_stages`
3. `nonprincipal|non-principal|non-DC|additive energy|fourth moment` in `research/04_specialized_attacks`
4. same pattern in `research/05_exact_theta_stages`
5. `rg -l --glob '!runs/round1/pod*/**' 'exp100|exp101|exp111|nonprincipal|non-principal'` on the campaign

Key hits: `MASTER_OBSTRUCTION_MAP_2026-12-20.md` Bucket 12 (exact $E_{add}/|I|^3$ and $U^3$
for $d\le3$, vacuous $L^4$ CS bound $(3/7)^d$, record $E_{add}$ growing to 13.69× random at
d=7) and Bucket 18 (exp111 high-d FFT record codes); `research/04_specialized_attacks/
stage25_theta_c7` (additive energy as Gate-G1-failing invariant; Twisted C5; J4/S8/S16);
`research/05_exact_theta_stages/stage36...` (record additive energy $E(C)/|C|^3$ measured,
≈(4–8)·0.474^d) and `stage26_theta_c7/dual/CYCLE3_KEYED_SELECTION.md` (normalized additive
energy preserved). Closest buckets: **[12, 18, 26]**; novelty is the packaging of the exact
full-grid non-principal fourth moment on the five staged records, not a claim against the
closed mechanisms.
