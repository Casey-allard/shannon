# p3_w18 — Exact $E_{\text{add}}$, Gowers $U^3$, $B_0$-Suppression & Chiral Scaling ($d = 4..7$)

## Status & Scope
- **Type:** Diagnostic exact measurement (`is_candidate: false`, `gate_passed: false`).
- **Exact arithmetic (`computer-assisted (exact arithmetic)`):** zero-conflict & duplicate verification, $E_{\text{add}}(I)$, Gowers $U^3$ 3-cube count $Q_3(I) = \sum_h E_{\text{add}}(I \cap (I - h))$, non-degenerate $Q_3^{\ne 0}(I) = Q_3 - 3E_{\text{add}} + 3|I|^2 - |I|$, `max_r_nz`, `max_refl`, exact `3-AP` (`x+y=2z`) and `Fano-Galois` (`x+2y+4z=0`) triple counts, heavy $b=1$ $\mathbb{F}_7$-rank, and `inj_axes` injectivity.
- **Numerical (float64 FFT, verified autocorr integer error $\le 2.3\times 10^{-12}$):** $B_0 = \{0,\pm 1,\pm 2\}^d$ Parseval mass, actual & zero-phase $h_{B_{\ge 1}}^2$ leakage, $S_3$ efficiency, chiral concentration (`chiral_metric.py` convention), coordinate sign-flip $L^1$ asymmetry, and empirical null baselines.
- **Not proved / killed as upper-bound routes:** Consistent with **Buckets 12, 18, and 22** of `MASTER_OBSTRUCTION_MAP_2026-12-20.md`, none of these diagnostics alone gives an upper bound on $\Theta(C_7)$: zero-phase $B_0$-leakage itself decays as $(5/7)^d$, $S_3$-efficiency falls to `0.0827` (`d6_1109`) and `0.1003` (`d7_3686`), and $E_{\text{add}}$/$U^3$ are non-monotone across the five staged witnesses.

## Main Table — Five Staged Record Codes (all `unique=M, duplicates=0, conflicts=0`)

| Code | $d$ | $M$ | `inj` | $E_{\text{add}}/M^3$ | vs $M^4/N$ | $U^3=Q_3/M^4$ | $U^3_{\text{nd}}/M^4$ | $B_0\setminus 0$ mass | $(5/7)^d$ | Leak (actual) | Leak (zp) | $(5/7)^d$/Leak | $S_3$ eff | Chiral (wtd) | Flip $L^1$ | $b=1$ share (rk) |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `d4_108` | 4 | 108 | `[3]` | 0.204050 | 4.54× | 0.014826 | 0.009414 | 0.07250 | 0.26031 | 0.08335 | 0.26897 | 3.12× | 0.40621 | 5.4389 | 0.7129 | 63.72% (4/4) |
| `d5_367` | 5 | 367 | `[]` | 0.134281 | 6.15× | 0.004789 | 0.003713 | 0.06058 | 0.18593 | 0.06434 | 0.18965 | 2.89× | 0.25546 | 8.5055 | 0.6961 | 53.27% (5/5) |
| `d6_1109` | 6 | 1109 | `[5]` | 0.027388 | 2.91× | 0.000116 | 0.000044 | 0.04435 | 0.13281 | 0.04422 | 0.13428 | 3.00× | 0.08266 | 5.7483 | 0.5148 | 38.66% (6/6) |
| `d7_3670` | 7 | 3670 | `[6]` | 0.060995 | 13.69× | 0.000611 | 0.000562 | 0.01749 | 0.09486 | 0.01779 | 0.08778 | 5.33× | 0.16283 | 14.9289 | 0.6545 | 19.67% (7/7) |
| `d7_3686` | 7 | 3686 | `[]` | 0.037369 | 8.35× | 0.000288 | 0.000258 | 0.02046 | 0.09486 | 0.02056 | 0.09291 | 4.61× | 0.10027 | 13.7675 | 0.6366 | 24.19% (7/7) |

Exact integer values:
- `d4_108`: $E_{\text{add}} = 257{,}044$, $Q_3 = 2{,}017{,}024$, $Q_3^{\ne 0} = 1{,}280{,}776$ (`3-AP=788 (1.5019x)`, `Fano=552 (1.0521x)`).
- `d5_367`: $E_{\text{add}} = 6{,}637{,}643$, $Q_3 = 86{,}873{,}613$, $Q_3^{\ne 0} = 67{,}364{,}384$ (`3-AP=4491 (1.5270x)`, `Fano=2800 (0.9520x)`).
- `d6_1109`: $E_{\text{add}} = 37{,}354{,}861$, $Q_3 = 174{,}752{,}289$, $Q_3^{\ne 0} = 66{,}376{,}240$ (`3-AP=14701 (1.2681x)`, `Fano=13007 (1.1219x)`).
- `d7_3670`: $E_{\text{add}} = 3{,}015{,}012{,}030$, $Q_3 = 110{,}923{,}718{,}820$, $Q_3^{\ne 0} = 101{,}919{,}085{,}760$ (`3-AP=117500 (1.9576x)`, `Fano=65239 (1.0869x)`).
- `d7_3686`: $E_{\text{add}} = 1{,}871{,}432{,}138$, $Q_3 = 53{,}205{,}914{,}928$, $Q_3^{\ne 0} = 47{,}632{,}374{,}616$ (`3-AP=104994 (1.7266x)`, `Fano=68894 (1.1329x)`).

## Null Baselines (Honest Size Distinction)

Random greedy maximal independent sets (valid independent sets in $C_7^{\boxtimes d}$, **smaller** than record $M$):

| $d$ | $n$ | $\overline{M}_{\text{MIS}}$ | $E_{\text{add}}/M^3$ | $U^3$ | $U^3_{\text{nd}}$ | $B_0\setminus 0$ | Leak (actual) | Leak (zp) | $S_3$ eff | Chiral (wtd) | Flip $L^1$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 10 | 81.6 | 0.060205 | 0.001771 | 6.66e-6 | 0.13235 | 0.13537 | 0.26882 | 0.19416 | 2.7306 | 0.4258 |
| 5 | 5 | 241.6 | 0.023117 | 0.000236 | 1.76e-7 | 0.11258 | 0.11180 | 0.18919 | 0.10409 | 3.3551 | 0.4272 |
| 6 | 3 | 706.3 | 0.008918 | 0.000032 | 3.38e-9 | 0.09001 | 0.08950 | 0.13410 | 0.05794 | 4.0520 | 0.4257 |
| 7 | 2 | 2032.0 | 0.003467 | 0.000004 | 8.84e-11 | 0.07178 | 0.07155 | 0.09545 | 0.03310 | 4.7461 | 0.4278 |

Size-matched uniform random subsets (exact record $M$, **not** independent sets) match the analytical hypergeometric $E_{\text{add}}$ formula, have $B_0$-mass $\approx (5/7)^d$, $B_0$-suppression $\approx 1.00\times$, chirality `2.766 / 3.370 / 4.052 / 4.745 / 4.711` (indistinguishable from random greedy MIS), and flip $L^1 \approx 0.428$.

## Key Structural Findings
1. **Exact phase-driven $B_0$-suppression persists uniformly across all 5 codes:** zero-phase $B_0$-leakage sits right on $(5/7)^d$ for record codes, random MIS, and uniform random subsets alike, whereas actual signed $B_0$-mass and leakage are suppressed **2.9–5.4× below $(5/7)^d$** on the record codes (`1.3–2.0×` on random MIS, `1.0×` on uniform random).
2. **Non-monotonicity of additive energy and $U^3$:** `d6_1109` (`witness_wa_d6_func_1109.txt`) drops sharply below both `d5_367` and `d7_3670/3686` on $E_{\text{add}}/M^3$ (`2.91×` lead), $U^3$ (`0.000116`, $U^3_{\text{nd}}=0.000044$), $S_3$ efficiency (`0.0827`), chirality (`5.75×`), and flip $L^1$ (`0.515`, with axis 4 at `0.247`), proving high-$d$ champions need not become monotonically more Bohr/additive-energy concentrated. (Its chiral ratio differs from the alternate `seed_d6_1109` witness `7.4886` recorded in `chiral_nonproduct_d6_d7`.)
3. **Full-rank chirality & $b=1 \to b=2,3$ spectral migration:** Heavy $b=1$ modes ($|\hat{x}| \ge 0.30M$) have full $\mathbb{F}_7$-rank $d/d$ in all 5 codes, and record chirality exceeds random MIS by **1.42–3.15×** even while $b=1$ share drops from `63.7%` ($d=4$) to `19.7%` (`d7_3670`) / `24.2%` (`d7_3686`).
4. **Reproduction checks passed:** `C_5^2` (`E/M^3 = 1, U^3 = 1`), `C_7^1` (`19/27, 11/27`), hypergeometric `N=7, M=3` (`17.4` exact), `d7_3670` (`13.69×` lead $E_{\text{add}}$, `8.78%` zero-phase leakage), `d7_3686` (`0.1003` $S_3$ efficiency, `13.7675×` chirality, `1.7266×` 3-AP, `1.1329×` Fano), full exact pure-Python vs C match on `d4_108`, and 11-shift FFT cross-check match on `d5_367`, `d6_1109`, `d7_3670`, `d7_3686`.

## Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w18/script.py
```
`script.py` compiles its temporary pthread C helper inside `tempfile.TemporaryDirectory()`, leaving zero compiled binaries on disk.
