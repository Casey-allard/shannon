# p4_w23 — Property-P Counterexample Test Harness

Standalone, fast Python harness (`script.py`) for Pod 4 / Pod 6 to test any property-P claim on ANY `JSON` or `TXT` witness $I \subseteq \mathbb{Z}_q^d$ (default $q=7$, auto-detected for $C_5$/$C_7$ files) in seconds. Not a Species 1 or Species 2 upper-bound candidate (`is_candidate: false`).

## Usage

```bash
# Default suite: 5 staged C_7 record codes + 7 calibration & adversarial controls (28/28 selftests, 6.27s)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --json-out output.json

# Bulk sweep mode (skip U^3; all 12 witnesses in < 0.8s)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --no-u3 --files w1.json w2.txt

# Property-P predicate assertion mode (exit 0 if all pass, 1 if any fail)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --no-u3 \
  --files research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt \
  --check "basic.is_independent_set == True" \
  --check "fourier.max_abs_xhat_over_M >= 0.69" \
  --check "bohr_rank.heavy_b1_0p25_rank == basic.d" \
  --check "holes.cube_packing_exact == True"
```

## Properties Evaluated

1. **Basic validity & rate:** `d`, `q`, `M`, duplicate count, exact integer independence (`conflicts == 0` via exact shift-add cube convolution `y = 1_{0,1}^d * x <= 1`), $M^{1/d}$, $\log_2(M)/d$, density, and gap to $\vartheta(C_q)^d$.
2. **Full $q^d$-point exact FFT spectrum** (for $q^d \le 10^7$): `max|xhat|/M` (`chi != 0`, `B_0\{0}`, `B>=1`), 1D/2D marginal maxima, `L4` moments, `b`-shell Parseval ($b(\chi)=\#\{j:\chi_j\in\{\pm\lfloor q/2\rfloor\}\}$), Hamming-weight shell Parseval, max single-coordinate 3-coset slab (vertex count and non-principal Parseval mass), top-10 modes.
3. **Bohr rank:** Exact $\mathbb{F}_q$ Gaussian-elimination rank and counts of heavy `b=1` and heavy non-principal modes at thresholds $\tau \in \{0.15, 0.20, 0.25, 0.30, 0.40, 0.50\}$.
4. **Additive combinatorics:** Exact $E_{\text{add}} = \frac{1}{q^d}\sum_\chi |\hat{x}|^4$ and $E_{\text{add}}/M^3$; Gowers $U^3 = \frac{1}{M^4}\sum_h E_{\text{add}}(I \cap (I-h))$ (exact when work $\le 2\times 10^6$, otherwise exact $h=0$, $r_h \in \{1,2\}$, top-32 largest shifts + stratified sampling with finite-population-corrected `U3_stderr` and `U3_exact: false`); exact $|I-I|$, $|I+I|$, doubling $K$, and `B_0`-conflict-free verification.
5. **$B_0$-leakage:** Exact `b0_nonprincipal_share` vs $((q-2)/q)^d$, exact coherent vs incoherent $(h_{B_{\ge 1}} * h_{B_{\ge 1}})$ leakage energy into $B_0\setminus\{0\}$, phase-suppression ratio, and $S_3$ cross-coherence.
6. **Optimal-face Booleanity:** Exact $\Phi_d, \Psi_d, E_{\text{edge}}$ (normalized at both $M$ and $\vartheta^d$), Lovász balance identity check, and pure $g$-Parseval ratio.
7. **Chirality & symmetry:** Reflection overlap $|I \cap (-I)|/M$, exact max shifted overlap $\max_t |I \cap (t-I)|/M$ (from $r_{I+I}$), and centrosymmetry detection.
8. **Hole density:** Exact $2^d$-cube packing $S = I + \{0,1\}^d$, hole set $U = \mathbb{Z}_q^d \setminus S$, $|U|/q^d$, exact packing check $|S|=2^d M$, and 1D-line hole min/max/mean.
9. **Linearity & slice structure:** Exact translation stabilizer order and $\mathbb{F}_q$-rank, number of cosets, $\mathbb{F}_q^\times$ scaling stabilizer order, exact affine rank & affine-subspace check, pure function-graph check along all coordinates, and per-coordinate 1D-slice min/max/empty-slice counts.

## Default Suite Results (`output.json`, 28/28 Selftests PASS, 6.266s)

| Witness | $q,d,M$ | Ind | Rate | `max\|x\|/M` | `b0%` | `b1%` | `b1..3%` | `3cos_np%` | `hb1 rk (0.25)` | `E_add/M^3` | `U^3` (exact?) | `chir` | `hole%` | Empty | `t(s)` |
|---|---:|:---:|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| `d4_108` | 7,4,108 | OK | 3.2237 | 0.6824 | 7.25 | 63.72 | 92.51 | 46.12 | 4/4 (32) | 0.2040 | 0.014826 (T) | 0.019 | 28.03 | 0 | 0.03 |
| `d5_367` | 7,5,367 | OK | 3.2579 | 0.6810 | 6.06 | 53.27 | 91.50 | 44.03 | 5/5 (50) | 0.1343 | 0.004797±1.9e-5 (F) | 0.082 | 30.12 | 0 | 0.13 |
| `d6_1109` | 7,6,1109 | OK | 3.2173 | 0.5274 | 4.44 | 38.66 | 89.06 | 46.69 | 6/6 (52) | 0.0274 | 0.000127±7.6e-6 (F) | 0.004 | 39.67 | 0 | 0.18 |
| `d7_3670` | 7,7,3670 | OK | 3.2303 | 0.7113 | 1.75 | 19.67 | 88.44 | 47.38 | 7/7 (66) | 0.0610 | 0.000751±8.2e-5 (F) | 0.007 | 42.96 | 0 | 3.56 |
| `d7_3686` | 7,7,3686 | OK | 3.2323 | 0.6925 | 2.05 | 24.19 | 89.37 | 45.92 | 7/7 (70) | 0.0374 | 0.000353±5.7e-5 (F) | 0.001 | 42.71 | 0 | 2.32 |
| `ctrl_C5_sq_linear_5` | 5,2,5 | OK | 2.2361 | 1.0000 | 0.00 | 100.00 | 100.00 | — | 1/2 | 1.0000 | 1.000000 (T) | 1.000 | 20.00 | 0 | 0.00 |
| `ctrl_C5_4d_keyed_flat_25` | 5,4,25 | OK | 2.2361 | 1.0000 | 0.00 | 46.67 | 100.00 | — | 3/4 | 0.3600 | 0.104000 (T) | 0.200 | 36.00 | 0 | 0.00 |
| `ctrl_C7_d1_3` | 7,1,3 | OK | 3.0000 | 0.7490 | 15.85 | 84.15 | 84.15 | — | 1/1 | 0.7037 | 0.407407 (T) | 0.333 | 14.29 | 4 | 0.00 |
| `ctrl_C7_d2_10` | 7,2,10 | OK | 3.1623 | 0.7115 | 8.48 | 84.40 | 91.52 | — | 2/2 | 0.4540 | 0.128000 (T) | 0.100 | 18.37 | 0 | 0.00 |
| `ctrl_C7_d3_linear_7` | 7,3,7 | OK | 1.9129 | 1.0000 | 33.33 | 50.00 | 66.67 | — | 2/3 | 1.0000 | 1.000000 (T) | 1.000 | 83.67 | 0 | 0.00 |
| `ctrl_C7_d5_embedded_empty_slices_108` | 7,5,108 | OK | 2.5508 | 1.0000 | 7.56 | 47.03 | 92.44 | — | 5/5 | 0.2040 | 0.014826 (T) | 0.019 | 79.44 | 6 | 0.03 |
| `ctrl_C7_d2_conflicting_11` | 7,2,11 | BAD | 3.3166 | 0.7160 | 17.74 | 79.34 | 82.26 | — | 2/2 | 0.4230 | 0.109917 (T) | 0.091 | 18.37 | 0 | 0.00 |

## Exact vs. Numerical vs. Closed-Bucket Status

- **Exact / computer-assisted:** Independence check, cube packing and hole counts, 1D-slice counts, translation/scaling stabilizer, affine rank, $\mathbb{F}_q$ Bohr rank, `E_add` (integer), reflection and shifted chirality, and pure function-graph detection. Exact `U^3` for all controls and `d4_108`.
- **Numerical (float64 FFT, Parseval & Lovász rel. err. $< 10^{-10}$):** `max|xhat|/M`, `b`-shell/Hamming Parseval, `B_0`-leakage energies, $S_3$ coherence, and stratified `U^3` for $d \ge 5$ records (strictly marked `U3_exact: false` with `U3_stderr`).
- **Agreement with `MASTER_OBSTRUCTION_MAP_2026-12-20.md`:** `d7_3686` matches §6 E2 identically (`max|xhat|/M = 0.692482`, `b1 = 24.1865%`, `b1..3 = 89.37%`, `3cos_np = 45.92%`, `heavy_b1[0.25] = 70`, `rank = 7/7`) and Bucket 22 (`b0 = 2.0461%`; `d7_3670`: `b0 = 1.7495%`, `3cos_np = 47.38%`). `ctrl_C7_d1_3` matches Bucket 12 (`E_add/M^3 = 19/27 = 0.703704`, `U^3 = 11/27 = 0.407407`). `ctrl_C5_sq_linear_5` matches (`E_add/M^3 = U^3 = 1.0`). The staged `d4_108`, `d5_367`, `d6_1109` files in `stage22/cycle1` are distinct same-size witnesses (small differences vs §6 E2 reflect non-isomorphic files; all are verified 0-conflict independent sets).
- **Closed-bucket relationship:** Diagnostic tool covering Buckets 12, 18, 19, 20, 21, 22 and §6 R1–R3 checks; does not prove an all-$d$ upper bound on $\Theta(C_7)$.
