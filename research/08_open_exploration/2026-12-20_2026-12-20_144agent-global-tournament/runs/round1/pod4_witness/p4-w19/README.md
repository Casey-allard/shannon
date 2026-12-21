# p4-w19 — exact verification + Fourier/Bohr diagnostics for d=7 and d=8 records

**Agent:** `p4-w19` (Pod 4, `pod4_witness`)
**Status:** `numerical` for DFT floats (Parseval residuals reported below); the
zero-conflict independence checks are **exact** Python-integer arithmetic.
**Not a candidate:** `is_candidate=false`, `gate_passed=false`. No asymptotic
upper bound is claimed from any finite record.

## 1. What was run

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4-w19
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
cp captured_output.txt output.json          # byte-identical to captured_output.txt
```

Environment: macOS arm64, Python 3.15.0, numpy 2.5.4 (scipy 1.18.1 not needed),
single CPU process, wall time about 34 s for all eight datasets (dominated by
the three `7^8 = 5,764,801`-entry FFTs and heavy-support ranks).
The script uses only `stdlib + numpy`.

## 2. Exact zero-conflict verification (own standalone bit-mask verifier)

`script.py` parses the explicit coordinate files, rejects wrong-arity lines,
checks duplicates and range `0..6`, and for every vertex `u` computes the
exact integer bit mask
`AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1])`
minus `u` itself; any remaining bit is a conflicting pair. All eight files
pass with **0 conflicting pairs**, 0 duplicates, 0 out-of-range, 0 bad lines.

| dataset | d | M | parsed | unique | dup | oor | conflicting pairs | rate M^(1/d) | pass |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| d4_seed_108 | 4 | 108 | 108 | 108 | 0 | 0 | 0 | 3.223709795 | True |
| d5_seed_367 | 5 | 367 | 367 | 367 | 0 | 0 | 0 | 3.257865967 | True |
| d6_seed_1109 | 6 | 1109 | 1109 | 1109 | 0 | 0 | 0 | 3.217278013 | True |
| d7_seed_3686 | 7 | 3686 | 3686 | 3686 | 0 | 0 | 0 | 3.232272032 | True |
| d7_WIT_STRIKE3_3670 | 7 | 3670 | 3670 | 3670 | 0 | 0 | 0 | 3.230263939 | True |
| d8_stage21_12143 | 8 | 12143 | 12143 | 12143 | 0 | 0 | 0 | 3.239968213 | True |
| d8_venn_12119 | 8 | 12119 | 12119 | 12119 | 0 | 0 | 0 | 3.239167066 | True |
| d8_WIT_STRIKE3_12111 | 8 | 12111 | 12111 | 12111 | 0 | 0 | 0 | 3.238899709 | True |

SHA-256 of the exact input files (also copied verbatim under `inputs/`; the
sibling `../data/` copies were re-hashed at run time and match):

```
d4_seed_108            fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20
d5_seed_367            d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0
d6_seed_1109           57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714
d7_seed_3686           a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a
d7_WIT_STRIKE3_3670    49882cd1b4a7c0a50b216db112e5cd0db5a0c6546e0202c48244719bfe2cff54
d8_stage21_12143       79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59
d8_venn_12119          309ed5c74d8652c5a42f2bab4c90e455d449eb1f3f15bf7772ea07dd99f9c1fe
d8_WIT_STRIKE3_12111   48285d23a642ab416863cdc952bc5c310ce21814c9df38c6b381ba11a3e8a3b7
```

## 3. DFT definitions

On `G = Z_7^d` let `x(v) = 1` for `v in I` and `0` otherwise, and define

```
hat x(k) = sum_{v in I} exp(+2*pi*i * (k.v) / 7),   k in Z_7^d.
```

`script.py` computes this as `7^d * numpy.fft.ifftn(x)` (positive exponent;
`fftn` without conjugation differs by `k -> -k`, preserving magnitudes).
All Parseval residuals are at float64 round-off:

| dataset | sum abs(hat)^2 | 7^d * M | abs residual | rel residual |
|---|---:|---:|---:|---:|
| d4_seed_108 | 259307.99999999988 | 259308 | -1.164e-10 | -4.489e-16 |
| d5_seed_367 | 6168168.999999996 | 6168169 | -3.725e-9 | -6.040e-16 |
| d6_seed_1109 | 130472740.99999991 | 130472741 | -8.941e-8 | -6.853e-16 |
| d7_seed_3686 | 3035579497.9999976 | 3035579498 | -2.384e-6 | -7.854e-16 |
| d7_WIT_STRIKE3_3670 | 3022402809.9999976 | 3022402810 | -2.384e-6 | -7.888e-16 |
| d8_stage21_12143 | 70001978542.99994 | 70001978543 | -6.104e-5 | -8.719e-16 |
| d8_venn_12119 | 69863623318.99994 | 69863623319 | -6.104e-5 | -8.736e-16 |
| d8_WIT_STRIKE3_12111 | 69817504910.99994 | 69817504911 | -6.104e-5 | -8.742e-16 |

`DC = hat x(0) = M` (imag part 0 within round-off). Thus the **non-DC**
Parseval energy is `7^d M - M^2`, and the maximum of `|hat x(k)|` over all `k`
is always the DC value `M`; "max non-DC |hat|" below always excludes `k=0`.

Other definitions used in `output.json`:

* Hamming weight `b(k) = #{j : k_j != 0}`, shells `B_b`; shares are reported
  both of total Parseval mass and of non-DC Parseval mass.
* `B0 = {0,±1,±2}^d` (per-coordinate residues `{0,1,2,5,6}`).
* `L4 = sum_k |hat x(k)|^4 = 7^d * E_add`; normalized ratios
  `L4/M^2`, `E_add/M^3 = L4/(7^d M^3)`, `L4/(7^d M^2)` and participation
  ratio `(7^d M^2)/L4` are all stored.
* Effective support: `p_k = |hat x(k)|^2/(7^d M)`, `H = -sum p_k log p_k`,
  `effective support = exp(H)`; the non-DC-renormalized version is also stored.
* Heavy threshold: `S_tau = {k : |hat x(k)| >= tau}`; `F7-rank` is the rank
  over `F_7` of the mode vectors `k` as rows in `F_7^d` (computed by exact
  modular Gaussian elimination).
* 3-consecutive-coset concentration: for a character `k`, let
  `n_c = #{v in I : k.v = c mod 7}` (the seven cosets of `ker k`); define
  `T(k) = max_c (n_{c-1} + n_c + n_{c+1}) / M`.
* Best `F7`-linear basis `b=1` energy:
  `max over F7-bases f_1..f_d of sum_i sum_{a=1}^6 |hat x(a f_i)|^2 / (7^d M - M^2)`.
  For a dual vector `f`, put `W(f)=sum_{a=1}^6 |hat x(a f)|^2`. A basis
  `f_1..f_d` has adapted-coordinate weight-one modes `{a f_i}`, so its `b=1`
  energy is `sum_i W(f_i)`. Since `W(a f)=W(f)`, the exact maximum is a
  maximum-weight linear-matroid basis problem and greedy over all nonzero
  `f` solves it exactly.

## 4. Main numerical table (all eight datasets)

`max_nonDC` means `max_{k != 0} |hat x(k)| / M`; `T(k*)` is the 3-consecutive
share of the dominant non-DC character `k*`; `b1 std` is the standard-basis
`b=1` non-DC Parseval share; `b1 max basis` is the maximum over **all**
F7-linear bases defined above; `B0 nonDC` excludes DC from the numerator and
denominator; `EffSupp` is `exp(H)` over all modes; `L4/M^2` and `Eadd/M^3`
are the normalized L4 ratios; `Heavy0.2` is the non-DC energy share of
`|hat| >= 0.2 M`.

| dataset | d | M | max nonDC | dominant k* | T(k*) | b1 std | b1 max basis | B0 nonDC | EffSupp | L4/M^2 | Eadd/M^3 | Heavy0.2 |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| d4_seed_108 | 4 | 108 | 0.684613 | [0,1,6,3] | 0.907407 | 0.000420 | 0.180759 | 0.069286 | 338.2 | 51457.646 | 0.198442 | 0.653779 |
| d5_seed_367 | 5 | 367 | 0.674063 | [0,1,3,6,1] | 0.888283 | 0.000163 | 0.101835 | 0.059929 | 1503.3 | 832840.139 | 0.135022 | 0.498148 |
| d6_seed_1109 | 6 | 1109 | 0.679184 | [0,0,0,0,0,3] | 0.932372 | 0.009970 | 0.030461 | 0.038689 | 16116.8 | 5271934.472 | 0.040406 | 0.243806 |
| d7_seed_3686 | 7 | 3686 | 0.692482 | [0,0,0,0,0,1,3] | 0.892838 | 0.000965 | 0.022241 | 0.020461 | 51943.1 | 113435685.968 | 0.037369 | 0.239234 |
| d7_WIT_STRIKE3_3670 | 7 | 3670 | 0.774094 | [0,0,0,0,0,1,4] | 1.000000 | 0.001110 | 0.030290 | 0.019250 | 21403.2 | 204147928.319 | 0.067545 | 0.362692 |
| d8_stage21_12143 | 8 | 12143 | 0.607904 | [1,1,3,0,0,0,0,0] | 0.839825 | 0.000176 | 0.011459 | 0.012001 | 266616.5 | 1487653817.103 | 0.021252 | 0.131392 |
| d8_venn_12119 | 8 | 12119 | 0.701608 | [1,1,3,0,0,0,0,0] | 0.925736 | 0.000228 | 0.014649 | 0.012320 | 168800.5 | 2144469184.509 | 0.030695 | 0.183032 |
| d8_WIT_STRIKE3_12111 | 8 | 12111 | 0.672183 | [1,0,1,1,4,0,0,0] | 0.880109 | 0.000129 | 0.013434 | 0.010187 | 167413.4 | 1927726029.282 | 0.027611 | 0.153714 |

Full per-dataset data (all b shells, B0 variants, entropy bits, all heavy
thresholds with counts/ranks, top-20 modes with phases, basis lists, etc.)
are in `output.json`; exact verification records are under each dataset's
`exact_verification` key.

### Hamming-weight shells (standard basis, non-DC Parseval shares)

| dataset | b=0 | b=1 | b=2 | b=3+ |
|---|---:|---:|---:|---:|
| d4_seed_108 | 0.047100 | 0.000420 | 0.029163 | 0.970417 |
| d5_seed_367 | 0.022324 | 0.000163 | 0.002389 | 0.997448 |
| d6_seed_1109 | 0.009516 | 0.009970 | 0.000798 | 0.989232 |
| d7_seed_3686 | 0.004496 | 0.000965 | 0.015610 | 0.983425 |
| d7_WIT_STRIKE3_3670 | 0.004476 | 0.001110 | 0.016822 | 0.982068 |
| d8_stage21_12143 | 0.002111 | 0.000176 | 0.005866 | 0.993958 |
| d8_venn_12119 | 0.002107 | 0.000228 | 0.005331 | 0.994440 |
| d8_WIT_STRIKE3_12111 | 0.002105 | 0.000129 | 0.007209 | 0.992662 |

(`b=0` shell is only the DC mode; its non-DC share is formally DC energy /
non-DC energy and is listed for completeness. Total-Parseval shares are in
`output.json`.)

### B0 share (all `B0 = {0,±1,±2}^d` modes)

| dataset | B0 nonDC (DC removed from numerator) | B0 total Parseval share |
|---|---:|---:|
| d4_seed_108 | 0.069286 | 0.111151 |
| d5_seed_367 | 0.059929 | 0.080457 |
| d6_seed_1109 | 0.038689 | 0.047750 |
| d7_seed_3686 | 0.020461 | 0.024845 |
| d7_WIT_STRIKE3_3670 | 0.019250 | 0.023621 |
| d8_stage21_12143 | 0.012001 | 0.014082 |
| d8_venn_12119 | 0.012320 | 0.014397 |
| d8_WIT_STRIKE3_12111 | 0.010187 | 0.012267 |

## 5. Heavy-mode support, F7 ranks, and top modes

Heavy supports are nested as threshold decreases. Representative absolute
threshold grid (`|hat x(k)| >= t*M`); full count/share/rank data for all `t`
and for relative thresholds `rho*max_nonDC` are in `output.json`.

| dataset | t=0.6 count,rank | t=0.5 | t=0.4 | t=0.3 | t=0.2 | t=0.1 | t=0.05 |
|---|---|---|---|---|---|---|---|
| d4_seed_108 | 9, **4/4** | 17, 4 | 33, 4 | 51, 4 | 81, 4 | 301, 4 | 927, 4 |
| d5_seed_367 | 11, **5/5** | 23, 5 | 61, 5 | 87, 5 | 137, 5 | 561, 5 | 2191, 5 |
| d6_seed_1109 | 3, 1/6 | 5, 2/6 | 15, **6/6** | 83, 6 | 319, 6 | 1459, 6 | 6099, 6 |
| d7_seed_3686 | 5, 2/7 | 17, **7/7** | 31, 7 | 189, 7 | 603, 7 | 2737, 7 | 11841, 7 |
| d7_WIT_STRIKE3_3670 | 17, **7/7** | 49, 7 | 151, 7 | 331, 7 | 737, 7 | 3035, 7 | 11219, 7 |
| d8_stage21_12143 | 3, 1/8 | 19, **8/8** | 33, 8 | 211, 8 | 767, 8 | 4849, 8 | 23869, 8 |
| d8_venn_12119 | 15, 7/8 | 25, **8/8** | 97, 8 | 277, 8 | 983, 8 | 5395, 8 | 25393, 8 |
| d8_WIT_STRIKE3_12111 | 13, 6/8 | 27, 7/8 | 91, **8/8** | 201, 8 | 877, 8 | 6191, 8 | 25815, 8 |

For the assigned records, the energy share of the `t=0.2` heavy shell is
0.239234 (d7 3686), 0.362692 (d7 WIT 3670), 0.131392 (d8 12143), 0.183032
(d8 12119), 0.153714 (d8 12111).

**Important definition distinction:** the `weight1_mode_count, weight1_subset_f7_rank`
columns in `output.json` show that the **standard-basis Hamming-weight-1**
subset of each heavy shell is far from full rank (0 at high thresholds;
at `t<=0.2` at most rank 2/7 or 3/8). It is the *full* heavy support that has
rank `d/d` once the threshold is low enough. So a literal reading of the map's
"heavy b=1 modes have full F7-rank d/d" is **not** what the staged spectra
show in their standard coordinates. The two-loop check is explicitly stored so
this cannot be confused: full rank belongs to the whole heavy support, not to
its weight-1 part.

### Top non-DC modes (see `output.json` for all top 20 including phases)

* `d7_WIT_STRIKE3_3670`: dominant pair `[0,0,0,0,0,6,3]` / `[0,0,0,0,0,1,4]`
  with `|hat|/M = 0.774094`, followed by five weight-4 pairs around
  `0.6466-0.6722`. For the dominant character the phase histogram is
  `[1101, 0, 0, 0, 0, 1101, 1468]` (only residues `{5,6,0}` occur), hence
  `T = 1.000000` (100% of the code lies in 3 consecutive cosets of `ker k*`).
* `d8_stage21_12143`: top pair `[6,6,4,0,0,0,0,0]` / `[1,1,3,0,0,0,0,0]`
  with `|hat|/M = 0.607904`, then `[1,3,6,...]` 0.581770, `[3,6,6,...]`
  0.568051, and weight-4 modes starting `[0,0,0,6,0,4,6,1]` at 0.560543.
* `d8_venn_12119`: same top mode pattern as 12143 but larger amplitudes:
  `[1,1,3,0,0,0,0,0]` at 0.701608, `[0,0,0,1,3,6,6,0]` at 0.651608, etc.
* `d8_WIT_STRIKE3_12111`: top non-DC modes are exactly the `d7_WIT_STRIKE3_3670`
  modes padded with one extra trailing zero coordinate, with identical
  amplitudes: `[1,0,1,1,4,0,0,0]` at 0.672183, `[4,6,0,6,6,0,0,0]` at
  0.664566, `[6,6,3,1,0,0,0,0]` at 0.661760, etc.

Structural contrast: `d8_WIT_STRIKE3_12111` carries the same heavy-mode
pattern as the d7 WIT code (consistent with its product-lift origin);
`d8_stage21_12143` and `d8_venn_12119` share a different, three-coordinate
heavy block and similar secondary weight-4 clusters, differing mainly in
amplitude (0.608 vs 0.702 at the top mode). `d7_WIT_STRIKE3_3670` is much
more strongly Bohr-concentrated (`T=1`, `max/M=0.774`) than `d7_seed_3686`
(`T=0.893`, `max/M=0.692`).

## 6. Audit of MASTER_OBSTRUCTION_MAP §5 claims (explicit definitions)

### 6.1 "heavy max|xhat| ≈ 0.65-0.71" over d=4..7 records

Using `max_{k != 0} |hat x(k)| / M` on the staged seed records d=4..7:

```
d4 0.684613, d5 0.674063, d6 0.679184, d7_seed 0.692482   -> all inside [0.65, 0.71]
```

This part is reproduced (provided `|xhat|` is normalized by `M`, and DC is
excluded; otherwise `max |hat| = M` and `max/M = 1`). The statement is **not**
uniform over all record variants: `d7_WIT_STRIKE3_3670` is `0.774094` (above
the interval), and at d=8: `12143 = 0.607904` (below), `12119 = 0.701608`
(inside), `12111 = 0.672183` (inside).

### 6.2 "full F7-rank d/d of heavy modes"

* For the four staged seed records d=4..7, the full heavy support reaches
  rank `d/d` at the first absolute thresholds: d4 at `t=0.6` (9 modes), d5 at
  `t=0.6` (11), d6 at `t=0.4` (15), d7 at `t=0.5` (17). So at moderate
  threshold the support of heavy modes spans `F_7^d` for every d=4..7 seed.
* The three assigned d=8 codes **also have full rank 8/8**: `12143` first at
  `t=0.5` (19 modes), `12119` at `t=0.5` (25 modes), `12111` at `t=0.4`
  (91 modes); all three stay rank 8/8 down to `t=0.05`.
* The literal "b=1 modes" subset does **not** have full rank in the standard
  basis (see §5); this is a definition difference that must be stated.

### 6.3 "B1 Parseval share 63.4% -> 24.2% over d=4..7"

This is **not reproduced** by standard-basis Hamming-weight `b=1` non-DC
Parseval shares. Our values for the d=4..7 seed records are
`0.000420, 0.000163, 0.009970, 0.000965` (0.042%, 0.016%, 0.997%, 0.097%).
Even optimizing over **every** `F7`-linear dual basis, the maximum possible
`b=1` share is only `0.180759, 0.101835, 0.030461, 0.022241`
(18.08%, 10.18%, 3.05%, 2.22%) for d=4..7. Thus no `F7`-linear change of
coordinates can turn the quoted 63.4%->24.2% into a Hamming-weight-1
Parseval statement on these staged seeds. We record this as an unresolved
definition/normalization difference (or possibly a different witness set in
the external exp111 run); we do not claim the map's number is wrong under
its own unnamed definition.

One nearby quantity that does interpolate similarly is the **heavy-tail
energy share** at `|hat x(k)| >= 0.2 M`: `0.653779, 0.498148, 0.243806,
0.239234` for d=4..7 seeds (65.4%, 49.8%, 24.4%, 23.9%). If "B1 Parseval
share" in exp111 meant such a heavy-shell share rather than Hamming weight 1,
the d=6,d=7 endpoints are close to 24.2%, while d=4 is about 2 points above
63.4%; we cannot confirm this from the map text alone.

### 6.4 "88-93% mass in 3 consecutive cosets"

With the explicit definition `T(k*)` above (dominant non-DC character `k*`,
mass of `I` in the best 3 consecutive residue classes of `k*.v`), the d=4..7
seed records give `0.907407, 0.888283, 0.932372, 0.892838` = 90.7%, 88.8%,
93.2%, 89.3%, all inside the quoted 88-93% band. For the assigned records:

```
d7 3686      0.892838
d7 WIT 3670  1.000000
d8 12143     0.839825
d8 12119     0.925736
d8 12111     0.880109
```

So the "3 consecutive cosets" concentration is strong across all d8 records as
well, but is not uniformly 88-93%: d7 WIT is 100%, d8 12143 is 84%.

## 7. What is exact, what is numerical, and what failed

* **Exact:** all eight zero-conflict verifications (bit-mask integer
  arithmetic); input SHA-256; all set sizes M, counts and F7 ranks (modular
  integer arithmetic).
* **Numerical (float64):** every `hat x(k)` amplitude, energy share, parseval
  sum, entropy, L4, threshold membership. Parseval relative residuals are
  `-4.5e-16` to `-8.8e-16`; top-mode values and rank thresholds are robust to
  these residuals (no mode sits at a threshold boundary in the reported grid).
* **Failed / not reproduced:** the map §5 "B1 Parseval share 63.4% -> 24.2%"
  as a Hamming-weight-1 statement in the staged coordinate basis; and the
  literal "heavy b=1 modes have full rank d/d" (full rank holds for the full
  heavy support, not its weight-one part). The `max|xhat|` range also fails
  for `d7_WIT_STRIKE3_3670` (0.774) and `d8_stage21_12143` (0.608).
* **Not claimed:** any asymptotic bound, any gate candidate, any proof about
  all independent sets. These are finite-record diagnostics only.

## 8. Files

* `script.py` — single deterministic standalone script (stdlib + numpy);
  recomputes everything and prints JSON.
* `output.json`, `captured_output.txt` — byte-identical JSON output.
* `submission.json` — evidence-contract submission.
* `inputs/` — verbatim copies of the eight input coordinate files.
* `README.md` — this file.

Falsifier: rerun the exact bit-mask conflict check on the listed SHA-256 inputs
(any nonzero `conflicting_pairs_exact` or failed parse refutes the exact part);
for the numerical part, an independent DFT implementation whose Parseval
residual or top-mode `|hat|/M` disagrees beyond `1e-12` relative, or an
`F7`-linear basis for a d=4..7 seed whose weight-1 Parseval share exceeds the
reported maximum-over-bases value.
