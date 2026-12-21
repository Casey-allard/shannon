# p4-w18 — Fourier / Bohr diagnostics for d=4,5,6 record codes

- Agent: `p4-w18` (Pod 4, `pod4_witness`)
- Status: **`numerical`** (all Fourier quantities are IEEE-754 float64 FFT diagnostics; the zero-conflict check on the three inputs is exact integer arithmetic)
- Scope: `seed_d4_108.txt` (d=4, M=108), `seed_d5_367.txt` (d=5, M=367), `seed_d6_1109.txt` (d=6, M=1109). d=7/d=8 are other p4 workers' lanes and were not computed here.
- No candidate, no gate submission, no Θ(C₇) bound is claimed. This is a diagnostic audit of existing record codes and of the structural claims in map §5.

## 1. Files and provenance

Verbatim copies of the staged Pod-4 inputs (`../data/…`) live next to this README; `script.py` reads only these copies.

| file | bytes | sha256 (matches `../data/…`) |
|---|---:|---|
| `seed_d4_108.txt` | 864 | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` |
| `seed_d5_367.txt` | 3670 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` |
| `seed_d6_1109.txt` | 13308 | `57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714` |

Reproduce:

```bash
cd runs/round1/pod4_witness/p4-w18
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > captured_output.txt
cp captured_output.txt output.json
```

Runtime ~13 s on the local CPU; `output.json` and `captured_output.txt` are byte-identical (sha256 `f6701b7751aa2f8807c5b1566caa5c81a371ce556cba90a7964f80a1324c7da9`).

## 2. Exact zero-conflict verification (independent, standalone)

`script.py` implements its own exact verifier. For each coordinate j and value a it builds a Python big-int bitmask `B[j][a]` of vertices with coordinate a; for every vertex u it intersects the nine-neighbour sets over all j and counts the remaining vertices other than u. Summing and halving gives conflicting unordered pairs. A second direct pairwise check (numpy broadcasting over all M·(M−1)/2 pairs, checking that some coordinate difference is in {2,3,4,5}) is run independently.

| d | M | parsed lines | unique | duplicates | out-of-range rows/entries | conflict pairs (bitmask) | conflict pairs (direct pairwise) | pass | M^(1/d) |
|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 4 | 108 | 108 | 108 | 0 | 0 / 0 | 0 | 0 | **true** | 3.2237097955 |
| 5 | 367 | 367 | 367 | 0 | 0 / 0 | 0 | 0 | **true** | 3.2578659668 |
| 6 | 1109 | 1109 | 1109 | 0 | 0 / 0 | 0 | 0 | **true** | 3.2172780133 |

So all three staged records are exactly valid independent sets in C₇^{⊠d} (zero duplicate/out-of-range rows, zero conflicting pairs by two independent exact methods). These are finite lower records only.

## 3. Definitions (also embedded in `output.json["definitions"]`)

Let I be the record and x(v)=1_I(v) on Z₇^d, N=7^d.

- **DFT**: `xhat(k) = Σ_{v∈I} exp(+2πi (k·v)/7)`, k∈Z₇^d. Computed as `conj(np.fft.fftn(grid))` (numpy's FFT uses the minus sign). Magnitudes are invariant under k→−k. All reported coordinates k are residues in Z₇ (signed representatives in {−3,…,3} are shown for readability).
- **Parseval**: exact identity `Σ_k |xhat(k)|² = N·M`. Float64 / long-double / `math.fsum` residuals are reported.
- **DC**: `xhat(0)=M`; normalized DC coefficient `xhat(0)/N = M/7^d`; unitary DC `M/√N`.
- **max**: `max_all = max_k |xhat(k)| = M` (attained at k=0 because x≥0); the interesting quantity is `max_nonzero = max_{k≠0}|xhat(k)|`, reported absolute and divided by M.
- **Hamming weight**: `h(k)=#{j:k_j≠0}`; class mass by h=0,1,…,d and aggregated b=0,1,2,3+.
- **Coset-support labels**: per coordinate, `c_j(k)=0` if k_j=0, `1` if k_j∈{+1,−1}, `2` if k_j∈{+2,−2}, `3` if k_j∈{+3,−3}. Derived quantities: `coset_distinct` (number of distinct nonzero labels), `coset_max=max_j c_j`, `coset_sum=Σ_j c_j` (binned 0,1,2,3+), `n_coords_label_1=#{j:c_j=1}`, and single-layer supports (all nonzero coordinates in {±s}).
- **B0** = `{0,±1,±2}^d` (size 5^d); we also report the smaller cube `{0,±1}^d` (size 3^d). Shares are given over total Parseval mass and over the non-DC mass `Σ_{k≠0}|xhat(k)|²`.
- **Linear-functional Bohr / coset scan**: for each nonzero a∈F₇^d (scanned up to sign: (7^d−1)/2 functionals, so all scalings λ=1,2,3 included), the hyperplane cosets are `C_r(a)={k:k·a=r mod 7}`. Their union with residues `{0,±1,±2}` is 5 residues = the three consecutive sign-cosets `C_0 ∪ C_{±1} ∪ C_{±2}`. The scan reports the maximum mass share over all a, the maximizing a, the four sign-coset shares `b=0:{0}, b=1:{±1}, b=2:{±2}, b=3:{±3}`, and (separately) the maximum over a of the literal three consecutive affine residues `{r,r+1,r+2}`.
- **F7-rank**: Gaussian elimination over F₇ on the heavy mode vectors k∈F₇^d. Affine rank = rank of differences k−k₀. Projective directions = orbits under k→−k (± pairs).
- **Effective support**: `p_k=|xhat(k)|²/Σ_j|xhat(j)|²`, `H=−Σ p_k ln p_k`, effective support `exp(H)` (also non-DC-only renormalized).
- **L4**: `S4=Σ_k|xhat(k)|⁴`; `normalized_L4 = N·S4/S2²` with `S2=N·M` (equals 1 for a flat power spectrum |xhat|²=M); participation ratio `PR=S2²/S4=1/normalized_L4`.

## 4. Headline results (all from float64 FFT; residuals in §5)

| quantity | d=4 (M=108) | d=5 (M=367) | d=6 (M=1109) |
|---|---:|---:|---:|
| N=7^d | 2401 | 16807 | 117649 |
| DC xhat(0) | 108 | 367 | 1109 |
| DC/N = M/7^d | 0.044981258 | 0.021836140 | 0.009426344 |
| max_all | 108 | 367 | 1109 |
| max_{k≠0} abs xhat | 73.938208 | 247.381262 | 753.215392 |
| **max_{k≠0}/M** | **0.684613** | **0.674063** | **0.679184** |
| argmax nonzero (± pair) | (0,1,−1,3) | (0,1,3,−1,1) | (0,0,0,0,0,3) |
| S2 = Σ|xhat|² (=N·M) | 259308 | 6168169 | 130472741 |
| S4 = Σ|xhat|⁴ | 600201980 | 112174405469 | 6483852040617 |
| **normalized L4 = N·S4/S2²** | **21.431756** | **49.553171** | **44.810704** |
| participation ratio S2²/S4 | 112.030 | 339.171 | 2625.466 |
| exp(H) effective support | 338.167 | 1503.253 | 16116.843 |
| exp(H)/N | 0.140844 | 0.089442 | 0.136991 |
| non-DC exp(H) | 367.132 | 1589.611 | 16746.620 |
| best central-5-sign-coset share | **0.926368** | **0.917738** | **0.889236** |
| best a for central-5 | (1,4,0,6) | (2,6,0,6,0) | (0,0,0,0,0,2) |
| max 3 consecutive affine residues | 0.833076 | 0.809192 | 0.664126 |

### (iv) Thresholds / histograms of |xhat|

Counts below include all modes or nonzero modes explicitly; the threshold is t·max_{k≠0}. (DC is always in the total count.)

| t | d4 count nz / mass share | d5 count nz / mass share | d6 count nz / mass share |
|---:|---:|---:|---:|
| 0.99 | 4 / 0.129310 | 2 / 0.041679 | 2 / 0.018123 |
| 0.90 | 8 / 0.207649 | 10 / 0.116895 | 2 / 0.018123 |
| 0.80 | 12 / 0.265705 | 18 / 0.169744 | 2 / 0.018123 |
| 0.70 | 16 / 0.315682 | 24 / 0.203649 | 4 / 0.023470 |
| 0.60 | 32 / 0.454968 | 56 / 0.337948 | 14 / 0.041362 |
| 0.50 | 38 / 0.491962 | 76 / 0.401769 | 46 / 0.081914 |
| 0.30 | 76 / 0.617050 | 132 / 0.483741 | 308 / 0.237698 |
| 0.10 | 588 / 0.891689 | 1258 / 0.769591 | 3068 / 0.545467 |

Full 16-bin histograms of |xhat|/M, 14-row normalized-threshold tables, and the top-16 nonzero modes are in `output.json`. The smallest histogram bin |xhat|/M ∈ [0,0.001) contains 0 modes (d4), 52 modes (d5), and 704 modes (d6); no exact-zero Fourier coefficient is asserted.

### (v) Hamming-weight and coset-support Parseval shares

Per-weight Parseval shares (sum over all k with that weight; includes DC at weight 0):

| d | w=0 | w=1 | w=2 | w=3 | w=4 | w=5 | w=6 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.044981 | 0.000401 | 0.027851 | 0.406027 | 0.520740 | — | — |
| 5 | 0.021836 | 0.000160 | 0.002337 | 0.050600 | 0.512606 | 0.412462 | — |
| 6 | 0.009426 | 0.009876 | 0.000791 | 0.015466 | 0.175111 | 0.477921 | 0.311409 |

Aggregated b=0,1,2,3+ (Hamming weight): d4 `0.044981 / 0.000401 / 0.027851 / 0.926767`; d5 `0.021836 / 0.000160 / 0.002337 / 0.975668`; d6 `0.009426 / 0.009876 / 0.000791 / 0.979907`.

Coordinatewise coset-support shares (defined in §3):
- `coset_distinct` = 0,1,2,3: d4 `4.498% / 3.155% / 51.219% / 41.128%`; d5 `2.184% / 2.943% / 34.971% / 59.902%`; d6 `0.943% / 2.822% / 29.906% / 66.330%`.
- `coset_max` = 0,1,2,3: d4 `4.498% / 0.189% / 6.428% / 88.885%`; d5 `2.184% / 0.039% / 5.823% / 91.954%`; d6 `0.943% / 0.066% / 3.766% / 95.225%`.
- `coset_sum` b=0,1,2,3+: d4 `4.498% / 0.0015% / 0.0417% / 95.459%`; d5 `2.184% / 0.0022% / 0.0084% / 97.806%`; d6 `0.943% / 0.0425% / 0.0747% / 98.940%`.
- `n_coords_label_1` = 1 share: d4 41.071%, d5 34.631%, d6 30.438%.

### (vi) B0 = {0,±1,±2}^d Parseval share

| d | |B0| | mass share total (incl DC) | share of total excluding DC numerator | share of non-DC mass | smaller {0,±1}^d total / non-DC |
|---:|---:|---:|---:|---:|---:|
| 4 | 625 | 11.1151% | 6.6170% | 6.9286% | 4.6870% / 0.1977% |
| 5 | 3125 | 8.0457% | 5.8620% | 5.9929% | 2.2230% / 0.0403% |
| 6 | 15625 | 4.7750% | 3.8324% | 3.8689% | 1.0089% / 0.0669% |

### (vii) F7-rank of heavy-mode supports

All nonzero modes with |xhat| ≥ t·max_{k≠0}; DC is the zero vector and does not change the rank. Rank/d equals 1 wherever rank=d.

| t | d4 n / rank / affine | d5 n / rank / affine | d6 n / rank / affine |
|---:|---:|---:|---:|
| 0.99 | 4 / 4 / 4 | 2 / 5 / 5 | 2 / 1 / 1 |
| 0.90 | 8 / 4 / 4 | 10 / 5 / 5 | 2 / 1 / 1 |
| 0.80 | 12 / 4 / 4 | 18 / 5 / 5 | 2 / 1 / 1 |
| 0.70 | 16 / 4 / 4 | 24 / 5 / 5 | 4 / 2 / 2 |
| 0.50 | 38 / 4 / 4 | 76 / 5 / 5 | 46 / 6 / 6 |
| 0.30 | 76 / 4 / 4 | 132 / 5 / 5 | 308 / 6 / 6 |
| 0.10 | 588 / 4 / 4 | 1258 / 5 / 5 | 3068 / 6 / 6 |

Top-N by |xhat| (N includes DC; DC is largest): rank = 3 at N=7 for every d (DC + three ± pairs = three projective directions), then full rank d at N=14 and all larger N tested (21,28,49,98). Top-N nonzero only: rank 3 at N=6, full rank d at N=12 and all larger N tested (18,24,48).

**Heavy modes in the sign-coset b=1 of the maximizing linear functional a\*** (`k·a*∈{±1}`), at |xhat|≥0.5·peak: d4 22 modes rank **4/4**; d5 36 modes rank **5/5**; d6 24 modes rank **6/6**. The b=0 coset (k·a*=0, a hyperplane through 0) has rank (d−1)/d: 3/4, 4/5, 5/6 (counts 16,40,22). At the stricter 0.7·peak threshold b=1 is rank-deficient: d4 6 modes rank 3/4; d5 8 modes rank 4/5; d6 2 modes rank 1/6. Full `class_restricted_ranks_at_0.5peak` over 22 Hamming/coset/B0 classes are in `output.json`.

### (viii) Effective support

| d | H (nats, all) | exp(H) | exp(H)/N | H non-DC | exp(H) non-DC | /(N−1) | participation ratio PR | PR/N |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 5.823539 | 338.167 | 0.140844 | 5.905722 | 367.132 | 0.152972 | 112.030 | 0.046660 |
| 5 | 7.315387 | 1503.253 | 0.089442 | 7.371245 | 1589.611 | 0.094586 | 339.171 | 0.020180 |
| 6 | 9.687620 | 16116.843 | 0.136991 | 9.725952 | 16746.620 | 0.142345 | 2625.466 | 0.022316 |

### (ix) L4

See headline table: normalized L4 = **21.431756 / 49.553171 / 44.810704** for d=4/5/6; equivalently participation fraction PR/N = 4.666% / 2.018% / 2.232%. S4 is dominated by a small number of modes even though the spectrum is not flat.

### (x) Heavy-mode clusters / affine containment

- Using clusters = projective ± directions, at threshold 0.5·peak: d4 38 modes in 19 directions, F7 rank 4/4, affine rank 4/4; d5 76 modes in 38 directions, rank 5/5, affine rank 5/5; d6 46 modes in 23 directions, rank 6/6, affine rank 6/6. Thus at 0.5·peak the heavy modes are **not** contained in any proper affine subspace.
- At 0.7·peak: d4 16 modes/8 dirs, rank 4/4; d5 24/12, rank 5/5; d6 4 modes/2 dirs, rank **2/6** and affine 2/6 (these are ±(0,0,0,0,0,3) and ±(2,−2,2,−2,2,0), contained in a 2-dim affine subspace). At 0.3·peak all three again have full rank.

### Linear-functional Bohr scan (the "3 consecutive cosets" result)

All (7^d−1)/2 functionals up to sign were scanned. The maximum central-5-residue share `Σ_{r∈{0,±1,±2}} mass(C_r(a))`:

| d | #a up to sign | max share | maximizing a | sign-coset shares b0/b1/b2/b3 | mean over all a | 5/7 expected + DC | #a with share ≥0.88 |
|---:|---:|---:|---|---|---:|---:|---:|
| 4 | 1200 | **92.6368%** | (1,4,0,6) | 38.889% / 42.773% / 10.975% / 7.363% | 72.7024% | 72.7138% | 18 |
| 5 | 8403 | **91.7738%** | (2,6,0,6,0) | 38.575% / 41.571% / 11.627% / 8.226% | 72.0508% | 72.0525% | 23 |
| 6 | 58824 | **88.9236%** | (0,0,0,0,0,2) | 25.390% / 41.023% / 22.511% / 11.076% | 71.6977% | 71.6979% | 6 |

The maximizing functionals are highly non-generic (only 18/1200, 23/8403, 6/58824 directions reach 88%), while the average is at the uniform random baseline 5/7 (plus the DC contribution). For d=6 the optimum is the single-coordinate functional a=(0,0,0,0,0,2), consistent with the strongly nonuniform 6th-coordinate marginal of that record (`[19,40,327,8,359,8,348]`), even though it has only 1109 points.

Literal **3 consecutive affine residues** `{r,r+1,r+2}` give maxima 83.3076% (d4, a=(2,6,6,0)), 80.9192% (d5, a=(1,0,2,6,0)), 66.4126% (d6, a=(0,0,0,0,0,2)) — not in the 88–93% range.

## 5. Parseval check, DC, and numerical residuals

- Exact identity: `Σ_k |xhat(k)|² = 7^d·M`. Values: d4 `259308` vs `2401·108=259308`; d5 `6168169` vs `16807·367=6168169`; d6 `130472741` vs `117649·1109=130472741`.
- Float64 / long-double / `fsum` residual: **0.0 absolute, 0.0 relative for all three** (all three sums round exactly to the integer N·M in float64; reported as computed, not as an exact-arithmetic proof).
- DC: `xhat(0)=M` to 0.0 error (imag 0). Normalized `M/7^d = 0.044981258 / 0.021836140 / 0.009426344`; unitary `M/√N = 2.2040816 / 2.8308768 / 3.2332362`.
- Direct-DFT cross-check (sum over points with exp(+2πi k·v/7)) vs FFT for the 8 largest nonzero modes: max absolute error `3.10e-13` (d4), `1.58e-12` (d5), `2.81e-12` (d6). This sets the scale of float64 roundoff in the coefficients.

All Fourier numbers are floating-point diagnostics (status `numerical`), not exact algebraic certificates.

## 6. Comparison with MASTER_OBSTRUCTION_MAP §5 claims

| map §5 claim (d=4..7) | our d=4..6 result | verdict |
|---|---|---|
| heavy `max|xhat| ≈ 0.65–0.71` | max_{k≠0}/M = 0.684613, 0.674063, 0.679184 | **Reproduces** for d=4,5,6 — provided one means max over nonzero modes normalized by M. `max` over all k is always DC=M (ratio 1). |
| `88–93%` mass in 3 consecutive cosets | 92.6368%, 91.7738%, 88.9236% in the central Bohr ball {0,±1,±2} = three consecutive signed cosets of the best functional a* | **Reproduces** under this signed-coset reading for d=4,5,6. Under the literal reading "3 consecutive affine hyperplane cosets" the maxima are 83.31%, 80.92%, 66.41% and the claim does **not** reproduce. Definition wording is ambiguous; report both. |
| `b=1` Parseval share drops `63.4% → 24.2%` (d=4..7) | candidate definitions at d=4→d=6: Hamming weight exactly 1: 0.0401%→0.9876%; best a* sign-coset {±1} of total: 42.77%→41.02% (non-DC 44.79%→41.41%); coset_distinct=1: 3.15%→2.82%; coset_max=1: 0.1888%→0.0663%; n_coords_label_1=1: 41.07%→30.44%; coset_sum=1: 0.0015%→0.0425% | **Not reproduced** under any natural definition tested. The map does not define `b`; recover the exp111 convention before using this number quantitatively. d=7 is outside this worker's scope. |
| full F7-rank d/d of heavy `b=1` modes | heavy (|xhat|≥0.5·peak) modes in sign-coset b=1={±1} of a*: 22/36/24 modes with rank 4/4, 5/5, 6/6; b=0 coset rank d−1/d; all heavy modes rank d/d | **Reproduces** under `b(k)`= sign-coset index of k·a*. At a stricter 0.7·peak threshold the b=1 set is rank-deficient for all three. |
| `full rank d/d` at moderate thresholds | thresholds ≤0.6·peak: rank d/d for d=4,5,6 (at 0.5, 0.3, 0.1); d=6 top modes at ≥0.7·peak are only rank 2/6 | Holds at 0.5·peak; caveat for very top d=6 modes. |

No claim in the map about d=7/d=8 was tested here. Nothing in §5 is refuted by this work; the only audit flags are the definition ambiguity of "3 consecutive cosets" and the unreproduced `b=1` share convention.

## 7. What is exact vs. numerical vs. killed

- **Exactly verified (integer arithmetic):** all three input files are valid independent sets: M=108/367/1109, zero duplicates, zero out-of-range entries, zero conflicting pairs by both big-int bitmask and direct pairwise checks (methods agree).
- **Numerical (float64 FFT):** every Parseval-share, magnitude, threshold, histogram, rank-of-threshold-set, effective-support, L4, Bohr-scan, and affine-span number. Ranks themselves are exact Gaussian elimination over F7 *given the float64-selected sets*; set membership is float-thresholded.
- **Not reproduced / flagged:** the map's `b=1` share pair (63.4%→24.2%) under all tested natural definitions; the literal "3 consecutive affine cosets" reading of 88–93%; the map's heavy max claim if read as max over all k (DC dominates).
- **Not claimed:** no candidate, no gate result, no all-d or asymptotic Θ(C₇) bound; no d=7/d=8 computation; no cross-pod reading.
