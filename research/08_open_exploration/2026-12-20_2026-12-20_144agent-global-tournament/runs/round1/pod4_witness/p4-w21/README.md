# p4-w21 — S3 phase coherence and B0 leakage on high-d codes, plus rank-deficient counterexamples

**Pod:** `pod4_witness` (Round 1)  
**Status:** Fourier/phase floats are `numerical`; every witness set is `computer-assisted (exact arithmetic)` via a standalone zero-conflict verifier; the S3 identity and linear-subgroup Fourier support are elementary `proved (written proof)` facts. No asymptotic upper bound is claimed.

## 1. What was reproduced / tested

Bucket 22 of the obstruction map claims (for record independent sets of $C_7^{\boxtimes d}$):

1. the $d=7$, $M=3686$ code has S3 phase efficiency $0.1003$ with $S_{3,\mathrm{abs}}$ about $10\times$ larger than $S_{3,\mathrm{tot}}$;
2. B0 leakage behaves like $(5/7)^d$ (about $8.8\%$ at $d=7$);
3. actual $d=4..7$ codes still use $1.75$–$2.05\%$ B0 mass, i.e. $3.0$–$4.9\times$ suppression below $(5/7)^d$.

We searched the repository (read-only) for the original `exp122`/`exp123` definitions of `S3_abs`, `S3_tot`, `leakage`, `phase` and found only the Bucket 22 prose in `MASTER_OBSTRUCTION_MAP_2026-12-20.md`; no `exp122`/`exp123` script or output file is present in the tracked tree. We therefore implemented precise definitions (below), state every normalization choice, and report exactly which Bucket 22 numbers reproduce and which do not.

## 2. Exact definitions used

Coordinates are in $G=\mathbb{Z}_7^d$. A code $I$ is independent in $C_7^{\boxtimes d}$ iff for every distinct $u,v\in I$ there is a coordinate $j$ with $(u_j-v_j)\bmod 7\in\{2,3,4,5\}$ (equivalently no distinct pair has every coordinate difference in $\{-1,0,1\}$). Let $N=7^d$, $M=|I|$, and let $f=\mathbf 1_I$.

**Fourier transform (explicit normalization):**
$$F(k)=\sum_{x\in\mathbb Z_7^d} f(x)e^{-2\pi i\,k\cdot x/7},\qquad G(k)=|F(k)|,\qquad k\in\mathbb Z_7^d,$$
the unnormalized DFT computed by `numpy.fft.fftn`. Global normalizations such as $F/\sqrt N$ or $F/M$ cancel in every ratio below, so only $F$ is used to form them. Parseval: $\sum_k |F(k)|^2=NM$; $F(0)=M$; $\sum_{k\ne0}|F(k)|^2=NM-M^2$.

**Frequency boxes:**
$$B_0=\{0,\pm1,\pm2\}^d\ (|B_0|=5^d),\qquad B_1=\{0,\pm1\}^d\ (|B_1|=3^d).$$

**B0 mass shares:**
$$\text{B0\_share\_exclDC}=\frac{\sum_{k\in B_0\setminus\{0\}}|F(k)|^2}{\sum_{k\ne0}|F(k)|^2}=\frac{\sum_{k\in B_0\setminus\{0\}}|F(k)|^2}{NM-M^2},$$
$$\text{B0\_share\_inclDC}=\frac{\sum_{k\in B_0}|F(k)|^2}{NM}.$$
The random-sparse reference shared by $5^d$ of the $7^d$ modes is $\approx(5/7)^d$; we compare to the exact $(5/7)^d$ and report the suppression factor $(5/7)^d/\text{B0\_share\_exclDC}$. The absolute B0 mass excluding DC is also in `output.json`.

**S3 triple correlation / phase coherence:**
$$S_{3,\mathrm{tot}}=\sum_{k_1+k_2+k_3=0} F(k_1)F(k_2)F(k_3), \qquad S_{3,\mathrm{abs}}=\sum_{k_1+k_2+k_3=0} G(k_1)G(k_2)G(k_3),$$
$$\mathrm{eff}=\frac{\operatorname{Re}S_{3,\mathrm{tot}}}{S_{3,\mathrm{abs}}}.$$
For every 0–1 indicator $f$ there is the exact universal identity
$$S_{3,\mathrm{tot}}=N^2\sum_x f(x)^3=N^2M\qquad(\text{real, positive}),$$
independent of whether $I$ is independent. Since $G\ge |\operatorname{Re}F|$ termwise, $S_{3,\mathrm{abs}}\ge S_{3,\mathrm{tot}}$, so $0<\mathrm{eff}\le1$. $S_{3,\mathrm{abs}}$ is the full $d$-dimensional triple circular convolution $(G*G*G)(0)=\operatorname{ifftn}(\operatorname{fftn}(G)^3)(0)$; $S_{3,\mathrm{tot}}$ was also checked by the same convolution against its exact value $N^2M$ (relative error $\le4.1\times10^{-16}$ on all inputs). We also report a nonzero-modes-only variant (excluding $k_i=0$ in the sum), which changes efficiencies only slightly and does not affect any conclusion.

## 3. Exact verification (standalone bitmask verifier)

`script.py` contains its own exact verifier: for each coordinate $j$ and value $a$ it builds a Python big-int bitmask $B[j][a]$ of vertices with coordinate $a$; for every vertex $u$ it forms
$\bigcap_j (B[j][u_j-1]\mid B[j][u_j]\mid B[j][u_j+1])$ and clears bit $u$. Any remaining bit is a conflicting pair; conflicting pairs are counted exactly. All seven sets pass with **0 conflicting pairs**:

| label | d | M | observed rate $M^{1/d}$ | sha256 (verbatim input) | conflicts | pass |
|---|---:|---:|---:|---|---:|---|
| `record_d4_108` | 4 | 108 | 3.223710 | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` | 0 | yes |
| `record_d5_367` | 5 | 367 | 3.257866 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` | 0 | yes |
| `record_d6_1109` | 6 | 1109 | 3.217278 | `57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714` | 0 | yes |
| `record_d7_3686` | 7 | 3686 | 3.232272 | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | 0 | yes |
| `record_d7_3670` | 7 | 3670 | 3.230264 | `49882cd1b4a7c0a50b216db112e5cd0db5a0c6546e0202c48244719bfe2cff54` | 0 | yes |
| `linear_d5_rank3_343` | 5 | 343 | 3.214096 | `310d8ba7a9f31209d31448c69d3ca40449462c080b309bb99005e6f7de0fd69f` | 0 | yes |
| `linear_d7_rank4_2401` | 7 | 2401 | 3.040277 | `b337c9f927b6fc586612012fd87984ab9cb5b444dd6bf8f52ddc28a90d52bb61` | 0 | yes |

All sets have zero duplicate vectors and zero out-of-range coordinates. The five record files are verbatim copies of the staged read-only files in `../data/` (sha256 of the camera-ready copies matches `output.json["verification"]`). The two linear-subgroup witnesses are generated deterministically by `script.py` into `witnesses/`; their sha256 include their small `#` provenance header.

### Constructed rank-deficient counterexamples (exact structure)

Both are $F_7$-linear subgroups $I=\operatorname{rowspan}(G)$ found by deterministic seeded random-subspace search (the script re-runs the search and confirms it reproduces the hard-coded bases):

- **d=5, k=3, M=343**, seed 12350, accepted at trial 434. Generator rows: `[0 3 5 4 3]`, `[0 4 3 2 2]`, `[5 0 0 2 3]`. Rank over $F_7$ is 3; the code equals its row span exactly; the orthogonal complement has dimension $d-k=2$ (49 Fourier support modes). Computed max deviation of $F$ from $M$ on the orthogonal complement is $5.7\times10^{-14}$ and max $|F|$ outside it is $5.7\times10^{-14}$ (floating roundoff of the exact fact $F=M\mathbf 1_{K^\perp}$). Among the 48 nonzero dual modes, exactly 6 lie in $B_0$, giving the exact rational B0 excl-DC share $343\cdot6/(16807-343)=1/8=12.5\%$.
- **d=7, k=4, M=2401**, seed 12352, accepted at trial 72. Generator rows: `[0 0 4 2 4 0 1]`, `[5 6 1 5 2 6 3]`, `[0 1 0 6 2 6 3]`, `[3 0 3 2 0 6 2]`. Rank 4; code equals row span; dual dimension 3 (343 Fourier modes); max deviation on dual support $4.5\times10^{-13}$, max outside $4.5\times10^{-13}$. Exactly 24 nonzero dual modes lie in $B_0$, giving the exact share $2401\cdot24/(823543-2401)=0.0701754\ldots=7.0175\%$.

Because $F(k)=M>0$ on $K^\perp$ and $0$ elsewhere, the two subgroup codes have **exact analytic phase efficiency 1**:
$S_{3,\mathrm{abs}}=\sum_{k_1+k_2+k_3=0,\ k_i\in K^\perp}M^3=|K^\perp|^2M^3=(N/M)^2M^3=N^2M=S_{3,\mathrm{tot}}$. The computed efficiencies are `1.0` and `1.0000000000000002` (float64 roundoff). The $B_1$ share excl-DC is exactly 0 for the $d=5$ subgroup and $0.5848\%$ for the $d=7$ subgroup, versus $0.0403\%$ and $0.0256\%$ for the records.

## 4. Fourier diagnostics on all inputs (float64 FFT)

`B0_excl` / `B0_incl` are percentages; `supp` is $(5/7)^d/\text{B0\_excl}$; `eff` is $S_{3,\mathrm{tot}}/S_{3,\mathrm{abs}}$; `surplus` is $S_{3,\mathrm{abs}}/S_{3,\mathrm{tot}}=1/\mathrm{eff}$. Also shown: $S_{3,\mathrm{eff}}$ for the nonzero-modes-only variant, and $\max_{k\ne0}|F(k)|/M$.

| label | d | M | B0_excl % | B0_incl % | $(5/7)^d$ % | supp | S3 eff | S3 surplus | eff (nonzero modes) | max$_{k\ne0}\|F\|/M$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `record_d4_108` | 4 | 108 | 6.9286 | 11.1151 | 26.0308 | 3.757 | 0.351807 | 2.8425 | 0.320517 | 0.6846 |
| `record_d5_367` | 5 | 367 | 5.9929 | 8.0457 | 18.5934 | 3.103 | 0.240658 | 4.1553 | 0.228675 | 0.6741 |
| `record_d6_1109` | 6 | 1109 | 3.8689 | 4.7750 | 13.2810 | 3.433 | 0.110718 | 9.0320 | 0.107943 | 0.6792 |
| `record_d7_3686` | 7 | 3686 | 2.0461 | 2.4845 | 9.4865 | 4.636 | 0.094714 | 10.558 | 0.093565 | 0.6925 |
| `record_d7_3670` | 7 | 3670 | 1.9250 | 2.3621 | 9.4865 | 4.928 | 0.186239 | 5.3694 | 0.184214 | 0.7741 |
| `linear_d5_rank3_343` | 5 | 343 | 12.5000 | 14.2857 | 18.5934 | 1.487 | 1.000000 | 1.0000 | 1.000000 | 1.0000 |
| `linear_d7_rank4_2401` | 7 | 2401 | 7.0175 | 7.2886 | 9.4865 | 1.352 | 1.000000 | 1.0000 | 1.000000 | 1.0000 |

Parseval relative errors are 0.0 (float64 exact sums within representation); convolution checks of $S_{3,\mathrm{tot}}$ against $N^2M$ have relative error $\le4.02\times10^{-16}$. All raw masses, $B_1$ shares, heavy-mode counts and other fields are in `output.json`.

## 5. Verdict on the Bucket 22 claims

- **$S_{3,\mathrm{tot}}=N^2M$ is universal for every 0–1 indicator.** Thus any statement that a Boolean code "hits 100% of $S_3$" (if it refers to the numerator identity) is automatic and carries no structural or independence information. Only $S_{3,\mathrm{abs}}$ and the efficiency depend on the code's Fourier phases. This is an exact identity, not a numerical observation.
- **$d=7$, $M=3686$ efficiency:** computed `0.094714`, with $S_{3,\mathrm{abs}}/S_{3,\mathrm{tot}}=10.558\times$. This is close to the claimed `0.1003` / "about $10\times$ surplus" (5.6% relative difference in eff), so the reported phenomenon is reproduced qualitatively and nearly quantitatively, but the exact quoted value `0.1003` is **not** reproduced under the explicit full-sum definition (global Fourier normalization cannot change the ratio). The nonzero-modes-only variant gives `0.093565`, further from `0.1003`. Likely causes are a slightly different code version/file or an unrecorded summation/normalization convention in the missing `exp122`–`exp123` scripts.
- **B0 mass percentages:** the quoted `1.75–2.05%` is reproduced only for the two $d=7$ codes (`2.046%` for 3686, `1.925%` for 3670). It does **not** hold across $d=4..7$: the direct excl-DC shares are `6.929%` ($d=4$), `5.993%` ($d=5$), `3.869%` ($d=6$). Including DC gives `11.115%, 8.046%, 4.775%, 2.484%, 2.362%`.
- **Suppression below $(5/7)^d$:** confirmed in the claimed `3.0–4.9x` range. With the explicit definition $(5/7)^d/\text{B0\_share\_exclDC}$ the four $d=4..7$ record values are `3.757x` (d4), `3.103x` (d5), `3.433x` (d6), `4.636x` (d7 3686); the d7 3670 code gives `4.928x`.
- **"Zero-phase B0 leakage $8.8\%$ at $d=7$":** not reproduced as the direct B0 share of the record indicator. Direct $d=7$ 3686 shares are `2.046%` excl DC / `2.484%` incl DC, while $(5/7)^7=9.486\%$. The `8.8%` number is presumably from a different surrogate/leakage observable (`(h_{B_{\ge1}}*h_{B_{\ge1}})`), whose exact definition is not in the repository; this is an honest loose end.

## 6. Universality test: NOT universal

The record codes show a fairly consistent profile: strong B0 suppression ($3.1$–$4.9\times$ below random) and sub-unit phase efficiency declining from `0.352` to `0.095` as $d$ grows. This is **not** a universal consequence of being a large independent set in $C_7^{\boxtimes d}$:

- The exact linear subgroup codes of sizes `343` at $d=5$ and `2401` at $d=7$ are valid independent sets (zero conflicts, exact verifier) with **phase efficiency exactly 1** (perfect phase coherence, $S_{3,\mathrm{abs}}=S_{3,\mathrm{tot}}$), not $<1$.
- Their B0 excl-DC shares are `12.5%` at $d=5$ and `7.0175%` at $d=7$ (only `1.49x` and `1.35x` below $(5/7)^d$), much larger than the same-$d$ records (`5.993%` for $M=367$ at $d=5$; `2.046%` for $M=3686$ at $d=7$).
- Their Fourier support has rank $d-k$ (`2` at $d=5$, `3` at $d=7$), i.e. exactly rank-deficient versus $d$; the record codes have $\max_{k\ne0}|F(k)|\approx0.68$–$0.77\,M$ spread over many modes (e.g. 17 modes $>0.5M$ at $d=7$ 3686).

**Conclusion:** the S3/B0 diagnostic profile of the records is record-specific (spectral concentration/shape), not universal for large independent sets. Only the identity $S_{3,\mathrm{tot}}=N^2M$ is universal. This kills any proposed phase-frustration or B0-leakage upper-bound mechanism that would need all large independent sets to have small efficiency or small B0 share; the linear-subgroup family is an explicit counterexample family at $d=5,7$.

## 7. What is proved / exact, what is numerical, what failed

- **Exact (computer-assisted arithmetic):** all seven witness sets are exactly verified independent with zero conflicting pairs; linear codes are exactly closed under addition mod 7 with ranks 3 and 4; their exact Fourier support is the orthogonal complement dimension 2 / 3 as checked against the DFT (roundoff $\sim10^{-13}$); B0 shares for the linear codes are exact rationals ($1/8$ and $57624/821142$). The $S_{3,\mathrm{tot}}=N^2\sum_x f(x)^3=N^2M$ identity is an elementary exact proof for every 0–1 indicator.
- **Exact analytic:** for a subgroup $K\le\mathbb Z_7^d$ avoiding $\{-1,0,1\}^d\setminus\{0\}$, $F=M\mathbf 1_{K^\perp}\ge0$, hence efficiency $=1$ exactly.
- **Numerical (float64 FFT):** all record B0 percentages, record S3 efficiencies, Fourier peak ratios, and the $d=7$ 10.56x surplus are numerical floats from `numpy.fft` (double precision; Parseval and convolution residuals reported). They are not interval-certified.
- **Not reproduced / killed:** exact `0.1003` for 3686 under the explicit definition (got `0.094714`, 5.6% relative off); the `1.75–2.05%` B0 range as a statement across $d=4..7$ (only $d=7$ lies there); `8.8%` as direct B0 share (got `2.046%` excl DC); universality of the record S3/B0 profile (killed by the exact linear subgroup counterexamples).

## 8. Reproduction and provenance

From this directory:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
cp captured_output.txt output.json
```

Runtime is about 5 seconds on the local CPU; `script.py` uses only stdlib + `numpy`. It writes the two deterministic linear-subspace witness files into `witnesses/` (same content on every run) and prints the complete JSON artifact. `output.json` is byte-identical to `captured_output.txt`.

Provenance of the record copies: `witnesses/record_d4_108.txt`, `record_d5_367.txt`, `record_d6_1109.txt`, `record_d7_3686.txt`, `record_d7_3670.txt` are verbatim copies of the staged read-only files `../data/seed_d4_108.txt`, `../data/seed_d5_367.txt`, `../data/seed_d6_1109.txt`, `../data/seed_d7_3686.txt`, `../data/d7_WIT_STRIKE3_3670_coords.txt` respectively (sha256 listed above; note `record_d7_3670.txt` retains the original `# decoded big-endian base-7 ...` comment). No protected paths, historical stages, other pods, or shared state files were modified. No earlier `exp122`/`exp123` script/output was found in the repository; only the Bucket 22 summary in the master obstruction map defines these diagnostics in prose, so all conventions in §2 are explicitly ours.
