# c7-e-w3 — Phase 66: exact n15new audit, tensor-product additivity, n18new construction, and additive n21/n24/n36 combos

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`) |
| Phase / timeline | Phase 66 under timeline `tree-6be26c8968d658d3` (`solve-phase66`); **no shared team task id was assigned** (parent confirmed board full; proceed under timeline only) |
| Status | **`verified_constructions_additive_combo_audit`** — 24/24 assertions pass; no overclaim |
| Pinned Python | `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` |

**One-line result.** n15new is verified: rank **5**, pivots `[0,1,2,4,5]`, hitting **bad 0 / 16806**, **D=539** (MITM = syndrome DP = full $3^{15}$ scan). Exact Decimal-70 values: `Rphi=0.7019461729036831534`, `R2=0.4291714627587317702`, `RJ=0.3182126942523414643`, `Rfull=-0.1876798872364421623`, `H-L=1.4701731768522609553`. n18new = n15new ⊕ line `(1,2,3)` is verified and hits the predicted additive value: rank **6**, pivots `[0,1,2,4,5,15]`, hitting **bad 0 / 117648**, **D=1617=539·3**, exact `Rphi=0.8544368358573334774` — below the previous n18 `.8559356846309742` by `.00149884877364`. **No new n21 or n24 additive combo beats the existing records**; `D153^2` remains lowest n24. **The brief's `n18new^2` is length 36, not 24** (rank 12, D=2,614,689, Rphi `1.7088736717146669549`). All tested objects have positive Rphi/R2/RJ; no Rphi≤0, no negative R2 in these constructions, no global/all-n/Θ claim.

---

## 1. Factors verified (identity coordinate order, exact Decimal 70 digits)

| Factor | n | rank / pivots | brute hitting bad | D (MITM=DP) | Rphi | R2 | RJ | Rfull | H−L |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| **n15new** | 15 | 5 / `[0,1,2,4,5]` | 0/16806 | **539** (also full $3^{15}$) | **0.701946172903683153** | **0.429171462758731770** | **0.318212694252341464** | **−0.187679887236442162** | **1.470173176852260955** |
| n3 line `(1,2,3)` | 3 | 1 / `[0]` | 0/6 | 3 | 0.152490662953650324 | 0.081251211088652982 | 0.081251211088652982 | 0.081251211088652982 | 0.294034635370452191 |
| n6 min (`K6_Rphimin`) | 6 | 2 / `[0,1]` | 0/48 | 11 | 0.296847404341358024 | 0.171954789949563063 | 0.145891019450064143 | 0.048171111078546654 | 0.588069270740904382 |
| n9 C1 | 9 | 3 / `[0,1,6]` | 0/342 | 41 | 0.429682791149130039 | 0.261451487651481127 | 0.202629573137668253 | −0.047144442520558182 | 0.882103906111356573 |
| n12 D153 | 12 | 4 / `[0,1,2,3]` | 0/2400 | 153 | 0.559088280289615206 | 0.334066366978965085 | 0.251794567452647570 | −0.144404680290203882 | 1.176138541481808764 |

Matrices used (verbatim):

- n15new (RREF, order 0..14): rows from `PHASE66_BRIEF.md` / `PHASE65_SYNTHESIS.md`; stored in `outputs/01_phase66_verification.json` and `submission.json`.
- `K6_Rphimin = [[1,0,3,4,6,2],[0,1,0,3,2,0]]` (rank 2, D=11).
- `n9C1 = [[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]` (rank 3, D=41).
- `n12D153 = [[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]` (rank 4, D=153).

### n15new baseline audit details

- Input is already RREF; rank **5**, pivots `[0,1,2,4,5]`.
- Hitting: all **16,806** nonzero codewords checked; **bad=0**; min/mean/max hits per word reported in JSON.
- D: MITM (split 7+8), syndrome DP over $\mathbb F_7^5$ with weight histogram, and full scan of all $3^{15}=14{,}348{,}907$ box vectors all give **539**; MITM set equals full-scan set exactly; histograms agree.
- Exact Decimal values agree with the brief to double-evaluation noise: our Decimal Rphi `0.7019461729036831534` vs brief `.7019461729036891` (difference `−5.95e−15`); R2/RJ/Rfull/H−L likewise within ~3e−15. The Decimal values here are authoritative; the brief's last digits are float/trie rounding.
- Record comparison: the old additive n15 (D153⊕line) exact Rphi is `0.7115789432432655297` (brief recorded `.7115789432432664`). n15new improves it by **`0.0096327703395823763`** (~1.354%), and remains positive above n9C1 by **`0.2722633817545531140`**. Rphi>0, R2>0, RJ>0.

---

## 2. Tensor-product theory and its exact verification

For linear codes $K_m\le\mathbb F_7^m$, $K_n\le\mathbb F_7^n$ with generator blocks, define the block-diagonal product $K_m\oplus K_n$ with rows $[K_m\mid 0]$ and $[0\mid K_n]$.

1. **Rank sum.** $\operatorname{rank}(K_m\oplus K_n)=\operatorname{rank}K_m+\operatorname{rank}K_n$: the two row blocks have disjoint supports, so neither can combine to zero.
2. **D product.** $(K_m\oplus K_n)^\perp=K_m^\perp\times K_n^\perp$, hence $D:=K^\perp\cap\{0,\pm1\}^{m+n}=D_m\times D_n$ and $|D|=|D_m||D_n|$. For $p(d)=u^{wt(d)}/Z$, $p=p_m\otimes p_n$, $Z=Z_mZ_n$.
3. **Hitting is additive (iff both factors hit).** A nonzero codeword $(x,y)$ has a coordinate in $\{3,4\}=\{\pm3\}$ iff $x$ or $y$ does. Hence the product is hitting iff each factor is. Equivalently with $b(K)=\#\{c\in K\text{ incl }0:\text{ no coordinate in }\{3,4\}\}$, $b(K_m\oplus K_n)=b_mb_n$ and the number of nonzero bad words is $b_mb_n-1$. All factors here have $b=1$, so all products have bad=0.
4. **Metric additivity.** With contiguous block order (all $m$ coordinates of $K_m$ followed by all $n$ coordinates of $K_n$), $E_a$, `target`, and `H−L` add, $C_{\rm full}$ multiplies, and the sequential trie levels in block 1 are exactly the $K_m$ trie levels while those in block 2 are exactly the $K_n$ trie levels (conditional laws factor). Therefore `Rphi`, `R2`, `RJ`, `Rfull` are exact sums of factor values. This is proved for contiguous block concatenation in identity order; arbitrary interleavings/permutations are outside this verification.

**Executed evidence.** All 9 products below were rank-checked (rank sum) and D-checked (product size + histogram convolution; n18new additionally set-equal to $D_{15}\times D_{\rm line}$). For every product with explicitly materialised D (all except n36), the independent direct trie was compared with factor sums: max |direct−sum| over Rphi,R2,RJ,Rfull,H−L,Ea,target,Z,C_full is **≤2.46e−13 in double** and **≤8.6e−66 in Decimal-70** (rounding/precision floor). For n36, exact additivity of the two n18new factors is used. Hitting was brute-forced for every rank ≤7 product (bad=0) and follows structurally for rank-8/12 products; all factors were brute-verified hitting.

---

## 3. n18new = n15new ⊕ line

Rows: `[n15new rows | 0,0,0]` plus `[0^15 | 1,2,3]`.

- **rank 6**, pivots `[0,1,2,4,5,15]` (input RREF); **hitting bad 0 / 117648** (brute all nonzero codewords).
- **D = 1617 = 539·3**: exact by MITM (9+9), syndrome DP (weight histogram), and set equality with $D_{15}\times D_{\rm line}$; histogram equals convolution.
- Exact Decimal-70 metrics:

| Quantity | Exact Decimal value | Brief prediction / note |
|---|---:|---|
| Rphi | **0.8544368358573334774485** | predicted `.8544368358573396` (diff `−6.12e−15`, from n15new float rounding) |
| R2 | **0.5104226738473847524470** | predicted `.510422673847386` |
| RJ | **0.3994639053409944464941** | predicted `.399463905340992` |
| Rfull | **−0.1064286761477891800610** | predicted `−.106428676147787` |
| H−L | **1.7642078122227131463979** | predicted `1.764207812222712` |
| Ea / target / Z / Cfull | `5.7909559079664891967` / `3.4100773858161408241` / `5.8369465683527393646` / `0.03674883664773287245` | exact from direct trie |

- Additivity check vs exact n15new + line: Rphi difference `6.19e−68`.
- **Record comparison:** previous newest n18 (n12 D153 ⊕ K6min) exact Rphi `0.8559356846309732297` (brief recorded `.8559356846309742`). n18new improves by **`0.0014988487736397523`** (~0.175%). It is an additive propagation of n15new, not a new independent n18 search or a global n18 optimum. Still positive, far above n9.

---

## 4. Additive n21 / n24 combos (and the length-36 correction)

All exact Decimal-70 values; "bad" is brute for rank≤7, structural for rank 8/12. Rows are contiguous block products in the factor order listed.

| Code | n | rank / pivots | D | bad | Rphi | R2 | RJ | Rfull | H−L |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| **n21a** = n15new ⊕ K6min | 21 | 7 / `[0,1,2,4,5,15,16]` | 5929 | 0 | 0.998793577245041 | 0.601126252708295 | 0.464103713702406 | −0.139508776157896 | 2.058242447593165 |
| **n21b** = n18new ⊕ line | 21 | 7 / `[0,1,2,4,5,15,18]` | 4851 | 0 | 1.006927498810984 | 0.591673884936038 | 0.480715116429647 | −0.025177465059136 | 2.058242447593165 |
| **n21 old** = D153 ⊕ C1 | 21 | 7 / `[0,1,2,3,12,13,18]` | 6273 | 0 | **0.988771071438745** | 0.595517854630446 | 0.454424140590316 | −0.191549122810762 | 2.058242447593165 |
| **n24a** = n18new ⊕ K6min | 24 | 8 / `[0,1,2,4,5,15,18,19]` | 17787 | structural | 1.151284240198692 | 0.682377463796948 | 0.545354924791059 | −0.058257565069243 | 2.352277082963618 |
| **n24b** = n15new ⊕ C1 | 24 | 8 / `[0,1,2,4,5,15,16,21]` | 22099 | structural | 1.131628964052813 | 0.690622950410213 | 0.520842267390010 | −0.234824329757000 | 2.352277082963618 |
| **n24 old/best** = D153² | 24 | 8 / `[0,1,2,3,12,13,14,15]` | 23409 | structural | **1.118176560579230** | 0.668132733957930 | 0.503589134905295 | −0.288809360580408 | 2.352277082963618 |
| **n36** = n18new² **(not n24)** | **36** | 12 / `[0,1,2,4,5,15,18,19,20,22,23,33]` | 2614689 | structural | 1.708873671714667 | 1.020845347694770 | 0.798927810681989 | −0.212857352295578 | 3.528415624445426 |

### Comparisons

- **n21:** Existing record `D153⊕C1` exact Rphi `0.9887710714387452451` (brief recorded `.9887710714387481`). New combos are **above (worse)**: n21a is `+.0100225058062959323`; n21b is `+.0181564273722385564`. **None of the new n21 additive combos beats the current n21 record**; the old record remains lowest. Among the two new combos n21a is lower than n21b.
- **n24:** `D153²` exact `1.1181765605792304113` (brief recorded `1.1181765605792`) remains **lowest/best**. n24b is `+.0134524034735827816` worse; n24a is `+.0331076796194610902` worse. **No new n24 additive combo beats D153².**
- **Length correction (important):** `n18new²` is `n18new ⊕ n18new` of length **36**, rank **12**, D **1617²=2,614,689**, exact Rphi `1.7088736717146669549` (matches the brief's numeric estimate `~1.708873671715`). It is **not** length 24 and cannot be entered as an n24 candidate; it is reported separately as an n36 product. R2 `1.020845347694769505`, RJ `0.798927810681988893`, Rfull `−0.212857352295578360`, H−L `3.528415624445426293`.

### Obstructions / no-overclaim notes

- **Positivity obstruction for additive products:** every factor here has positive Rphi, so any contiguous block product has Rphi = sum of positive factor values > 0. Additive products cannot produce Rphi ≤ 0 unless a factor with nonpositive Rphi exists; none does here. Similarly all factors have R2>0 and RJ>0, so all products have R2>0 and RJ>0. Rfull is negative for many factors/products, which is allowed and does not imply Rphi≤0.
- **Per-coordinate rate explains n21/n24 records:** D153 has the lowest Rphi/n among the factors (`0.559088/12 = .04659069`), below n15new (`0.701946/15 = .04679641`), C1 (`0.429683/9 = .0477425`), K6min (`0.296847/6 = .0494746`) and line (`0.152491/3 = .0508302`). n18new rate is `.0474687`, n24b `.0471512`, n24a `.0479702`. Thus attaching line/K6/C1 to n15new raises the weighted-average rate and cannot beat the existing n21/n24 codes built from D153; D153² keeps rate `.0465907`.
- **Sanity inequalities verified for all objects in scope:** Rphi>0, R2>0, RJ>0; Rphi≥R2; Rphi≤H−L. R2 positivity is already refuted by other finite n12 codes in Phase 46/47; this audit does **not** reopen or contradict that, and these positive-R2 products are not offered as a counterexample to any positivity claim.
- **No global/all-n/Θ claims:** constructions and exact finite verifications only; no global optimum for n15/n18/n21/n24/n36, no all-n positivity proof, no Rphi≤0 candidate, no new n21/n24 best, no change to the Θ(C7) corridor, no unconditional Θ statement. EOH out of scope.

---

## 5. Artifacts and reproducibility

- `scripts/w3_phase66_lib.py` — own helper library (GF(7) RREF, block product, MITM D, full $3^n$ scan, syndrome DP, brute hitting, Cartesian D, double/Decimal tries, `phi_dec`).
- `scripts/01_verify_phase66.py` — full run; **27.3 s**, writes `outputs/01_phase66_verification.json` and reproduces `outputs/01_run.log`. 24/24 assertions true.
- `scripts/02_summarize.py` — writes `outputs/02_summary.json` (compact values/comparisons).
- `scripts/03_build_submission.py` — writes `submission.json`.
- `outputs/01_phase66_verification.json` — complete evidence: factor matrices/metrics/diagnostics, n18new audit, all product direct vs additive diffs, D histograms, comparisons, obstructions, assertions.
- `outputs/02_summary.json` — concise numeric summary.
- `outputs/01_run.log` — run log.

Run (from this member directory):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_phase66.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_summarize.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_build_submission.py
```

Only files under `members/c7-e-w3/` were written; no `__pycache__` or compiled artifacts are produced (pinned `-B`).
