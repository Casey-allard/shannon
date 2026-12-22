# c7-e-w1 — Phase 63: tensor newest D153 record with n3 line, n6 Rphi-min, n9 C1 — new n15/n18/n21/n24 additive records

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 63 (`task-248`) |
| Target | Locate/verify K6min,K9C1,K3 rows; construct n15=D153×line,n18=D153×n6min,n21=D153×n9C1,n24 options; exact rank/hitting all codewords/D multiplicative/Rphi,R2,RJ,Rfull additive; report new records vs old |
| Status | **COMPLETE wall13.17s. All factors verified rank/hitting/D; all products built, rank/hitting brute-checked to EVERY nonzero codeword, D exact multiplicative (delta0), and Rphi/R2/RJ/Rfull additive to ≤1e−12. New records: n15 `Rphi .711578943243267` (D459,rank5; old .721743971163, improvement .010165027920); n18 `Rphi .855935684630979` (D1683,rank6; old .859365582298, improvement .003429897667); n21 `Rphi .988771071438750` (D6273,rank7; old .998936099358, improvement .010165027919). Best n24 additive option among four: n12² `Rphi 1.118176560579225` (D23409,rank8,R2 .668132733957902,RJ .503589134906613,Rfull −.288809360580407); other n24 options 1.141261734392391 (D18819), 1.152783088972315 (D18513), 1.187389617365416 (D14641). Rank corrections verified: K6min rank2 (not3), hence n18 rank6 (not7) and all n24 options rank8 (not10/12). All positive; n9 .429682791149 remains lower than n15/n18/n21; no Rphi≤0. No proof; no unconditional Theta claim** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase62.md](README_phase62.md), [README_phase61.md](README_phase61.md).
Natural logs; exact `trie21.trie_eval`/two-level φ; no φ-grid.

---

## 0. Factors verified exactly

| factor | rows | n | rank | D | hitting all words | R2 | Rphi | RJ | Rfull | H−L |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| **K12_D153** | newest Phase61 RREF | 12 | 4 | 153 | 2400 bad0 | .334066366979 | **.559088280290** | .251794567453 | −.144404680290 | 1.176138541482 |
| **K6_Rphimin** | `[[1,0,3,4,6,2],[0,1,0,3,2,0]]` | 6 | **2** | 11 | 48 bad0 | .171954789950 | **.296847404341** | .145891019450 | .048171111079 | .588069270741 |
| **K9_C1** | `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]` | 9 | 3 | 41 | 342 bad0 | .261451487651 | **.429682791149** | .202629573138 | −.047144442521 | .882103906111 |
| **K3_line_L123** | `[[1,2,3]]` | 3 | 1 | 3 | 6 bad0 | .081251211089 | **.152490662954** | .081251211089 | .081251211089 | .294034635370 |

K12 rows (order0..11):
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
K12 factor Rphi `.5590882802896151`, R2 `.33406636697896497`, RJ
`.25179456745262785`, Rfull `−.14440468029020348`, Z `3.241831803464918`,
Ea `4.029036883450888`, target `2.3725491578988067`. Matches newest
Phase61/62 record. K9_C1 Rphi `.42968279114913055`; K6min Rphi
`.29684740434135803`; line Rphi `.1524906629536505`.

**Rank correction:** K6_Rphimin has **2 rows/rank2** (not3); hence n18
=D153(rank4)+K6(rank2) has rank **6** (brief said7 in error); every n24
product below has rank **8** (not10/12). n15 rank5 and n21 rank7 are as
stated. All ranks verified independently by F7 elimination.

---

## 1. New additive records (contiguous tensor products K_A⊕K_B)

Construction: block-diagonal K with A coordinates first then B; zero
padding. D product `D=D_A·D_B` verified exact; hitting brute checked ALL
nonzero codewords; Rphi/R2/RJ/Rfull/target/Ea additive to numerical
zero (≤1e−12).

| product | n | rank | D | words brute checked | bad | R2 | **Rphi** | RJ | Rfull | H−L | old Rphi | improvement |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **n15=D153×line** | 15 | 5 | **459** | 16,806 | 0 | .415317578068 | **.711578943243267** | .333045778541 | −.063153469202 | 1.470173176852 | .721743971163 | **.010165027920** |
| **n18=D153×K6min** | 18 | **6** | **1683** | 117,648 | 0 | .506021156929 | **.855935684630979** | .397685586903 | −.096233569212 | 1.764207812223 | .859365582298 | **.003429897667** |
| **n21=D153×K9C1** | 21 | 7 | **6273** | 823,542 | 0 | .595517854630 | **.988771071438750** | .454424140590 | −.191549122811 | 2.058242447593 | .998936099358 | **.010165027919** |

- **n15 new Rphi record `.711578943243267`**, D459,rank5; beats prior
  n15 D141⊕line `.721743971163` by `.010165027920`. R2
  `.415317578068`, RJ `.333045778541`, Rfull `−.063153469202`.
- **n18 new Rphi record `.855935684630979`**, D1683,rank6; beats prior
  n18 n9C1² `.859365582298` by `.003429897667`. R2 `.506021156929`,
  RJ `.397685586903`, Rfull `−.096233569212`.
- **n21 new absolute record `.988771071438750`**, D6273,rank7; beats
  prior n21 D141×n9C1 `.998936099358` by `.010165027919` (and old shear
  best1.011856245252). R2 `.595517854630`, RJ `.454424140590`, Rfull
  `−.191549122811`.
- D deltas exactly0 for all; additivity deltas Rphi ≤5.6e−15, R2
  ≤4e−15, RJ ≤6.3e−13, Rfull ≤7.3e−16; hitting bad0 for every word.
- H−L additive: n15 1.470173176852, n18 1.764207812223, n21 2.058242447593.

---

## 2. n24 additive options (all four brute-checked 5,764,800 words, bad0)

| option (block factors) | rank | D | R2 | **Rphi** | RJ | Rfull | H−L |
|---|---:|---:|---:|---:|---:|---:|---:|
| **n12² = D153×D153** (best n24) | 8 | **23409** | .668132733957902 | **1.118176560579225** | .503589134906613 | −.288809360580407 | 2.352277082963613 |
| n15×n9C1 = D153×line×C1 | 8 | 18819 | .676769065719063 | 1.141261734392391 | .535675351679649 | −.110297911722109 | 2.352277082963620 |
| D153×(K6min)² | 8 | 18513 | .677975946878036 | 1.152783088972315 | .543576606353199 | −.048062458133110 | 2.352277082963621 |
| (K6min)^4 | 8 | 14641 | .687819159798206 | 1.187389617365416 | .583564077800679 | .192684444314188 | 2.352277082963610 |

- **Best additive n24 candidate: n12²**, **Rphi `1.118176560579225`**,
  D23409, rank8, R2 `.668132733957902`, RJ `.503589134906613`,
  Rfull `−.288809360580407`, H−L `2.352277082963613`.
- D multiplicative exact (23409=153²,18819=459·41,18513=153·121,
  14641=11⁴); Rphi/R2/RJ/Rfull additive to ≤1e−12 (deltas in JSON).
- All four options rank8 (because K6min rank2); all hitting all
  5,764,800 nonzero codewords bad0. All Rphi positive; no ≤0.
- H−L equal 2.35227708296361 across options (additive; line vs K6 etc).
- No prior n24 record in brief; this reports best among four explicit
  additive candidates; order permutations may alter contiguous product
  value only if mixing factors; all factor orders used are the optimized
  ones from records. No global n24 optimality claim.

---

## 3. Reproduction / artifacts / timing

- `scripts/tensor_products.py`: factor verification; block product
  construction; brute hitting all words chunked; exact `trie21.trie_eval`
  D/R2/Rphi/RJ/Rfull/H−L; additive/D comparisons; records summary.
- `outputs/tensor_products.json`: factors, products, expected additive
  deltas, D deltas, ranks/hitting counts/old records; `outputs/tensor_run.log`.
- Factor verification outputs:
  K12 D153 rank4 bad0/2400; K6min rank2 bad0/48,D11; K9C1 rank3 bad0/342,
  D41; K3line rank1 bad0/6,D3.
- Script wall **13.17 s** (includes brute hitting n24 four options each
  5,764,800 words; n24 trie evals ~1.5–2.0s each). No pycache/network/
  installs/git; writes only this member directory.

**Limits:** verified exact contiguous tensor products; no global minimum
proof; Rphi positive; n9 `.429682791149` still below new n15/n18/n21;
no Rphi≤0; no unconditional Theta claim; EOH out of scope.

---

## 4. Handoff to lead

- **New additive records (exact, all words hit, D product exact):**
  - **n15 `.711578943243267`**, D459,rank5 (old .721743971163, −.010165027920);
  - **n18 `.855935684630979`**, D1683,rank6 (old .859365582298, −.003429897667);
  - **n21 `.988771071438750`**, D6273,rank7 (old .998936099358, −.010165027919).
- **Best n24 option n12² `.1.118176560579225`**, D23409,rank8,R2
  `.668132733957902`,RJ `.503589134906613`,Rfull `−.288809360580407`;
  other n24 Rphi `1.141261734392391`, `1.152783088972315`,
  `1.187389617365416`; all rank8, all hitting bad0/5,764,800.
- **Rank corrections:** K6min rank2 (not3); n18 actual rank6 (not7);
  n24 options actual rank8 (not10/12). All checked by rank_mod7.
- K9C1 `.429682791149` remains below n15/n18/n21; all values positive;
  no Rphi≤0; no proof; no unconditional Theta claim.
