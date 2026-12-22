# Phase 84 Pod E `c7-e-w3` — independent n18 D2069 baseline verification, rank-6 hitting feasibility theory, guidance, and exact probes

**Member:** `c7-e-w3` (pod `pod_e_entropy`). **Writes only under** `runs/phase84/pod_e_entropy/members/c7-e-w3/`.
**Verdict:** baseline **PASSES 95/95** checks (script 01), feasibility/guidance **58/58** (script 02), exact probes **29/29** (script 03) = **182/182 checks PASS**. **No probe lies strictly below the exact baseline; baseline-only.** Only exact sign-gauge ties equal it; every nontrivial probe is worse. Corridor unchanged; no global proof; w3 claims no new record.

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
Reproduce: run `scripts/01_verify_baseline_84.py`, `scripts/02_feasibility_guidance_84.py`, `scripts/03_probes_84.py`, `scripts/04_build_submission_84.py` from this member directory (~6 s + 21 s + 53 s + instant).

## 1. Baseline independently verified (script 01, 95/95, 6.1 s)

`K18` parsed from `PHASE84_BRIEF.md` equals the hard-coded transcript; shape 6x18, entries in F7, **canonical RREF, rank 6, pivots `[0,1,2,3,5,9]`**, nullspace dim 12, free columns `[4,6,7,8,10,11,12,13,14,15,16,17]`.
`K_sha256 = 24e5887e82750ba927780224c7cb72368c2b1c5b373dd43ec9b0ffd089f5229a`.

* **Hitting:** **bad 0 over all 7^6−1 = 117,648 nonzero codewords** by three independent enumerations (own_lib direct `coeffs @ K`, `hit_lib` chunked scan, 3+3 half-split broadcast); histograms and per-coordinate sums agree; projective-line check over all 19,608 lines passes (`lines_missing_a_class=0`, formula=brute=0).
  * hit histogram `{1:476, 2:3962, 3:13258, 4:24160, 5:28850, 6:24000, 7:14374, 8:6276, 9:1838, 10:382, 11:64, 12:8}`; hit min 1, max 12; every coordinate has 33,614 hits by linearity.
  * **476 critical (single-hit) words**; unique-hit coordinate counts `{0:22,1:6,2:4,3:48,4:4,5:24,6:4,7:92,8:48,9:2,10:94,11:2,12:6,13:6,14:22,15:2,16:44,17:46}`. Every critical word reconstructed with exactly one hit at recorded coordinate and value 3 or 4; coefficients unique/nonzero.
* **D = 2069:** `D = K^perp ∩ {0,±1}^18` by MITM splits (9,9),(8,10),(10,8),(7,11),(11,7) — all equal the same 2069-row set — plus a second vectorized MITM and exact syndrome-DP weight histogram equal to MITM. Kernel-exact, duplicate-free, negation-closed, contains 0.
  * weight histogram `{0:1, 3:2, 4:4, 5:12, 6:16, 7:38, 8:68, 9:100, 10:152, 11:184, 12:274, 13:412, 14:414, 15:262, 16:104, 17:24, 18:2}` (sum 2069).
  * `D_sha256_sorted_rows = 7bb317646d497d64b95c4d686d33f78669566975e9876f2e582b613f11f7141d`.
* **Exact Decimal (converged Decimal80/120/160; 80-vs-160 diffs <1e-76, 120-vs-160 <1e-116):**

```
R_phi  = 0.820148703660028165857767889573380878146407734779547047446448609530180340647422895299525395195111306783507257124625184319209116862140378467152453435101011515453
R2     = 0.521008356504971890817095990912725393473224867392198213195894017414429004643210204065012513918095858609251243266492571467462758959194086274214294021906125643194
R_J    = 0.371550226071576258607469329578994978162013007243367213014573412349742427557360603058982232733820936723784696296545426252233511902439756471758255340882310504835
R_full = -0.366134547234944770865391760945192772458576210540207338554415633357237205118612690347066317497898983396672786871859709106648747884485547572130900322333644831089
HminusL= 1.764207812222713146397885316228345927000828817264924644294667082674505038840635834085111111195310298339577191653342510305379496623422240903307208493242932791241
Ea     = 6.359843424194514652563341934984383364694653323195957266240061865100779882573635966361350135170348468975879491961046036500702848599815004093252554226948881075271
target = 3.745073971007465758864822510750642310504377260134188050339790529663806575470952610727334720288341550161037112631256597114242087533185414814440589927816692749933
Z      = 5.836946568352739364625686033299823119278184573271285728230832098574407802453353636238990171829490990432756325668340748010939154172503278949864836707123331763162
C_full = 0.03408358381113030580249588149557289609435473541247580779104772729023811510552047345685859094814859532175734494538777764706146646565624876974324359149601045879651
```

* Brief **Decimal70** token matches the first **66 significant digits**; residual `8.97e-68` (70-digit rounding of the final digits).
* Brief float pins match our Decimal160 to ≤`3.44e-15`; our float sequential trie is `R_phi 0.8201487036600259`, `R2 0.5210083565049679`, `R_J 0.3715502260715553`, `R_full −0.36613454723494465` (≤`2.44e-14` from ref). Brief floats are near-exact roundings, not bitwise own-float-trie values.
* Proven bounds verified: `R_phi ≥ R2 ≥ R_J ≥ 0`, `R_full < 0`, `R_phi < HminusL = ln Z`, all R-metrics `≥ −target`, `R_phi > n9 0.429682791149`, `R_phi ≤ 18 ln7 − target`, identities `R_phi+target = Σ Ephi_levels`, `R2+target = Σ EL_levels`.
* Natural-order trie nodes `[3,9,27,81,243,729,1053,1743,2069,2069,...,2069]`: first injective level **8**; `Ephi=EL=EH=0` for levels 9..17. `Ephi_levels = [0.6836994581,0.6322179805,0.6338803197,0.6537086525,0.5947238499,0.6706571669,0.1483782904,0.3710713848,0.1768855720, 0,...]`.

## 2. Rank-6 hitting feasibility & guidance (script 02, 58/58, 20.8 s)

**Derivation (exact for a hitting parent).** Changing only column `j`, `K'[:,j]=K[:,j]+v` (`v∈F7^6`), can only remove hits at `j`; a word with ≥2 baseline hits keeps one outside `j`, and there are no baseline bad words. Only the critical words `a∈E_j` (unique hit at `j`, value `c_j=aK_j∈{3,4}`) matter:
`bad(K') = #{a∈E_j : (c_j + a·v) mod 7 ∉ {3,4}}`.
(New value 0 is counted bad, so rank-drop zero words are included; hence every feasible replacement keeps rank 6, and any `v∈ker(B)` is feasible.)
With `B=RREF(E_j)` (`r_j×6`), `U=E_j[:,piv]`, `y=Bv`, `a=u^T B`: `a·v=u·y`, constraints `u·y∈{0,bval}`, `bval=1` if `c=3` else `6`; therefore
`#feasible v = |Y_j| · 7^{6−r_j}` of `7^6 = 117,648`, where `Y_j={y∈F7^{r_j}: U y satisfies all constraints}`.
Verified for every column by **direct enumeration of all 7^6 values of v** from the critical-word formula (equal to `|Y_j|·7^{6−r_j}` for all 18 columns; total feasible v = 144,910 / 2,117,682).

| col | m_j | r_j | \|Y_j\| | feasible v | frac |
|---:|---:|---:|---:|---:|---:|
|0|22|4|6|294|2.499e-3|
|1|6|2|2|4,802|4.082e-2|
|2|4|2|4|9,604|8.163e-2|
|3|48|6|4|4|3.400e-5|
|4|4|2|4|9,604|8.163e-2|
|5|24|5|12|84|7.140e-4|
|6|4|2|4|9,604|8.163e-2|
|7|92|6|4|4|3.400e-5|
|8|48|4|2|98|8.330e-4|
|9|2|1|2|33,614|2.857e-1|
|10|94|6|2|2|1.700e-5|
|11|2|1|2|33,614|2.857e-1|
|12|6|2|2|4,802|4.082e-2|
|13|6|2|2|4,802|4.082e-2|
|14|22|4|6|294|2.499e-3|
|15|2|1|2|33,614|2.857e-1|
|16|44|5|8|56|4.760e-4|
|17|46|5|2|14|1.190e-4|

Most flexible cols: 9,11,15 (33,614 each, r=1). Most rigid: cols 10 (2), 3/7 (4), 17 (14).

**Symmetries / gauge.**
* All **180** elementary row shears + all **15** row swaps re-RREF to K; 5 random GL(6,7) mixing matrices give identical rowspace, D set, metrics (`<1e-12`). Search spends nothing on row gauge.
* **±1 column sign flips are exact gauge:** all 18 single flips + 5 random multi-flip patterns give `D(K')=s⊙D(K)`, metrics invariant (`<1e-12`), bad0.
* **All 72 single-column scalings** λ∈{2,3,4,5} break hitting: brute bad = m_j exactly (min 2, max 94); rank stays 6.

**Single-entry RREF edits (648 = 6×18×6).** All 648 rank 6. Predicted bad = full 117,648-word brute bad for **all 648**. **312 feasible** (205 interior + 107 pivot columns) = 15 exact sign-gauge ties + **297 nontrivial, 0 improving**. Feasible by col `{0:14,1:25,2:26,3:2,4:25,5:9,6:25,7:1,8:13,9:31,10:1,11:31,12:25,13:25,14:14,15:31,16:7,17:7}`. Nontrivial R_phi range `0.826276…1.149320`, median ~0.899588. `D` among 312 hitting neighbors ranges **1661…2523** and is not monotone in R_phi (42 neighbors have D=2069 with worse R_phi).

**Column shears `K[:,j]+=a K[:,k]` (18×18×6=1944).** Predicted bad = full 117,648-word brute bad for **all 1944**. **936 feasible** = **18 diagonal** sign flips (`k=j,a=5`) + **918 off-diagonal**. Infeasible 1008; bad even, min positive 2. No need to assume only "structured" shears: 918/1836 off-diagonal shears preserve hitting, the rest break it.
* Important: among feasible shears, **41 are exact sign-gauge ties** = 18 diagonal sign flips + **23 off-diagonal shears** whose RREF equals a coordinate sign flip of K (all D=2069, metrics equal to baseline to float noise). The 23 off-diagonal gauge triples `(j,k,a)` are listed in `outputs/03_probes.json` (`shears.gauge_shears`); do not count them as new codes.

**Order landscape (fresh seed 840036, 136 orders).** Natural order `R_phi 0.8201487036600259`; **0 orders beat it**. Adjacent swaps: 9 touching first 9 coordinates worse, 8 swaps inside already-injective suffix 9..17 exact ties. All 17 nontrivial cyclic rotations worse (worst shift 7: `1.353134238`); reversed `+0.456696`; 100 fresh random perms min delta `+0.138857`, mean `+0.413276`, max `+0.630827`. Order is not a symmetry; polish newly found bases only.

## 3. Exact probes (script 03, 29/29, 53.3 s)

All 1,266 structural probes evaluated with exact RREF/rank, exact MITM D (split 9+9, kernel-checked), float trie metrics, and sign-gauge detection:
* **All 312 feasible single-entry edits:** rank6 all; D 1661…2523. 15 sign-gauge ties; **297 nontrivial, 0 improving**. Best nontrivial `(i=4,j=9,t=5, v=5)`: D **2069**, `R_phi 0.82627609528675695…`, `R2 0.5303690668`, `R_J 0.3851269323`, `R_full −0.4138398822` (`ΔR_phi=+0.00612739`). Best R2 `(2,9,2)` D1681 `R2 0.3649688997`, `R_phi 0.8969844454`; best R_full `(5,2,1)` D2523 `R_full −0.5475063237`, `R_phi 0.9373439200`.
* **All 936 feasible shears:** rank6 all; D 1661…2709. 41 gauge ties; **895 nontrivial, 0 improving**. Best nontrivial `(j=9,k=5,a=5)` = same RREF as single-edit `(4,9,5)` above, `R_phi 0.82627609528675695…`, D2069. Best R2 `(9,2,2)` D1681 `R2 0.3649688997`; best R_full `(2,15,3)` D2709 `R_full −0.6238516989`, `R_phi 1.0475886339`.
* **18 general feasible column replacements** (deterministic samples from exact Y_j sets, fresh seed 840041): rank6 all; 5 are gauge ties (D2069); 13 nontrivial all worse. Best nontrivial `(j=3, v=[0,0,0,5,1,0])`: D **2167**, `R_phi 0.8549659992766`, `R2 0.5646494380`, `R_J 0.3981599666`, `R_full −0.4140504135` (`ΔR_phi=+0.0348173`).
* **Fresh full-word brute validation samples:** best single edit, best shear, best general replacement each re-evaluated from scratch over all 117,648 words → bad 0, rank 6, D split(8,10) kernel-exact (2069/2069/2167). Six infeasible random replacements predicted bad 2,2,2,2,4,4 → brute bad exactly 2,2,2,2,4,4, rank6.
* **Decimal checks (6 probes):** exact Decimal80 shows both gauge ties (`gauge_tie_single_entry`, `gauge_tie_diagonal_shear`) agree with baseline Decimal160 to <1e-75 (tie); best nontrivial single edit, best nontrivial shear, second-best single edit, and best general replacement are all **strictly worse** in exact Decimal (`ΔR_phi = +0.006127391626728786…` for the first three, `+0.034817295616598215…` for general replacement). No probe below baseline. No R_phi≤0, no R2<0.
* **Verdict:** baseline-only; w3 finds **0** strictly better exact-verified candidates among 1,266 probes. The 41 shear gauge ties + 15 single-edit gauge ties + 5 general-probe gauge ties are exact sym ties, not records.

## 4. Files
* `submission.json`, `outputs/00_summary.json` — machine-readable summary.
* `scripts/01_verify_baseline_84.py` → `outputs/01_verify_baseline.json`, `outputs/critical_words.json`.
* `scripts/02_feasibility_guidance_84.py` → `outputs/02_guidance.json`.
* `scripts/03_probes_84.py` → `outputs/03_probes.json` (includes full compact rows for all 1,266 probes and all Decimal checks).
* `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` — own from-scratch library (Phase-83 lineage; no peer Phase-84 code imported); `baseline_data_84.py` — pinned rows/pins; `04_build_submission_84.py` — assembles summary/submission.

**Caveats:** finite verification/guidance only; no global/all-n proof; no claim that n18 D2069 is globally optimal or that no other structural move can improve it. Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`. EOH out of scope. Seeds: 840031, 840033, 840035, 840036, 840041, 840042 (distinct from prior phases).
