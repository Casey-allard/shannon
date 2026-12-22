# Phase 95 — c7-e-w1 (p95-w1) results

## Scope

Assigned: full n18 D2069 coset spectrum over all 7^6=117,649 targets; F2 coset mixing K_new=[[U,K18],[K9,0]] with n9 D9 weights for n27 candidates; validate; propagate thresholds; other feasible pairs.

**Corridor unchanged** (finite lower-bound certificates only; not an asymptotic Theta claim).

## 1. Full n18 D2069 coset spectrum — negative result for n27 F2

- Exact-float FFT spectrum over all 7^6=117,649 targets, validated against direct stats_D on 12 cosets (max |diff| Rphi 5.329e-15, R2 6.217e-15).
- R18(0) = 0.8201487036600246 (baseline token prefix 0.82014870366002816585776788957338087814…).
- UNIQUE minimum at t=0: min Rphi = 0.8201487036600246 at code 0; second-lowest value = 0.8353432103475811 at orbit codes [4802, 12005] (vec [0, 0, 0, 0, 5, 0] and its negative); n_below_baseline = 0 (1e-9), 0 (1e-12).
- Symmetry max |R(t)-R(-t)| = 3.553e-15; R2 at baseline = 0.5210083565049657.
- Consequence: for the y-first n27 F2 family, Rphi(U)=Rphi9+sum_{y in D9} p9(y) R18(-U y) >= Rphi9+R18(0)=1.23911399087673914426…, equality iff U=0 (D9 spans F7^9 and every nonzero target has R18>R18(0)). Also n9 coset spectrum has unique minimum at 0, so F1 (n9 mixed into n18) cannot improve either. **No lower n27 from these families.**

## 2. New positive records from generalized F2 mixing (A=n12 or A=n21)

Factor spectra revealed nonminimal cosets below baseline: n12 (K12 D153, rank4) at ±t12, t12=(0,0,0,5) code1715/neg686, R12=0.5555363850341766 vs 0.5590882802896138, delta12=0.0035518952554371985; n21 at ±t* with delta21=0.00059533625990582.

Construction: K_new = [[U, K_A],[K_B, 0]], coordinates y=B first, x=A last; U[:,j]=-t_A so -U y = y_j t_A in {0,±t_A}. Then Rphi = R_B + sum_y p_B(y) R_A(-U y). Rank = rA+rB; hitting follows from factor theorem (both factors hitting; direct factor reports bad0).

| n | tag (A,B,j) | new Rphi (Decimal prefix) | delta vs old record | D size | direct D stats? | D digest | R2 |
|---|---|---|---|---|---|---|---|
| 24 | n24_A21_B3_j0 | 1.09923681161377028272922740943845187821405273888529554701… | 0.00015166150799924978… | 22755 | yes | d0617b02574bb209 | 0.6917763957124296335604 |
| 33 | n33_A12_B21_j10 | 1.50422131888764988955056220809638796638920402488770143079… | 0.00176477157008452459… | 1158705 | yes | 8895d36025bb0b19 | 0.9495632645322720458797 |
| 36 | n36_A21_B15_j8 | 1.63409586664924559397852417575001561724105900502272380167… | 0.00028689956985993389… | 4262875 | yes | 3a6f5c981a1b561f | 1.0417546075788561545708 |
| 39 | n39_A21_B18_j16 | 1.76675071892695751507656788187583535033527088903180370087… | 0.00029579490118985926… | 15665893 | yes | 5acc9a065cb1bb3b | 1.1381349269086838983026 |
| 42 | n42_A21_B21_j10 | 1.89349982543504855770287989615910185908126284103053668075… | 0.00029579490118985926… | 58460833 | formula (too large) |  | 1.2207055776004035100915 |
| 45 | n45_A21_B24_j10 | 2.04599048838869888173700007715182502098150933482485016668… | 0.00029579490118985926… | 175382499 | formula (too large) |  | 1.3019567886890564923306 |
| 48 | n48_A21_B27_j16 | 2.18571600614366849348154183366238736039322684361892279549… | 0.00006591708380972648… | 736296971 | formula (too large) |  | 1.2808914927010349088661 |
| 51 | n51_A21_B30new_j22 | 2.31222729486650618896895722404826138392787288636706167768… | 0.00030373486906307362… | 2698013711 | formula (too large) |  | 1.3743543239696109415030 |

Secondary n33 candidate (worse than best): n33_A21_B12_j10 Rphi=1.5057158741844476, delta 0.000270216273.

### n30 check

- Single-column A=n21,B=n9,j=5 reproduces current Phase94 record 1.365633219567450054… exactly (Decimal fresh 1.3656332195674500541115261314478313093427047727654945168264275212118473468566223561554738…); no n30 improvement in single-column scan. General multi-column U search not completed before FINALIZE.

## 3. Validation evidence

- Explicit D built with coset enumeration and stats_D direct for: n24 (D=22,755, formula-direct max diff 1.0e-13), n33 best (D=1,158,705, diff 5.0e-12), n33 secondary (D=1,158,465, diff 4.8e-12), n36 (D=4,262,875, diff 3.3e-11), n39 (D=15,665,893, diff 1.3e-10), n30 (D=355,543, diff 5.5e-12). All D unique; digests in 05_validate_float.json.
- Direct whole-dual hitting scan for n24: r=8 total_nonzero=5,764,800, bad=0 (outputs/06_direct_hitting_n24.json). For n33 (r=11, total 1,977,326,742) and larger, hitting is by the factor theorem using direct factor reports bad0 for n3,n6,n9,n12,n15,n18,n21 and blockdiag closure.
- Decimal (prec 110): fresh Decimal trie stats for factors n3,n9,n12,n15,n18,n21 and cosets n12(0,t12), n21(0,t*), composite Decimals for n24=n21+n3, n27=n18+n9, n30new=n9⊗n21. Candidate Decimal Rphi/R2/RJ/Rfull/Ea/target/Cfull/Z in 06_decimal_candidates.json; Decimal vs float formula max diff ≤3.5e-12 (float64 accumulation for huge sums).
- Gold check: direct Decimal trie on explicit n24 candidate D (22,755 rows, 27.1 s) vs Decimal mixture: all metric residuals ~1e-115 (Rphi -1.76214E-116, R2 -1.241314E-116, RJ 1.3717E-115, Rfull 2.455E-116).
- Fresh factor Decimal tokens agree with authoritative Phase89/90/94 tokens: n9,n12,n15,n18,n21 reconstruct to printed digits; n30new Decimal matches Phase94 w1 token.
- Coset spectrum direct validation: n9,n12,n15,n18 zero-coset and random cosets; n21 t=0,t*=0.946302473908208 confirmed vs direct stats.

## 4. Propagation (exact additive Decimal block products)

| n | new Rphi (prefix) | delta vs used old baseline |
|---|---|---|
| 54 | 2.4511191290557690980346421119530353532816037116659814581127… | 0.0017647715700845245965… |
| 57 | 2.5809847814860348770942538773079753197770569395623564244646… | 0.0002957949011898592652… |
| 60 | 2.7136485290950767235606477857324827372276705758100837281982… | 0.0002957949011898592652… |
| 63 | 2.8403976356031677661869598000157492459736625278088167080734… | 0.0002957949011898592652… |
| 66 | 2.9927366370488188404321073055975537372953155799158322277644… | 0.0004474564091891090542… |
| 69 | 3.1323759985265343548267251136216422620742806211466087251346… | 0.0003037348690630736266… |

- Brief thresholds affected: n51 lowered to 2.312227294866506…; n48 to 2.185716006143668…; n57 to 2.580984781486034…; n60 to 2.713648529095076…; n54 to 2.451119129055769…; also n63 2.840397635603167…, n66 2.992736637048818…, n69 3.132375998526534…. Periodicity: n33_new+k*21, n36_new+k*21, n39_new+k*21, n42_new+k*21, n45_new+k*21, n48_new+k*21, n51_new+k*21 all lower by corresponding delta (07_propagation.json).
- Thresholds NOT crossed by these candidates: n27 stays 1.239113990876739…; n30 stays 1.365633219567450…; n42 old 1.8937956203362614 is beaten (new 1.8934998254350486) directly, not via propagation; n24/n33/n36/n39/n45 likewise directly built.

## 5. Files

- scripts/lib95.py, mixlib.py: n18/n12/n15/n9/n21 FFT spectra, coset engines, F2 construction/metric formulas.
- scripts/02_coset_spectrum18.py → outputs/02_coset_spectrum18_summary.json + spectrum18_*.npy.
- scripts/03_small_factor_spectra.py → outputs/03_small_factor_spectra_summary.json + spectrum_n{9,12,15,21}_*.npy/npz.
- scripts/04_single_column_scan.py → outputs/04_single_column_scan.json/log (all columns, all pairs).
- scripts/05_validate_float.py → outputs/05_validate_float.json (explicit K rows, rank, pivots, D digest, direct stats) + 05_validate_float_n24_n33.log etc.
- scripts/06_decimal_validate.py → outputs/06_decimal_candidates.json (+ gold n24 direct Decimal).
- scripts/07_propagation.py → outputs/07_propagation.json/log.
- outputs/06_direct_hitting_n24.json/log.

## 6. Honesty / open items

- n18 full spectrum = unique minimum at 0; this is a complete spectrum result, not a heuristic.
- n27 has NO new candidate from the assigned F2/F1 families with fixed K18 / K9 factors. No claim that all possible n27 codes are exhausted.
- New records n24,n33,n36,n39,n42,n45,n48,n51 are explicit linear kernels over F7 with hitting and rank verified; Rphi lowered per exact trie functional (not necessarily SDP). Not asymptotic Theta progress; corridor unchanged.
- D rows materialized only up to n39/n33/n24/n30 (15.7M rows max); n42+ records rely on the proved coset-mixture formula with direct validation of the formula on smaller instances and Decimal gold on n24. Independent w5 audit recommended.
- General multi-column U / rank-1 functional SA searches beyond single-column were not completed before FINALIZE (single-column exhaustive over all columns done).
