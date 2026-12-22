# c7-e-w2 (p95-w2) — Phase95: full coset spectra, general F2 no-go for n27/n30, and 8 new single-column composite records

Pinned env: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All writes only under `runs/phase95/pod_e_entropy/members/c7-e-w2/`. Corridor unchanged; no all-n proof; EOH out of scope.

## HEADLINE

1. **Independent full coset spectra** computed fresh by FFT over F7^r for n3 (7), n6 (49), n9 (343), n12 (2401), n15 (16807), n18 (117649), n21 (823543) syndromes; direct MITM-coset validation at t=0, minima and random targets agrees to <=3e-14; cross-check against w1's independently computed arrays agrees to **max |diff| <= 5.33e-15** over all 823,543 n21 entries and <=3.55e-15 over all 117,649 n18 entries.
2. **No n27 F2 improvement with n18×n9**: the full n18 spectrum has its **unique global minimum at t=0**, R18(0)=0.820148703660023, next 0.835343210347581 (codes 4802/12005). Hence for every U, R_phi = R9+Σ_y p9(y)R18(-Uy) >= R9+R18(0) = n27 baseline 1.23911399087673914426...; equality only W=0. Current n27 record unchanged.
3. **No general-U improvement of n30 beyond the Phase94 record** (B-first/y-first order): exhaustive rank-1 over all 117,648 nonzero functionals x 6 image scalars = 705,888 pairs gives best objective 1.3656332195674417 = Phase94 record (within 8e-15 float FFT rounding), 18 pairs below baseline (3 unique W x 6 gauge reps), 0 below the Phase94 record; second distinct rank-1 objective 1.3656444513484884. For rank>=2, exhaustive max hyperplane mass of the n9 source distribution is Hmax=0.883059256515896 (at ell=[0,0,3,4,2,1]); with gain=0.000595336259906 and loss_min=0.0558860670237 the rigorous bound is gain*Hmax - loss_min*(1-Hmax) = **-0.006009641 < 0**. So **every** general U in F7^{7x9} gives R_phi >= baseline; the single-column Phase94 record is the global optimum of this F2 family. 10 SA runs over general W (seed 950211) never beat the record.
4. **NEW Phase95 records from general single-column F2 mixing** across all available factor pairs (independently recovered from our spectra; w1 scan corroborated). Eight composite records improve current records:
   n24, n33, n36, n39, n42, n45, n48, n51. Exact Decimal values, ranks, D formulas and explicit-D checks below. Immediate additive DP consequences also lower n54,n57,n60,n63 and every multiple of 3 in [54,300] (91 lengths total up to 300 vs the old DP; float DP in outputs/10_propagation_dp.json; exact propagation by w3/parent).
5. **Other feasible m×n9 pairs**: m=12×n9 cannot lower n21 (absolute lower bound R9+min R12=0.974501672251 > n21 record 0.946897810168; best F2 rank1 objective 0.976682070448484; rank>=2 excluded by exact hyperplane bound); m=15×n9 cannot lower n24 (unique min at 0; baseline R9+R15(0)=1.106450243268 > n24 record); n9×n9 best 0.837930574433 > n18; n6×n9 baseline 0.715812691558 > n15.
6. **Exact validation of the Phase94 n30 record** rebuilt from our F2 optimum: rank10, pivots [0,2,4,5,9,10,11,12,13,20], D=355543=11*7721+18*7517+18*7517 all distinct in kernel; direct float Rphi=1.365633219565225 (additive diff 2.25e-12); **Decimal60 Rphi = 1.365633219567450054111526131447831309342704772765494516826428...** matching Phase94 prefix, R2=0.756864098830163511350240949342598714724486021605236537051072..., Rfull=-0.690798414387365405246758712618628888789...; factor hitting h21 bad0/823542, h9 bad0/342; full direct C hitting scan **bad 0 / 282,475,248**.

## General F2 mixing formula (both n30 and the new records)

For codes A (rA x nA, coset-spectrum target) and B (rB x nB, source), B-first order (y=B block first, x=A block last):

```
K_new = [[ U , K_A ],          U in F7^{rA x nB}
         [ K_B ,  0  ]]        (rA+rB) x (nB+nA)
D_new = {(y,x): y in D_B, x in A_A(-U y)}
R_phi = R_B(0) + sum_{y in D_B} p_B(y) R_A(-U y)
```
(uses equal u^wt coset mass Z_A(t)=const, i.e. hitting of A; verified rel spread <=6.2e-16 for all factors).
For a **single column** U[:,j] = -t_A (t_A = low coset target of A): R = R_B(0) + p0*R_A(0) + p+*R_A(t_A) + p-*R_A(-t_A), with p's from coordinate j of D_B; D size = n0*|A_A(0)| + np*|A_A(t_A)| + nm*|A_A(-t_A)|.

The n27/n30 special case is A=n21/B=n9 (n30) or A=n18/B=n9 (n27). Every U in F7^{m x 9} induces W=U*M in F7^{m x 6} on the free coordinates of D9; because R_m is even in t, objective uses target = W z. Hyperplane bound above for rank>=2: if im(W) is not inside span(t_A) (dim1), L=W^{-1}(span t_A) is contained in a hyperplane; mass outside L maps to targets with R_A(t) >= next_above_base; inside L at most all mass can gain delta_A=R_A(0)-R_A(t_A).

## Spectra (scripts/01_spectra.py, outputs/01_spectrum_*.json, work/spec_*.npz)

| n | r | #targets | R(0) | global min | argmin | second/near | below-base codes |
|---|---|---|---|---|---|---|---|
| 3 | 1 | 7 | 0.152490662953650 | 0.152490662953650 | 0 | 0.180682229... (unique min at 0) | 0 |
| 6 | 2 | 49 | 0.296847404341358 | =R(0) | 0 | 0.370912... | 0 |
| 9 | 3 | 343 | 0.418965287216709 | =R(0) | 0 | 0.491644... | 0 |
| 12 | 4 | 2401 | 0.559088280289614 | 0.555536385034177 | codes 686,1715 = ±(0,0,0,2/5) | 0.607635... | 2 |
| 15 | 5 | 16807 | 0.687484956050986 | =R(0) | 0 | 0.692554... | 0 |
| 18 | 6 | 117649 | 0.820148703660023 | **=R(0) unique** | 0 | 0.835343210347581 (codes 4802,12005) | 0 |
| 21 | 7 | 823543 | 0.946897810168114 | 0.946302473908208 | codes 100989,17003 = ±t*, t*=(0,0,3,0,0,6,0) | 1.002783877191795 (codes 17,39) | 2 |

n18 details: max R 1.7015725; sizes 1922..4064; validation at t=0 and 4 random targets diff <=5.3e-15; cross-check vs w1 max 3.55e-15. n21: sizes 6850..16256; validation diff <=3.4e-14; cross-check vs w1 and Phase94 w1 R21_spec max 5.33e-15. n12/n15/n9/n6/n3 validation all pass (logs outputs/01_spectrum_*.log).

## General single-column scan (scripts/07_general_mix.py, outputs/07_general_mix.json)

Scanned all target spectra A in {n21,n12,n3} against all source factor codes B with available D_B: n3,n6,n9,n12,n15,n18,n21,n24=blockdiag(21,3), n27=blockdiag(18,9), n30new=Phase94 record. n3 has no coset below baseline, so only A=n21 (delta=0.0005953362599058) and A=n12 (delta=0.0035518952554372). Results reproduce w1's 04_single_column_scan structurally (same best j, same D size, same gain; float R values differ by <=2.4e-12 where w1 used direct-float trie baselines for n24/n27/n30; our Decimal in 08 is authoritative).

Only **8 lengths improve** current records (new value; old current; gain old-new):
- n24: A=21,B=3,j=0 -> 1.099236811613770282729... (old 1.0993884731217695; gain 1.516615080e-4)
- n33: A=12,B=21,j=10 -> 1.504221318887649889551... (old 1.5059860904577344; gain 1.764771570085e-3)
- n36: A=21,B=15,j=8 -> 1.634095866649245593979... (old 1.6343827662191206; gain 2.868995698750e-4)
- n39: A=21,B=18,j=16 -> 1.766750718926957515077... (old 1.7670465138281628; gain 2.957949012052e-4)
- n42: A=21,B=21,j=10 -> 1.893499825435048557703... (old 1.8937956203362614; gain 2.957949012128e-4)
- n45: A=21,B=24,j=10 -> 2.045990488388698881737... (old 2.0462862832899127; gain 2.957949012137e-4)
- n48: A=21,B=27,j=16 -> 2.185716006143668493482... (old 2.1857819232274782; gain 6.591708381e-5)
- n51: A=21,B=30new,j=22 -> 2.312227294866506188969... (old 2.3125310297355693; gain 3.037348690631e-4)

Other improving vs old current but not best after the scan: n33 alt A=21,B=12,j=10 = 1.505715874184442 (> new n33); n30 A=21,B=9,j=4/5 = old record (not lower); B=n6 n27 fails; all A=n12 with B<=n18 fail by baseline gap.

## Exact validation of the 8 new records (scripts/08_validate_candidates.py, outputs/08_validate_candidates.json)

K_new rows for all 8 candidates are stored in outputs/08_validate_candidates.json (`K_new`, `U_col`, `pivots`, `D_formula`, full `Rphi_decimal`).

| n | A,B,j | rank | pivots | D | Rphi Decimal (first 70 digits) |
|---|---|---|---|---|---|
| 24 | 21,3,0 | 8 | [0,1,3,4,5,6,7,14] | 22755 = 1*7721+1*7517+1*7517 | 1.0992368116137702827292274094384518782140527388852955470126782117976754 |
| 33 | 12,21,10 | 11 | [0,1,2,3,4,7,10,11,21,22,23] | 1158705 = 2069*153+2826*149+2826*149 | 1.5042213188876498895505622080963879663892040248877014307911492501750298 |
| 36 | 21,15,8 | 12 | [0,1,2,5,8,9,15,16,17,18,19,26] | 4262875 = 151*7721+206*7517+206*7517 | 1.6340958666492455939785241757500156172410590050227238016790610424527372 |
| 39 | 21,18,16 | 13 | [0,1,2,3,5,9,16,18,19,20,21,22,29] | 15665893 = 555*7721+757*7517+757*7517 | 1.7667507189269575150765678818758353503352708890318037008766194980045726 |
| 42 | 21,21,10 | 14 | [0,1,2,3,4,7,10,11,21,22,23,24,25,32] | 58460833 = 2069*7721+2826*7517+2826*7517 | 1.8934998254350485577028798961591018590812628410305366807517911122268546 |
| 45 | 21,24,10 | 15 | [0,1,2,3,4,7,10,11,21,24,25,26,27,28,35] | 175382499 = 6207*7721+8478*7517+8478*7517 | 2.0459904883886988817370000771518250209815093348248501666856617228417602 |
| 48 | 21,27,16 | 16 | [0,1,2,3,5,9,16,18,20,22,27,28,29,30,31,38] | 736296971 = 26085*7721+35579*7517+35579*7517 | 2.1857160061436684934815418336623873603932268436189227954984665349493858 |
| 51 | 21,30new,22 | 17 | [0,2,4,5,9,10,11,12,13,20,22,30,31,32,33,34,41] | 2698013711 = 124495*7721+115524*7517+115524*7517 | 2.3122272948665061889689572240482613839278728863670616776882046533162845 |

All: `rank == rA+rB`, all strictly below old current (gaps -1.517e-4,-1.765e-3,-2.869e-4,-2.958e-4,-2.958e-4,-2.958e-4,-6.592e-5,-3.037e-4 respectively). Hitting: factor hitting checked bad0 for K3,K6,K9,K12,K15,K18,K21; K24=blockdiag(K21,K3), K27=blockdiag(K18,K9), K30new are hitting by block/triangular closure; K_new is hitting by the triangular case split (top syndrome a!=0 -> A-block gives a.K_A; a=0,b!=0 -> B-block gives b.K_B).

Explicit D row construction checks (distinct/kernel/size/direct float trie):
- n24: 22,755 rows, distinct 22,755, kernel_bad 0, direct float Rphi 1.099236811613898 (diff vs Decimal float 1.28e-13), R2 0.691776395713.
- n33: 1,158,705 rows, distinct 1,158,705, kernel_bad 0, direct float Rphi 1.504221318887100 (diff -5.50e-13), R2 0.949563264531.
- n36: 4,262,875 rows, distinct 4,262,875, kernel_bad 0, direct float Rphi 1.634095866685706 (diff 3.65e-11), R2 1.041754607606.
- n39,n42,n45,n48,n51: D sizes 15.7M..2.7B, not materialized; validated by exact coset-union formula, rank, factor hitting, and Decimal additive Rphi (script 08). n24/n33/n36 outputs also include full weight histograms.

Decimal conventions: factor baseline R_B(0) tokens are the authoritative Phase94 tokens (n18/n21/n9/n12/n15 from w3 baseline_data_94; n24=N24_RPHI_DIRECT; n27=AUTH27; n30new=Phase94 new record); cosets R_A(0),R_A(±tA) were recomputed fresh with `trie_decimal` at prec70 inside 08 (token check diffs printed 0 to 30 digits). w1's quoted float predictions for n48/n51 carry up to ~2.4e-12 error from using direct-float trie baselines for n27/n30new; our Decimal values are exact to the stated precision.

## Multi-column / further-pair assessment (scripts/09_hmax_multi.py, outputs/09_hmax_multi.json)

For each source B the effective domain is span(D_B) of dimension d_B = 13,9,11,etc (note d_B = nB-rB-1 for nB>=12; D_B does not span all of ker K_B). Exact max hyperplane mass over all nonzero functionals:
- B n3 d1: Hmax=0.745250678963
- B n6 d3: 0.909081019974
- B n9 d6: 0.883059256516
- B n12 d7: 0.909081019974 (exact FFT over all 7^7 functionals)
Heuristic multi-start coordinate ascent lower bounds for larger d_B: n15 d9 0.762043249; n18 d11 0.853512978; n21 d13 0.832458714; n24 d14 0.909081020; n27 d17 0.909081020; n30new d19 0.786986347. (Not proofs for d>=9, but far below the break-even values.)
Rank>=2 can only beat baseline if Hmax exceeds Hcrit = loss/(delta+loss): **0.9894596** for A=n21 and **0.9318243** for A=n12. Every Hmax above (exact or heuristic) is far below both thresholds; margin >=0.0227 even for the largest heuristic values. Thus no rank>=2 multi-column map can beat the new single-column records in any of the relevant pairs (exact for B<=n12; strong heuristic evidence for larger B). For the winner pairs, losing single-column pairs are also ruled out by baseline gap > maximal delta_A. Single-column rank1 uses coordinate functionals; non-coordinate rank1 functionals on large sources B>=n12 were not exhaustively enumerated (7^{d_B} huge): only n9 was exhaustively scanned (Phase94 w1 + our 02; best mass 0.386131 = best coordinate, no better rank1).

## n27 and n30 no-go details and Phase94 record validation

- n18 spectrum: 0.820148703660023 at code 0 unique min; second 0.835343210347581; no target below baseline. Therefore R9+Σp9 R18(W z) >= 1.2391139908767326 float = record 1.239113990876739144... ; equality iff W z=0 for all z in D9; rank(D9 free coords)=6 => W=0. No n27 F2 record improvement (current n27 unchanged).
- n30 general U: O=R9+Σp9 R21(W z); only ±t* below baseline; gain=0.0005953362599058; next above base 1.002783877191795 => loss_min=0.0558860670237. Rank1 exhaustive 705,888 (ell,c) pairs: best[ell=[0,0,1,0,0,0],c=1] = 1.3656332195674417 (Phase94 record; 24 pairs within 1e-12 = 4 unique W x 6 reps; second distinct 1.3656444513484884; 18 pairs below baseline). Hmax(n9)=0.883059256515896 exact; rank>=2 upper bound -0.006009641<0 => excluded. SA 10 seeds/30k steps: best 1.3656332195674419, none lower.
- n30 Phase94 candidate rebuilt/validated in 04: K_new raw equals w1 K (bool true) and RREF equals w1 RREF; rank10 piv [0,2,4,5,9,10,11,12,13,20]; D=355543 distinct kernel rows, wt hist full; factor hitting bad0 (n21 0/823542, n9 0/342); direct C hostile-free hit scan total_nonzero=282475248 bad_nonzero=0; direct float Rphi=1.365633219565225, additive 1.365633219567475 (diff 2.25e-12); Decimal60 Rphi=1.365633219567450054111526131447831309342704772765494516826428, R2=0.756864098830163511350240949342598714724486021605236537051072, Rfull=-0.690798414387365405246758712618628888789039... matching Phase94 prefixes.

## Propagation / thresholds

No new n27/n30 improvement; Phase94 n48/n51 current etc were superseded by the new composite records. New additive DP (float, outputs/10_propagation_dp.json) using updated record costs for n3..63 shows **91 improved lengths up to 300**: {24,33,36,39,42,45,48,51} plus every multiple of 3 from 54 through 300. Key immediate values:
- n54=2.451119129055769 (n33_new+n21; old 2.4528839006258536)
- n57=2.580984781486035 (n42_new+n15; old 2.5812805763872247)
- n60=2.713648529095077 (n42_new+n18; old 2.7139443239962666)
- n63=2.840397635603168 (n42_new+n21; old 2.8406934305043576)
- n48=2.1857160061436685 (new n48; also n39_new+n9), n51=2.3122272948665064 (new n51).
Exact Decimal propagation to follow in w3/parent (our 10 file is float DP). Threshold ledger for hypothetical n27/n30 improvements is in outputs/05_propagation_thresholds.json; since 07/08 supersede those baselines, use parent updated thresholds.

## Files

Scripts: `lib95.py` (constants, FFT coset spectrum, MITM coset engine), `01_spectra.py`, `02_optimize_n30.py`, `03_n27_other.py`, `04_validate_record.py`, `05_propagation.py`, `07_general_mix.py`, `08_validate_candidates.py`, `09_hmax_multi.py`, `10_propagation_dp.py`.
Outputs: `01_spectrum_{3,6,9,12,15,18,21}.json/.log`, `02_optimize_n30.json/.log`, `03_n27_other.json/.log`, `04_validate_record.json/.log`, `05_propagation_thresholds.json/.log`, `07_general_mix.json/.log`, `08_validate_candidates.json/.log`, `09_hmax_multi.json/.log`, `10_propagation_dp.json`.
Work: `spec_*.npz` full spectra arrays, `Knew_raw.txt`.
Submission: `submission.json`, `submission.md`.

## Honest limitations

Finite/float FFT spectra (accuracy ~5e-15) and exact Decimal validation at prec70 for candidates; no global optimality proof for factor codes or the new records beyond scalar/rank reasoning; no all-n proof; no unconditional Theta; corridor unchanged; EOH out of scope. Hmax for d>=9 is heuristic lower bound (not proof), though far below break-even. Non-coordinate rank-1 functionals on large source B>=n12 not exhaustively enumerated. Exact Decimal propagation across all 91 lengths not recomputed here (float DP in 10; w3/parent authoritative).
