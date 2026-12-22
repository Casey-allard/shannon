# Phase96 c7-e-w1 submission

**Status:** FINALIZED

## Result

- **Core search negative:** no multi-column/rank1/pairwise/rank>=2 U beats any of the eight Phase95 records or secondary A=n21,B=n12. Exhaustive over F7^d_eff for B=n3,n6,n9,n12,n15 proves no U of any rank can (S_max=pnz_best); SA/ILS for B=n18,n21,n24,n27,n30new finds actual optimum=single-column and relaxed S_max=pnz_best; pairwise/general-U SA finds no lower.
- **Nested F2 mixing positive:** improved Phase95 records usable as source B: K=[[U,K_A],[K_B',0]], A=n21/n12 hitting. 9 actual nested candidates (n45,n54x2,n57,n60,n63,n66,n69,n72) with full K rows/RREF/rank/D formula/exact Decimal Rphi,R2,Rfull in outputs/06_nested_candidates.json.
- **Closure:** additive + nested F2 single-column Pareto DP up to 300 improves 84 lengths: every multiple of 3 in [45,300] except 48,51; exact Decimal Rphi for all 84 in outputs/05_nested_closure.json.

## Key exact records

- n45: `2.045838826880699631948027401740906350402915893137552200442849100272067675219060163205513985391459995687573026` (delta vs Phase95 0.0001516615080117134; comp ['f2', 'n21', 24, 13])
- n54: `2.450731391890805354186050257887718166638670198066656332129765435382401605171895258150642702580751027200092648` (delta vs Phase95 0.000387737164958768; comp ['f2', 'n12', 42, 10])
- n57: `2.580683479524308776860044500710527529232109285828044158627923868130694178065201080932911400157553003790487612` (delta vs Phase95 0.00030130196173772106; comp ['f2', 'n21', 36, 13])
- n60: `2.713337323670910870524617888311295502136642480406349465139267471176648674988057732742470481753641424678434245` (delta vs Phase95 0.0003112054241825035; comp ['f2', 'n21', 39, 13])
- n63: `2.840086430179001913150929902594562010882634432405082445014439085398930739861532201201848954060943990128551669` (delta vs Phase95 0.0003112054241660722; comp ['f2', 'n21', 42, 13])
- n66: `2.992425431624652987396077408176366502204287484512097964705497073444143769196507911309251805501703821641874736` (delta vs Phase95 0.00031120542418472397; comp ['f2', 'n21', 45, 13])
- n69: `3.132302610887621848929591840097847512194598434993468559761114508121461926033299126471988805289433594235250209` (delta vs Phase95 7.338763892894562e-05; comp ['add', 9, 60])
- n72: `3.258812999753183054984822557285600641651911473326528649066610917197048553500549330800953032415676677335136032` (delta vs Phase95 0.0003121052814609726; comp ['f2', 'n21', 51, 13])
- n300: `13.54473384757117786253746222540373892394207797252908374150676510418216739846810121318150934883211182299837094` (delta vs Phase95 0.00174329339761492; comp ['add', 9, 291])

## Verification

- hitting n12 bad_nonzero=0 / 2400; n21 bad_nonzero=0 / 823542.
- Z_A spread over all 2401 n12 cosets 3.1e-15; over 22 selected n21 cosets 3.6e-15.
- explicit-D vs mixture: Phase95 n24 diff 6.8e-14; nested toy A=n12 into B=n24_new D=3,415,259 diff 1.35e-11.

## Evidence files

- `README.md`
- `submission.json`
- `outputs/01_exact_small.json`
- `outputs/02_nested_coord.json`
- `outputs/03_sa_ils.json`
- `outputs/04_exact_relaxed.json`
- `outputs/05_nested_closure.json`
- `outputs/06_nested_candidates.json`
- `outputs/07_pairwise_generalU.json`
- `outputs/08_verify_formula.json`
- `outputs/09_final_summary.json`

Corridor unchanged; no global Theta(C7) claim; EOH out of scope.
