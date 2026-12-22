# Phase97 c7-e-w1 submission

**Status:** FINALIZED. **Role:** w1 pod_e_entropy (closure extension/asymptotics + alternate cosets/multi-column tests).
Pinned python; all writes under `members/c7-e-w1/`. Corridor unchanged; no global Theta claim; EOH out of scope.

## Result

1. **Closure extended to N=10000 (all multiples of 3 through 9999).** Optimized additive
   Pareto merge gives exact Phase96 replication at N<=300 (`max_dR=0`, `max_dpmax=0`,
   0 frontier mismatches), 14.5 s to N=10000, max frontier 13, mean 1.1653; frontier size 1
   for all n>=282 and pmax reaches the fixed point (double precision) by n~210.

2. **New strict lower records >300: 3233/3233 multiples of 3 in [303,9999].** All strictly
   below both additive baselines extended to N=10000:
   base-atom additive delta `[0.0042905082, 0.1502938974]` (max n9987);
   Phase96-record additive delta `[8.3297358687e-5, 0.0109816401]` (min n303, max n9903).
   First exact values (300-digit replay, `outputs/09_highprec_records.json`):
   - n303 `13.67124412141821671816385512870893526746565916930109660291749522882495815702899...`
     rank 101, `[[9, [n21*14]]]` (seed n9 + 14 F2 A=n21 steps).
   - n306 `13.80973748138431641962300934134445931435839561211956491514530972857712944640825...`
     rank 102, `[[21, [n21*13, n12*1]]]`.
   - n309 `13.93969948005785185043524314025245420874321211818936397930674330581656267778181...`
     rank 103, `[[15,[n21*14]]]`.
   - n312 `14.07235319534651877877322921629551082954937793819199572383413183903533636672112...`
     rank 104, `[[18,[n21*14]]]`.
   - n315 `14.19910230185460982139954123057877733829536989019072870370930345325761843159459...`
     rank 105, `[[21,[n21*14]]]`.
   - n318 `14.35144130330026089564468873616058182961702294229774422340036144130283146092957...`
     rank 106, `[[3,[n21*15]]]`.
   - n321 `14.49131848256322975717820316808206283960733389277911481845597887598014961776636...`
     rank 107, additive `[[9,[]],[18,[n21*14]]]`.
   - milestones: n600 rank200, n1200 rank400, n3000 rank1000, n9996 rank3332, n9999 rank3333;
     full exact values/recipes in 09 and 03 outputs.
   Rank is exactly n/3 for every record.  D support sizes follow the recursive definition
   `|D_add|=|D_a||D_b|`, F2 `|D_new|=n0*sz0+(n_+ + n_-)*szt`; milestone exact D sizes are
   in `03_exact_records.json` (n303 56 digits, n600 111, n1200 222, n3000 555, n9999 1849).

3. **Asymptotics / fixed point.**
   - `p* = 0.5260475418008435153238273859896598040768669968576175172599212397134607949558099360410617960977417861212143994875138469084347603506549491425521770699435968759379089837345402076276017303842860879901880393485828...`
     shared by `H_n21` (root k=13) and `H_n12` (root k=10); exact differences 3e-210
     (context rounding). All c=1..6 alternate coset maps share p*; c=0 fixed point lower.
   - `rho21 = (R21(0)-delta21 p*)/21 = 0.0450754588091453278950621047272676807100671097336...`
   - `rho12 = (R12(0)-delta12 p*)/12 = 0.0464349845434798700080441366510306147906549274857...`
   - additive atom rate `R21/21 = 0.045090371912767581356384757326507...` (n21 F2 tower wins).
   - Observed `min R(n)/n = 0.04507549210015911` at n=9996 over n<=9999.
   - No limit cycle: optimal pmax sequence increases monotonically to p* with contraction
     slopes 0.1133326 (H21) / 0.1371721 (H12) at their argmax coordinates.
   - Tail offsets C_r and limiting recipes (n≡r mod21):
     r0 n9996 0.000332776973832 `[[21,n21*475]]`;
     r3 n9999 0.017445401992047 `[[3,n21*476]]`;
     r6 n9981 0.022096204827580 `[[9,[]],[18,n21*474]]`;
     r9 n9984 0.013380102247182 `[[9,n21*475]]`;
     r12 n9987 0.016647085785846 `[[21,n21*474,n12*1]]` (n12 optimally last);
     r15 n9990 0.011382708031946 `[[15,n21*475]]`;
     r18 n9993 0.008810046893176 `[[18,n21*475]]`.

4. **Alternate A cosets / multi-column / rank1 tests on nested records: NEGATIVE.**
   - Full spectra n9/n12/n15/n18/n21: only n12,n21 have cosets below R(0), exactly ±t_A
     (n12 delta 0.0035518953, loss_min 0.0485472183; n21 delta 0.0005953363, loss_min
     0.0558860670). n9/n15/n18 have none. Alternate c*t cosets c=±2,±3 have positive
     losses (n21 0.0789523/0.124076; n12 0.0955274/0.1203379) => pure coordinate maps
     into them have negative gain.
   - 39 nested sources (n45..n300 plus tail 303,306,315,360,600,1200,3000,9999) evaluated
     by exact structured transfer-matrix (21-state scalar / 147-state pair; additive chains
     convolved). Coordinate pnz = pmax to <=1.32e-14; all scalar multiples of coords tested;
     no improvement.
   - 29,574 sparse 2-coordinate functionals on n45..n72: no gain above baseline (best 0
     from annihilator-trivial functionals, else negative).
   - SA/ILS general rank1 on 12 sources (n45,54,57,60,63,66,69,72,90,120,189,300):
     best gain = coordinate baseline to <=1.95e-18 float; no improvement; relaxed S<=pmax.
   - Rank>=2 / multi-column: 11 sources x both outer A, target plane span(t_A,u_min);
     genuine rank2 best gains all negative (n21 [-0.01412974,-0.01005099],
     n12 [-0.01792395,-0.00803594]) vs positive coordinate baselines; 0 beats; L_search
     (min P(a!=0) over searched nontrivial functionals) in [0.09091898,0.25474932];
     hyperplane bound delta-(delta+loss_out)L_search negative for all.  Search-based
     negative evidence (not a global proof over all nested functionals); no propagation
     or closure update needed.

## Verification

- 03 exact replay reproduces all 84 Phase96 exact values bit-for-bit (`max dR=0`,
  `max dpmax=3.3e-209`); order-optimized recipes: rank=n/3 for all; recipe replay
  (53 records) max dR=1e-208, dR2=1e-207, dpmax=0.
- 09 300-digit replay matches independent `pod_v_verify/c7-v-w2` exact DP for all 3233
  records to `2.60e-175` in R and `7.72e-180` in pmax, 0 rank mismatches.
- 02 closure N300 exact match with Phase96 output.

## Evidence files

- `README.md`, `submission.json`, `submission.md`
- scripts: `lib96.py`, `lib97eval.py`, `01_asymptotics.py`, `02_extend_closure.py`,
  `03_exact_records.py`, `04_tail_asymptotics.py`, `05_alt_cosets_spectra.py`,
  `06_nested_scan.py`, `07_rank2_nested.py`, `09_highprec_records.py`
- outputs: `01_asymptotics.json`, `02_extend_closure.json`, `03_exact_records.json`,
  `04_tail_asymptotics.json`, `05_alt_cosets_spectra.json`, `06_nested_scan.json`,
  `07_rank2_nested.json`, `09_highprec_records.json`, `10_summary.json` (+ logs)
