# c7-e-w5 Phase-90 independent PTC audit - **PASS**

**Date:** 2026-12-22T11:13:00Z. **Role:** p90-w5. **Timeline:** tree-6be26c8968d658d3. **Pod:** pod_e_entropy.
**Scope:** independent audit of the n9 D47 K_ORDER baseline, all n9 candidates polled from w1/w2/w3/pod-e outputs, and n30/n48/n51 (+ extra n27) propagation/records for any lower candidate.

## Checks
- baseline_checks_total: 61
- baseline_checks_failed: 0
- baseline_propagation_checks_total: 88
- baseline_propagation_checks_failed: 0
- candidate_distinct_rref: 2681
- candidate_rank3_audited: 2681
- candidate_near_band_decimal_audited: 480
- candidate_invalid_near_or_lower: 0
- candidate_exact_baseline_ties: 475
- candidate_near_higher: 5
- candidate_strictly_lower_rrefs: 0
- total_failed: 0

## Baseline n9 D47 K_ORDER (unchanged Phase-89/90 record)
- K rows: [[1, 4, 0, 5, 0, 6, 1, 6, 4], [0, 0, 1, 0, 0, 1, 0, 3, 5], [0, 0, 0, 0, 1, 4, 2, 4, 6]]
- rank 3, pivots [0, 2, 4], exact RREF True
- hitting bad 0/342: A=0, B=0; dual-method agree=True
- D 47 (direct 47, MITM {'4': 47, '3': 47, '5': 47, '2': 47, '6': 47}, syndrome DP 47); sets equal all=True, DP=direct True; valid=True
- weight hist {'0': 1, '3': 2, '4': 2, '5': 4, '6': 10, '7': 18, '8': 10}; digest e2ca55b357aa68ffcf76bd24ddf4fb5a8477e285f610807021c26c27114661bc
- float Rphi 0.41896528721671156, R2 0.14275656579235196, RJ 0.08720945371309718, Rfull -0.12452324283567706, H-L 0.882103906111358
- Decimal180 Rphi 0.41896528721671097840497395178655201005795595458711909462184703694481325104524139372951832353579216955681596434226662676959149535073306948925580878889804910655234450446612974907177
- Decimal180 R2 0.14275656579235101056348020822945218637147010737115517555309836347325802583918947121133679476586716715751056280580966744173416367215049176123216119003462506726354024919993079850625
- Decimal180 RJ 0.08720945371309407824752307426214122569302102601634981363349970356554360803197585754307978037833605612986766900792714516285027871074271003417166288292435970042691783292570601615407
- Decimal180 Rfull -0.12452324283567854874150146583391627070394218978633699386346655358377553655165314441975371202467933128653038583547340986936018559402548193431195523559752117946460715375916328362255
- Decimal180 HminusL 0.88210390611135657319894265811417296350041440863246232214733354133725251942031791704255555559765514916978859582667125515268974831171112045165360424662146639561810081724128648944181
- delta vs Phase-88 n9 D41 baseline: -0.00806084273980717810662166856888623953831624660651423818352506727198617925702043340247762763009891917263765058076303912816073583169257724801029908787502232126831712363619383747843
- K_ID identity order Rphi: 0.42467343680296188571677166106998242258501763819407725271953834088131507350992231482809204009193922383651784977204228017909480309240507092184310857147139988093093094397968356915805; order gain -0.00570814958625090731179770928343041252706168360695815809769130393650182246468092109857371655614705427970188542977565340950330774167200143258729978257335077437858643951355382008628
- exact all-9! order DP (Decimal100): min 0.41896528721671097840497395178655201005795595458711909462184703694481325104524139372951832353579216955681596434262524528, 120 optimal orders, identity optimal True; float64 DP 0.4189652872167111

## Baseline propagation records (n30, n48, n51) + extra n27
- checks 88/88 PASS; factors: n21 D7721 rank7 piv [0,1,2,3,4,7,11] hit bad0/823542; n18 D2069 rank6 piv [0,1,2,3,5,9] hit bad0/117648; n9 D47 rank3 piv [0,2,4] hit bad0/342.
- n30: n=30 rank=10 piv=[0, 1, 2, 3, 4, 7, 11, 21, 23, 25] D=362887 (7721*47)
  - Decimal180 Rphi 1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774112931
  - Decimal180 R2 0.74633557298904251316943523856821236773962419485877234394266931589585567224557010704874142100868705194096096787520384449085505432455153847215833413105581984609153265506411091945744 > 0
  - delta vs current record 0.000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000; prefix match True
  - full Cartesian float trie over 362887 rows: Rphi 1.3658630973839045; syndrome-zero True; digest b804b2de81b56d5147dc3bc70998f31a31d03e47309c2d2e4f9304027168ea71
- n48: n=48 rank=16 piv=[0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 26, 30, 39, 41, 43] D=750813203 (7721*2069*47)
  - Decimal180 Rphi 2.18601180104485835274682174521658027509676337614494616938991587022745599721356165278794758623331734857394790313547209080269093831428902549143231955655789047717800981289333253827099
  - Decimal180 R2 1.26734392949401440398653122948093776121284906225097055713856333331028467688878031111375393492678291055021221114169641595831781328374562474637262815296194548929335199728688641221643 > 0
  - delta vs current record 0.000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000; prefix match True
  - random Cartesian sample {'count': 2000, 'syndrome_zero': True, 'in_box': True}
- n51: n=51 rank=17 piv=[0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 25, 28, 32, 42, 44, 46] D=2801850527 (7721*7721*47)
  - Decimal180 Rphi 2.31276090755294939537313375949984678384275532814367914926508748444973806208703612124732605854061991402406532767942718619737214755356422455930392345401570881690221254551992573318685
  - Decimal180 R2 1.34991458018573401577539026890697254910777828234638951233224026831845331865195074288614604725150693672441137294459802153997594497695258518308450707207701462491952506092829104040863 > 0
  - delta vs current record 0.000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000; prefix match True
  - random Cartesian sample {'count': 2000, 'syndrome_zero': True, 'in_box': True}
- n27 (extra additive record): n=27 rank=9 piv=[0, 1, 2, 3, 5, 9, 18, 20, 22] D=97243 (2069*47)
  - Decimal180 Rphi 1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621345; R2 0.66376492229732290138057619914217757984469497476335338874899238088768703048239967527634930868396302576676180607230223890919692263134457803544645521194075071046535959142270629126524 > 0
  - archived n27 n21(+)n6 record 1.2437452145094772325434; delta -0.00463122363273808828065815864006711179563631063333385793170435352500640830733571097095628126909652365967677853310818891119938778712655204359173777600093937799692420763356545378655; strictly lower True
  - full Cartesian float trie over 97243 rows: Rphi 1.2391139908767528; syndrome-zero True; digest cd1f409ff0f30279c0645c4ee0b7ae910603e57104fd7c05e97601bad36dd946

## Candidate poll
- snapshot 061233 at 2026-12-22T11:12:57Z; 179 peer files, 6986 raw matrix occurrences, 2681 distinct RREFs (2681 rank-3 audited)
- near-band 480: exact baseline ties 475, near-higher 5, strictly lower 0, invalid 0
- no strictly-lower candidate in this poll snapshot; baseline remains best

## Limitations
Finite peer-output polling snapshot + finite audits only; peers ran stochastic multi-strategy searches; no global optimality proof over rank-3 n9 codes; order DP is exact for coordinate permutations of one fixed D-set only; n48/n51 use the exact direct-sum theorem + fully audited factors (their 750M/2.8B Cartesian D products are not enumerated row by row), n30 and n27 full Cartesian D products are enumerated and float-trie verified; random Cartesian samples and factor hitting are sanity checks, not proofs of global n9 optimality; no all-n positivity proof; no Theta(C7) claim; R_phi remains the sole live positive entropy relaxation; EOH out of scope; corridor unchanged. Rho-phi/R2 values are finite-code relaxations, not capacities. n27 new additive record is reported as an extra additive effect relative to the archived n27 record n21(+)n6 (Phase-79/83 value 1.2437452145094772325434).

## Artifacts
- baseline_audit_json: `outputs/ptc_phase90_baseline_audit.json`
- baseline_audit_log: `outputs/01_baseline_audit.log`
- propagation_baseline_json: `outputs/ptc_phase90_propagation_audit_baseline.json`
- propagation_baseline_log: `outputs/03_propagation_baseline.log`
- propagation_candidate_json: `outputs/ptc_phase90_propagation_audit_candidate.json`
- new_best_audit_json: `outputs/ptc_phase90_new_best_audit.json`
- candidate_audit_json: `outputs/ptc_phase90_candidates_audit.json`
- candidate_inventory_json: `outputs/ptc_phase90_candidate_inventory.json`
- factor_cache_json: `outputs/ptc_phase90_factor_decimals.json`
- report_json: `outputs/ptc_phase90_report.json`
- report_txt: `outputs/ptc_phase90_report.txt`
- scripts: `scripts/`

## Method
- `scripts/audit_lib.py`: own audit library (RREF/rank/pivots over F7; hitting by vectorized base-7 enumeration and independent pure-Python odometer; D by direct 3^9 box scan, five MITM splits and independent syndrome DP; weight histogram/digest; float64 prefix trie; Decimal80/100/120/180 prefix trie; phi(C) two-valued extremizer).
- `scripts/01_audit_baseline.py`: full independent audit of n9 D47 K_ORDER (rank/RREF/pivots, hitting, D, float, Decimal80/100/120/180, K_ID relation, exact all-9! order DP).
- `scripts/02_scan_and_audit.py`: peer output snapshot (w1/w2/w3/pod-e), matrix extraction, RREF dedupe, rank-3 hitting/D/float audit of every distinct RREF, Decimal120 for near-band candidates.
- `scripts/03_audit_propagation.py`: factor audits (n9, n21 D7721, n18 D2069), blockdiag rank/pivot/D checks, exact additive/multiplicative Decimal180 predictions, full Cartesian float tries for n30 and n27, record comparisons for baseline or lower candidate.
- `scripts/05_audit_new_best.py`: full audit of the poll-min strictly-lower RREF plus grouping of all lower RREFs by exact Decimal120 metric.
- `scripts/04_final_report.py`: assembles this README, submission JSON/MD and outputs/ptc_phase90_report.{json,txt}.
