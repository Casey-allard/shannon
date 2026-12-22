# c7-e-w5 Phase-89 independent PTC audit - **PASS**

**Date:** 2026-12-22T10:55:02Z. **Role:** p89-w5.
**Scope:** independent audit of the n9 D47 K_ORDER baseline, all n9 candidates polled from w1/w2/w3/pod-e outputs, and n30=n21 D7721 (+) n9 propagation for any lower candidate.

## Checks
- baseline_checks_total: 61
- baseline_checks_failed: 0
- baseline_propagation_checks_total: 41
- baseline_propagation_checks_failed: 0
- candidate_distinct_rref: 1068
- candidate_rank3_audited: 1068
- candidate_near_band_decimal_audited: 51
- candidate_invalid_near_or_lower: 0
- candidate_exact_baseline_ties: 49
- candidate_near_higher: 2
- candidate_strictly_lower_rrefs: 0
- total_failed: 0

## Baseline n9 D47 K_ORDER (Phase-88 final record)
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

## Baseline n30 = n21 D7721 (+) n9 K_ORDER propagation
- checks 41/41 PASS; rank 10, pivots [0, 1, 2, 3, 4, 7, 11, 21, 23, 25], D 362887 = 7721*47
- Cartesian rows 362887, all syndrome-zero True, in box True, digest b804b2de81b56d5147dc3bc70998f31a31d03e47309c2d2e4f9304027168ea71
- Decimal180 Rphi 1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774112931
- Decimal180 R2 0.74633557298904251316943523856821236773962419485877234394266931589585567224557010704874142100868705194096096787520384449085505432455153847215833413105581984609153265506411091945744 > 0
- float product trie: {'D_size': 362887, 'n': 30, 'Z': 18.92239902041133, 'Ea': 10.538390093782716, 'target': 6.205663851157961, 'H': 9.14601020486107, 'C_full': 0.00365022930825452, 'lnZ': 2.9403463537045225, 'R_phi': 1.3658630973839045, 'R2': 0.7463355729878272, 'R_J': 0.5033783210025664, 'R_full': -0.5926985619761886, 'HminusL': 2.9403463537031094}

## Candidate poll
- snapshot 055449 at 2026-12-22T10:55:01Z; 99 peer files, 1256 raw matrix occurrences, 1068 distinct RREFs (1068 rank-3 audited)
- near-band 51: exact baseline ties 49, near-higher 2, strictly lower 0, invalid 0
- no strictly-lower candidate in this poll snapshot; baseline remains best

## Limitations
Finite peer-output polling snapshot + finite audits only; peers ran stochastic multi-strategy searches; no global optimality proof over rank-3 n9 codes; order DP is exact for coordinate permutations of one fixed D-set only; no all-n positivity proof; no Theta(C7) claim; R_phi remains the sole live positive entropy relaxation; EOH out of scope; corridor unchanged. Rho-phi/R2 values are finite-code relaxations, not capacities.

## Artifacts
- baseline_audit_json: `outputs/ptc_phase89_baseline_audit.json`
- baseline_audit_log: `outputs/01_baseline_audit.log`
- propagation_baseline_json: `outputs/ptc_phase89_propagation_audit_baseline.json`
- propagation_baseline_log: `outputs/03_propagation_baseline.log`
- new_best_audit_json: `outputs/ptc_phase89_new_best_audit.json`
- candidate_audit_json: `outputs/ptc_phase89_candidates_audit.json`
- candidate_inventory_json: `outputs/ptc_phase89_candidate_inventory.json`
- report_json: `outputs/ptc_phase89_report.json`
- report_txt: `outputs/ptc_phase89_report.txt`
- scripts: `scripts/`

## Method
- `scripts/audit_lib.py`: own audit library (RREF/rank/pivots over F7; hitting by vectorized base-7 enumeration and independent pure-Python odometer; D by direct 3^9 box scan, five MITM splits and independent syndrome DP; weight histogram/digest; float64 prefix trie; Decimal80/100/120/180 prefix trie; phi(C) two-valued extremizer).
- `scripts/01_audit_baseline.py`: full independent audit of n9 D47 K_ORDER (rank/RREF/pivots, hitting, D, float, Decimal80/100/120/180, K_ID relation, exact all-9! order DP).
- `scripts/02_scan_and_audit.py`: peer output snapshot, matrix extraction, RREF dedupe, rank-3 hitting/D/float audit of every distinct RREF, Decimal120 for near-band candidates.
- `scripts/03_audit_propagation.py`: n30=n21 D7721 (+) n9 factor audit, exact additive/multiplicative predictions, full float trie over the Cartesian D product, record comparison (baseline or candidate K-file / poll key).
- `scripts/05_audit_new_best.py`: full audit of the poll-min strictly-lower RREF plus grouping of all lower RREFs by exact Decimal120 metric.
- `scripts/04_final_report.py`: assembles this README, submission JSON/MD and outputs/ptc_phase89_report.{json,txt}.
