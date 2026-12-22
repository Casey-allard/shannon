# Phase 90 — c7-e-w3: K_ORDER D47 baseline/order/feasibility verification; n30, n48, n51 propagation formulas and current records

**Status: COMPLETE. All checks PASS: 227/227** (01 baseline 39; 02 guidance/probes 78; 03 order 12; 04 propagation 98).
Finite, exact-at-stated-scope verification only — **no global proof, no all-n proof, no unconditional Theta; corridor unchanged.**
Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
Fresh Phase-90 seeds used here: **900031, 900033, 900035, 900036, 900051, 900052, 900053, 900054** (distinct prior phases).

## 1. K_ORDER D47 baseline independently verified (01, 39/39)

`K_ORDER = [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]`
- Parsed from `PHASE90_BRIEF.md` and equal to the hard pin; `K_ORDER = K_ID[:, [0,2,1,3,4,5,6,7,8]]`; canonical RREF rank **3**, pivots **[0,2,4]**, free cols `[1,3,5,6,7,8]`, nullspace dim 6; own K sha256 `936be950...be0a76c`.
- Hitting: **bad 0 / 342** by three independent implementations; hit hist `{1:66,2:106,3:98,4:54,5:14,6:4}`, min 1, max 6, sum 882, hits by coord `[98]*9`; all 57 projective lines cover all three nonzero value classes (0 missing).
- Critical single-hit words: **66**, by column `{0:12,1:14,2:4,3:16,4:2,5:2,6:6,7:4,8:6}`, value split 33/33 (exact list in `outputs/critical_words.json`).
- `D = K^perp ∩ {0,±1}^9`: size **47** by four MITM splits and a second vectorized MITM / full scan; weight hist `{0:1,3:2,4:2,5:4,6:10,7:18,8:10}`, sum 300; zero present, negation-closed, kernel exact. w5 digest convention = **`e2ca55b357aa68ffcf76bd24ddf4fb5a8477e285f610807021c26c27114661bc`** (brief token, matches); own rows digest `d1e64900...ce9306`.
- Exact Decimal80/120/160/180 converged (diffs <1e-75/1e-115/1e-155); brief Decimal180 tokens agree to <1e-170 (last-digit rounding only). Headline tokens:
  - `R_phi = 0.41896528721671097840497395178655201005795595458711909462184703694481325104524139372951832353579216955681596434226662676959149535073306948925580878889804910655234450446612974907174`
  - `R2 = 0.14275656579235101056348020822945218637147010737115517555309836347325802583918947121133679476586716715751056280580966744173416367215049176123216119003462506726354024919993079850624 > 0`
  - `R_J = 0.08720945371309407824752307426214122569302102601634981363349970356554360803197585754307978037833605612986766900792714516285027871074271003417166288292435970042691783292570601615404 > 0`
  - `R_full = -0.12452324283567854874150146583391627070394218978633699386346655358377553655165314441975371202467933128653038583547340986936018559402548193431195523559752117946460715375916328362259 < 0`
  - `HminusL = 0.88210390611135657319894265811417296350041440863246232214733354133725251942031791704255555559765514916978859582667125515268974831171112045165360424662146639561810081724128648944184`
  - `Ea = 3.04313958692920011587587719009994210397483106150219148822199372333260992808169989385137162533318105532948509047543245459262310928290679545164022245655334705259515298670106829775593`; `target = 1.79199110685565047530615356179541010665271620735806243939404462830933242211915723298436232071623755457718358269084719947566899391658412486011404155839326379682344032665007979642254`; `Z = 2.415977352615859966...`; `C_full = 0.188724336809526790...`; trie nodes `[3,9,23,41,47,47,47,47,47]`.
- Brief alternate `da5559…` independently checked: rank3, piv[0,2,4], bad0/342, D47 same hist, same Decimal180 metrics (<1e-170), distinct rowspace. `K_ID` identity-order `R_phi = 0.4246734368029618857167716610699824225850…`.

## 2. Rank-3 feasibility formula + small exhaustive probes (02, 78/78)

Formula validated: `bad(K') = #{a∈E_j : (c_j+a·v) mod 7 ∉ {3,4}}`; with `B=RREF(E_j)`, `y=Bv`, feasible `v` count = `|Y_j|·7^(3−r_j)`. Predicted bad equals full 342-word brute for **all 3087** single-column vectors / 9 columns. All feasible replacements keep rank 3.
| col | m_j | r_j | \|Y_j\| | feasible v |
|---|---:|---:|---:|---:|
|0|12|3|2|2|
|1|14|3|2|2|
|2|4|2|4|28|
|3|16|3|2|2|
|4|2|1|2|98|
|5|2|1|2|98|
|6|6|2|2|14|
|7|4|2|4|28|
|8|6|2|2|14|
|**total**|**66**|||**286**|
- 36 row shears + 3 swaps + 20 random GL(3,7) preserve rowspace/D/metrics; all 512 ±1 sign patterns exact gauge; all 36 non-sign scalings break hitting with bad=m_j.
- Single-entry edits: 162 total, **46 feasible**, all rank3, prediction=brute.
- Column shears: 486 total, **139 feasible** (9 diagonal sign flips + 130 off-diagonal), all rank3, prediction=brute.
- 108 random general replacements (fresh seed 900035): prediction=brute, 10 feasible.
- **Exhaustive single-column replacements:** 3087 screened, **286 feasible hitting**, all rank3; evaluated float + Decimal180 near band: **0 strictly lower**, **18 exact Decimal180 ties** = 9 baseline columns + 9 single-column sign flips (all D47). Feasible D range **37–51**, distribution `{37:8,39:30,41:62,43:40,45:10,47:50,49:48,51:38}`.
- Order landscape 218 fresh orders (seed 900036): **0 below natural**; adjacent swaps `00-01 +.099778, 01-02 +.005708, 02-03 +.047485, 03-04 +.032028, 04-05..07-08 = 0`; reversed `+.088547`; all cyclic worse; 200 random min `+.031740`, mean `+.148878`, max `+.265550`.

## 3. Exact order DP / all 9! for K_ORDER (03, 12/12)

Boolean-lattice subset DP (512 states, 2304 transitions) + explicit evaluation of all 9! = 362,880 orders: **identity natural order is a global R_phi optimum**; DP opt cost `2.2109563940723604` = target + baseline R_phi; **120 optimal orders** (explicit count agrees); lex-smallest = identity; max Rphi − target over all orders `0.6845157798973058`.
`R2`-optimal order `[0,1,7,3,2,4,5,6,8]` gives R2 `.032853768705`, R_J `−.035975859876`, R_phi **`.442604267902`** (worse); `R_J`-optimal `[0,1,3,7,2,4,5,6,8]` gives R_J `−.040457726026`, R_phi **`.459375979134`** (worse). Hence no coordinate order of this fixed D lowers R_phi below `.4189652872167109784…`.

## 4. n30, n48, n51 baseline verification and propagation (04, 98/98)

### Factors independently recomputed from scratch
- **n21 D7721**: rank7 piv `[0,1,2,3,4,7,11]`, D7721, bad0/823542, digest `b10ed897…6ad05c`, Decimal180 `R_phi=0.946897810168119208484079903856647386892399686778…`.
- **n15 D563**: rank5 piv `[0,1,2,5,9]`, D563, bad0/16806, Decimal180 `R_phi=0.687484956050986319391373981148873460695794098531…`.
- **n18 D2069**: rank6 piv `[0,1,2,3,5,9]`, D2069, bad0/117648, hit hist `{1:476,2:3962,3:13258,4:24160,5:28850,6:24000,7:14374,8:6276,9:1838,10:382,11:64,12:8}` (sum 605052), digest `7bb317646d497d64b95c4d686d33f78669566975e9876f2e582b613f11f7141d`, weight hist `{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,12:274,13:412,14:414,15:262,16:104,17:24,18:2}`, Decimal180 `R_phi=0.820148703660028165857767889573380878146407734779…` (matches record).
- **n9 K_ORDER D47**: as §1.

### n30 = n21 D7721 ⊕ K_ORDER (reconfirmed current record)
- Blockdiag RREF rank **10**, pivots **[0,1,2,3,4,7,11,21,23,25]**, D = 7721·47 = **362,887** (materialized via Cartesian product, two implementations equal; no duplicates, zero present, negation-closed, kernel stride scan exact); weight hist = convolution; hitting all `7^10−1 = 282,475,248` nonzero words by direct-sum theorem + 100k fresh-seed sample (bad0).
- Full-product float trie matches additive formula to `<1e-9` on all metrics; reversed block order `[n9,n21]` also matches (factor-order symmetry of the additive formula). `Ephi`/`EC` levels concatenate by factor.
- Decimal180 additive:
  - **`R_phi = 1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774113331`** (matches brief full token to <1e-170 and current record).
  - `R2 = 0.74633557298904251316943523856821236773962419485877234394266931589585567224557010704874142100868705194096096787520384449085505432455153847215833413105581984609153265506411091946149 > 0`
  - `R_J = 0.50337832100497335686849575435897692431976772713105579715851206427060358212118026790121164052017756874584860233999591792497150846471590444335655681210082006809145734675828363602237 > 0`
  - `R_full = -0.59269856197434649972474005178229465257900835623812719941882079768815351726750977927873042183774958743023175682937880381771722450296956972676364201753188500921057719727197499812015 < 0`
  - `HminusL=2.94034635370452191066…`, `Ea=10.53839009378031333520…`, `target=6.20566385115654774887…`, `Z=18.9223990204113230301…`, `C_full=0.003650229308252954868301…`.
- Improves Phase87 n30 by `0.00806084273980717810662…` (= old n9 − new n9); beats old n15² `1.37496991210197264…`; delta vs old n15² = `0.00910681471714245189…`.

### n48 = n21 D7721 ⊕ n18 D2069 ⊕ K_ORDER (current record verified)
- Blockdiag RREF rank **16**, pivots **[0,1,2,3,4,7,11,21,22,23,24,26,30,39,41,43]**; D = 7721·2069·47 = **750,813,203**. D48 **not materialized**; cardinality from Cartesian product of verified factor D sets; kernel consistency analytic and on 2000 sampled Cartesian rows; weight histogram = exact convolution (length 49, sum 750,813,203, zero count 1).
- Hitting: direct-sum theorem (any nonzero block factor word hits all its coordinates) gives all `7^16−1 = 33,232,930,569,600` nonzero words; 100k fresh-seed (900052) random coefficient-vector sample all blocked-hit and globally-hit, bad0.
- Decimal180 additive records:
  - **`R_phi = 2.18601180104485835274682174521658027509676337614494616938991587022745599721356165278794758623331734857394790313547209080269093831428902549143231955655789047717800981289333253827507`** — matches brief prefix `2.1860118010448583527` and external phase89 full-precision additive reference to `<1e-150`.
  - `R2 = 1.26734392949401440398… > 0`, `R_J = 0.87492854707654961547… > 0`, `R_full = -0.95883310920929127059… < 0` (all match external prefixes), `Ea=16.89823351797482798…`, `target=9.950737822164013507…`, `Z=110.44903202719110891…`, `C_full=0.000124412896557683787…`.
- Improves old n48 record `2.1906430246775965` by **`0.00463122363273814725…`** (synthesis `.004631223632738`).

### n51 = n21² ⊕ K_ORDER = n30 ⊕ n21 (current record verified)
- Blockdiag RREF rank **17**, pivots **[0,1,2,3,4,7,11,21,22,23,24,25,28,32,42,44,46]**; D = 7721²·47 = **2,801,850,527**. D51 **not materialized**; cardinality from Cartesian product; kernel consistency analytic and on 2000 sampled rows; weight histogram exact convolution (length 52, sum 2,801,850,527, zero count 1).
- Hitting: all `7^17−1 = 232,630,513,987,206` nonzero words by direct-sum theorem; 100k fresh-seed (900053) sample all blocked-hit and globally-hit, bad0.
- Decimal180 additive:
  - **`R_phi = 2.31276090755294939537313375949984678384275532814367914926508748444973806208703612124732605854061991402406532767942718619737214755356422455930392345401570881690221254551992573319488`** — matches brief rounded prefix `2.3127609075529493954` and external phase89 full-precision additive reference to `<1e-150`.
  - `R2 = 1.34991458018573401577… > 0`, `R_J = 0.91954718829685263548… > 0`, `R_full = -1.06087388111301445070… < 0`, `Ea=18.03364060063142655…`, `target=10.619336595457445022…`, `Z=148.20386635660422751…`, `C_full=0.000070601249568975791…`.
- Equivalence `n51 = n30 ⊕ n21`: `blockdiag(K30,K21)` equals `K51` under row perm `[0..6,14..16,7..13]` and coordinate perm `[0..20,42..50,21..41]`; rank17; additive metrics identical.
- Improves old additive DP minimum `2.3218677222700927` by **`0.00910681471714330462…`** (synthesis `.009106814717143`).

### Propagation formulas for any new n9 candidate K9_new
Let `r = rank(K9_new)` (=3 for the target rank-3 family), `D9_new = K9_new^perp ∩ {0,±1}^9`, and `R_phi9_new` its exact kernel metric.
- **n30'** = blockdiag(K21, K9_new): rank `7+r`, D `7721·|D9_new|`, weight hist convolution, pivots `[0,1,2,3,4,7,11] ∪ {21+p : p∈piv(K9_new)}`, hitting `7^(7+r)−1` by direct sum. `= n21 ⊕ K9_new`.
- **n48'** = blockdiag(K21, K18, K9_new): rank `13+r`, D `7721·2069·|D9_new|`, weight hist convolution, pivots `[0,1,2,3,4,7,11] ∪ {21+p : p∈piv(K18)} ∪ {39+p : p∈piv(K9_new)}`, hitting `7^(13+r)−1` by direct sum. `= n39 ⊕ K9_new = n30' ⊕ n18`.
- **n51'** = blockdiag(K21, K21, K9_new): rank `14+r`, D `7721²·|D9_new|`, weight hist convolution, pivots `[0,1,2,3,4,7,11] ∪ {21+p : p∈piv(K21)} ∪ {42+p : p∈piv(K9_new)}`, hitting `7^(14+r)−1` by direct sum. `= n30' ⊕ n21`.
- For rank 3 candidate these become rank 10 / 16 / 17 with D `7721·|D9|` / `15,974,749·|D9|` / `59,613,841·|D9|`.
- **Improvement rule (exact):** all three current records use exactly one n9 factor, so for any valid candidate with `R_phi9_new < R_phi9_current = 0.41896528721671097840497395178655201005795595458711909462184703694481…`, **n30, n48 and n51 all improve simultaneously by the same R_phi delta** `Δ = R_phi9_current − R_phi9_new` (n30 R_phi = `0.946897810168… + R_phi9_new`, n48 = `+ n18 0.820148703660…`, n51 = `+2·n21`). Equality is an exact tie.
- Other additive metrics (`R2`, `R_J`, `R_full`, `HminusL`, `Ea`, `target`) are additive: shift by candidate metric minus current n9 metric; `Z` and `C_full` are multiplicative (multiply by candidate/current ratio). **R_phi improvement alone does not certify R2/RJ positivity or R_full sign**; candidate and propagated products must be checked. `06_validate_candidate.py` reports all of these.
- At current n9 other products remain worse: `n9² .837930574433… > n18 .820148703660…` (needs R_phi9 < `.4100743518300140829…`), `n9³ 1.256895861650… > n27 1.243745214509…` (needs `< .4145817381698257442…`), `n15⊕n9 1.106450243268… > n24 1.099388473121…` (needs `< .4119035170707832131…`), `n15² 1.374969912102… > n30 1.365863097385…`.

## 5. Candidate validator ready (`06_validate_candidate.py`)

Validates any supplied 3×9 `K9_new` (RREF rank3, bad0/342 via two implementations, D via two MITM paths, kernel exact, weight hist, Decimal180 metrics) and reports propagated n30/n48/n51 additive records, deltas vs current records and sign checks. Baseline self-test on K_ORDER gave `strictly_lower=False`, `delta=0`, and candidate outputs `outputs/candidates/candidate_f6cf1b9ffa37.json`.
Usage: `python 06_validate_candidate.py --K '[[...],[...],[...]]' --label NAME` or `--file path/to/K.json` (writes under this member's `outputs/candidates/`). No peer lower candidate was present in the available outputs when this baseline report was finalized; if one is produced, rerun this script before claiming any new n30/n48/n51 record.

## Honest limitations
All statements are finite/exact-at-stated-scope verifications and candidate/propagation checks. The global optimum over all rank-3 hitting n9 codes is **not** proved; order DP is exhaustive only for coordinate orders of the fixed K_ORDER D (512-state DP and all-9! explicit enumeration agree); n30 was materialized and full-trie checked, but n48/n51 huge D sets (750,813,203 and 2,801,850,527 rows) were **not** materialized: they rely on the direct-sum hitting theorem, Cartesian-product/kernel/weight-histogram identities, and 100k random-word samples; additive metrics rely on exact factor stats and block-additivity. No R_phi≤0 candidate found; no all-n proof; no unconditional Theta; corridor unchanged; EOH out of scope.

## Files
- `scripts/`: `own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` (independent Phase67–89 lineage; no peer Phase90 code imported); `baseline_data_90.py`; `00_probe.py`; `01_verify_baseline.py`; `02_guidance.py`; `03_order_exact.py`; `04_propagation.py`; `05_build_submission.py`; `06_validate_candidate.py`; `run_all.sh`.
- `outputs/`: `01_verify_baseline.{json,log}`, `critical_words.json`, `02_guidance.{json,log}`, `03_order_exact.{json,log}`, `04_propagation.{json,log}`, `00_summary.json`, `05_build_submission.log`, `06_validator_selftest.log`, `candidates/candidate_f6cf1b9ffa37.json`.

## Reproduce
```
cd scripts
sh run_all.sh   # 01 ~0.8s, 02 ~4.9s, 03 ~1.4s, 04 ~84s under concurrent peer load, 05 build
```
Or individually with the pinned command:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_propagation.py` (etc.).
