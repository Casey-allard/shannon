# Phase 89 — c7-e-w3: K_ORDER D47 baseline verification, rank-3 feasibility/exhaustive probes, exact order DP, n30 propagation

**Status: COMPLETE. All checks PASS: 174/174** (01 baseline 39; 02 guidance/probes 78;
03 order 12; 04 propagation 45).
Finite, exact-at-stated-scope verification only — **no global proof, no all-n proof,
no unconditional Theta; corridor unchanged.**
Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 1. K_ORDER D47 baseline independently verified (01, 39/39)
`K_ORDER = [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]`
- parses from `PHASE89_BRIEF.md` and equals the hard pin; `K_ORDER = K_ID[:, [0,2,1,3,4,5,6,7,8]]`;
  canonical RREF rank **3**, pivots **[0,2,4]**, free cols `[1,3,5,6,7,8]`, nullspace dim 6;
  K sha256 (own convention) `936be950ba405af8ca3de4c103aa50748a31a4a45e6d6e10374a4abb4be0a76c`.
- hitting: bad **0 / 342** by three independent implementations (own chunked scan,
  brute, projective-line); hit hist `{1:66,2:106,3:98,4:54,5:14,6:4}`, min 1, max 6,
  sum 882, hits by coordinate `[98]*9`; rank-3 line theorem: all 57 projective lines
  cover all 3 nonzero value classes (0 missing).
- critical single-hit words: **66**, by column `{0:12,1:14,2:4,3:16,4:2,5:2,6:6,7:4,8:6}`,
  value split 33/33, reconstructed exactly (`outputs/critical_words.json`).
- `D = K^perp ∩ {0,±1}^9`: size **47** by four MITM splits `(4,5),(5,4),(3,6),(6,3)` (all equal),
  second vectorized MITM, and full `3^9` scan; weight hist `{0:1,3:2,4:2,5:4,6:10,7:18,8:10}`,
  sum 300; zero present, negation-closed, kernel exact.
  - own row-hash `d1e649000880d6985497f91609a7507acac56f2ad5e15856b62e1a2629ce9306`
    (repr-sorted `1c7b2fc460ace656cc07764cb83c4f969ef52af285b7d6c4d9329f63d400f039`);
  - w5 audit convention `sha256(sorted int8 rows bytes || str(shape))` =
    **`e2ca55b357aa68ffcf76bd24ddf4fb5a8477e285f610807021c26c27114661bc`**, matching the
    brief's Ddigest token for K_ORDER. (The two tokens are different hash conventions,
    not a discrepancy.)
- exact Decimal80/120/160/180 converged (diff <1e-75/1e-115/1e-155); brief Decimal180 tokens
  agree to <1e-170 (last-digit rounding only):
  - R_phi = `0.41896528721671097840497395178655201005795595458711909462184703694481325104524139372951832353579216955681596434226662676959149535073306948925580878889804910655234450446612974907174`
  - R2 = `0.14275656579235101056348020822945218637147010737115517555309836347325802583918947121133679476586716715751056280580966744173416367215049176123216119003462506726354024919993079850624` (>0)
  - R_J = `0.08720945371309407824752307426214122569302102601634981363349970356554360803197585754307978037833605612986766900792714516285027871074271003417166288292435970042691783292570601615404` (>0)
  - R_full = `-0.12452324283567854874150146583391627070394218978633699386346655358377553655165314441975371202467933128653038583547340986936018559402548193431195523559752117946460715375916328362259` (<0)
  - HminusL = `0.88210390611135657319894265811417296350041440863246232214733354133725251942031791704255555559765514916978859582667125515268974831171112045165360424662146639561810081724128648944184`
  - Ea = `3.04313958692920011587587719009994210397483106150219148822199372333260992808169989385137162533318105532948509047543245459262310928290679545164022245655334705259515298670106829775593`
  - target = `1.79199110685565047530615356179541010665271620735806243939404462830933242211915723298436232071623755457718358269084719947566899391658412486011404155839326379682344032665007979642254`
  - Z = `2.41597735261585996610915302475978177278699040324138041123675158438630306467534285333719608873920176157017117960235815078887137899260969689569574414566353045075427972866648613186108`
  - C_full = `0.188724336809526790483587247153686122820703276256554319522424702792726116492864497736898027665218844853501466018400901801268817233074875864140271337315453415632458065387194305310980`
  - trie nodes `[3,9,23,41,47,47,47,47,47]`; identities `Rphi+target=ΣEphi`,
    `R2+target=ΣEL`, `H−L=ln Z`, `target=Ea·ln(1/u)`, `Rphi ≤ 9 ln 7 − target` all pass.
- brief alternate `da5559…` (`K_ALT_DA`) independently checked: RREF rank3 piv [0,2,4], bad 0/342,
  D=47 same weight hist, same Decimal180 metrics (<1e-170), distinct rowspace from K_ORDER.
  `K_ID` natural-order identity R_phi = `0.4246734368029618857167716610699824225850…`
  (own D is the coordinate relabel of K_ORDER's D by the order).

## 2. Rank-3 feasibility formula + small exhaustive probes (02, 78/78)
Formula (validated): for `K'[:,j]=K[:,j]+v`,
`bad(K') = #{a∈E_j : (c_j + a·v) mod 7 ∉ {3,4}}`; with `B=RREF(E_j)`, `U=E_j[:,piv]`, `y=Bv`:
`a·v=u·y`, constraints `u·y∈{0,1}` (c=3) or `{0,6}` (c=4); hence
`#feasible v = |Y_j|·7^{3−r_j}`. Predicted bad equals full 342-word brute for **all 3087 vectors**,
all 9 columns. All feasible replacements keep rank 3.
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
- gauge: 36 row shears + 3 row swaps + 20 random GL(3,7) trials preserve rowspace/D/metrics;
  all 512 ±1 sign patterns exact gauge (bad0, D sign-relabelled, max metric diff <1e-12);
  all 36 non-sign scalings break hitting with bad=m_j (2..16).
- single-entry edits: 162 total, **46 feasible**, all rank 3, predicted=brute for all.
- column shears: 486 total, **139 feasible** (9 diagonal sign flips + 130 off-diagonal),
  all rank3, predicted=brute for all.
- 108 random general replacements (fresh seed 890035): predicted=brute, 8 feasible.
- **EXHAUSTIVE single-column replacements:** 3087 screened, **286 feasible hitting**,
  all rank3, evaluated (float + Decimal180 near band): **0 strictly below K_ORDER**
  (no float lower <−1e-12, no Decimal lower); **18 exact Decimal180 ties**, exactly the
  9 baseline columns + 9 single-column sign flips (all D=47). Feasible-candidate D range
  **37–51**, distribution `{37:8,39:30,41:62,43:40,45:10,47:50,49:48,51:38}` (not monotone in R_phi).
- order landscape 218 orders (fresh seed 890036): 0 below natural; adjacent swaps
  `00-01 +.0998, 01-02 +.005708, 02-03 +.0475, 03-04 +.0320, 04-05..07-08 = 0`;
  reversed +.0885; all cyclic worse; 200 random min +.005709, mean +.150652, max +.265450.

## 3. Exact order DP / all 9! for K_ORDER (03, 12/12)
Boolean-lattice subset DP (512 states, 2304 transitions) + explicit evaluation of all
9!=362,880 orders: **identity natural order is a global R_phi optimum**; DP opt cost
`2.2109563940723604` = target + baseline R_phi; **120 optimal orders** (explicit count
agrees); lex-smallest = identity; max/minus target over all orders = 0.6845157798973058.
`R2` optimal order `[0,1,7,3,2,4,5,6,8]` gives R2 .032853768705, R_J −.035975859876,
R_phi **.442604267902** (worse); `R_J` optimal order `[0,1,3,7,2,4,5,6,8]` gives
R_J −.040457726026, R_phi **.459375979134** (worse). Hence no coordinate order
(or column permutation of K) lowers R_phi below `.4189652872167109784…`.

## 4. n30 = n21 D7721 ⊕ K_ORDER propagation, formulas, thresholds (04, 45/45)
Recomputed both factors from scratch: n21 D7721 (rank7, piv `[0,1,2,3,4,7,11]`, bad0/823542,
D=7721, digest `b10ed897…6ad05c`, Decimal180 converged); n15 D563 (rank5,
piv `[0,1,2,5,9]`, bad0/16806, D=563, digest `085acc89…67b9b9`, Decimal180 converged).
Then `K30 = blockdiag(K21, K_ORDER)`:
- rank **10**, canonical RREF, pivots **`[0,1,2,3,4,7,11,21,23,25]`**, D = 7721·47 =
  **362887** (Cartesian of the two D sets; both implementations equal; no duplicates;
  kernel exact; zero present; negation-closed); weight hist = convolution of factor
  histograms.
- hitting all `7^10−1 = 282,475,248` words by the direct-sum theorem (every nonzero
  factor word hits; a nonzero pair has at least one nonzero factor) + 100k fresh-seed
  (890051) random-word check bad 0. Not materialized.
- full-product float trie matches factor-additive float to <1e-11 on all metrics;
  `Ephi`/`EC` level lists concatenate by factor.
- additive Decimal180 (n21 + K_ORDER; `Z`,`C_full` multiplicative):
  - **R_phi = `1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774113331`**
    (matches brief full Decimal180 token to <1e-170; matches `RECORDS_RPHI[n30]`)
  - R2 = `0.74633557298904251316943523856821236773962419485877234394266931589585567224557010704874142100868705194096096787520384449085505432455153847215833413105581984609153265506411091946149` (>0)
  - R_J = `0.50337832100497335686849575435897692431976772713105579715851206427060358212118026790121164052017756874584860233999591792497150846471590444335655681210082006809145734675828363602237` (>0)
  - R_full = `-0.59269856197434649972474005178229465257900835623812719941882079768815351726750977927873042183774958743023175682937880381771722450296956972676364201753188500921057719727197499812015` (<0)
  - HminusL = `2.94034635370452191066314219371390987833471469544154107382444513779084173140105972347518518532551716389929531942223751717563249437237040150551201415540488798539366939080428829814113`
  - Ea = `10.53839009378031333520371793469288330526186172931266978649824333693264611711867430465350731442903298609814478263614828692679751295111606591211733958727134270765112653932306371511619`
  - target = `6.20566385115654774887530843710198114789163518918197877994737770268560669139970228173605872005875075534816128309474234607992193134709040231282708239955467250799766483506661529423362`
  - Z = `18.9223990204113230301485334994009595689050552624246687022012299416726966637589773004385594311175715897510736168113515105233056130648761563019504920104399744300299234245473654594525457136909858232129023445451013064412809844781143698039731846`
  - C_full = `0.00365022930825295486830109319741950574974022123382073946075862495665343109602615195964881518341010153698195677022898362320759028761846217324229851164427180580880338133811745609567248972580414420458079689107887808765854595468311265133084753309`
- improves Phase87 n30 record (n21 ⊕ old n9) by
  `Δ = 0.00806084273980717810662166856888623953831624660651423818352506727198617925702043340247762763009891917263765058076303912816073583169257724801029908787502232126831712363619383747443`
  = old n9 record − new n9 (verified exactly); improves old `n15²` (1.37496991210197264…) too.
- **General propagation formulas for `n30' = n21 D7721 ⊕ K9_new`:**
  rank = 7 + rank(K9_new) (=10 if rank 3); pivots = `[0,1,2,3,4,7,11] ∪ {21+p : p∈piv(K9_new)}`;
  `D30' = D21 × D9_new` Cartesian, `|D30'| = 7721·|D9_new|`; weight enumerator = convolution;
  hitting all 282,475,248 words by the direct-sum theorem;
  `R_phi, R2, R_J, R_full, HminusL, Ea, target` additive over the factor block order,
  `Z, C_full` multiplicative.
  **Strictly improves current n30 iff `R_phi9_new < 0.418965287216710978404973951786…`
  (= K_ORDER); improvement = `R_phi9_current − R_phi9_new`; equality is a tie.**
  Any lower n9 candidate must still be checked for R2/RJ positivity, R_full sign and rank3.
- **Other products at current n9 (all still worse; only n30 improves):**
  - `n9²`: `.83793057443342195681…` > n18 `.82014870366002816586…`; needs
    `R_phi9 < .41007435183001408293…`
  - `n9³`: `1.25689586165013293521…` > n27 `1.24374521450947723254…`; needs
    `R_phi9 < .41458173816982574418…`
  - `n15 ⊕ n9`: `1.10645024326769729780…` > n24 `1.0993884731217695325…`; needs
    `R_phi9 < .4119035170707832132…`
  - `n15²`: `2*R_phi15 = 1.37496991210197263878…` > current n30.
  So a new n9 lower than K_ORDER improves n30 immediately; n18/n27/n24 only at
  substantially larger drops (< .410074 / < .414582 / < .411904 respectively).

## Files
- `scripts/`: `own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` (this member's
  independent Phase67–88 lineage, no w1/w2/w5 Phase89 code imported); `baseline_data_89.py`;
  `00_probe.py`; `01_verify_baseline.py`; `02_guidance.py`; `03_order_exact.py`;
  `04_propagation.py`; `05_build_submission.py`; `run_all.sh`.
- `outputs/`: `00_probe.log`, `01_verify_baseline.{json,log}`, `critical_words.json`,
  `02_guidance.{json,log}`, `03_order_exact.{json,log}`, `04_propagation.{json,log}`,
  `00_summary.json`, `05_build_submission.log`.
- `submission.json`. Fresh seeds used here: **890031, 890033, 890035, 890036, 890051**
  (distinct from prior phases' 8700xx/8800xx blocks).

## Honest limitations
All statements are finite/exact-at-stated-scope verifications and candidate/propagation
checks. The global optimum over all rank-3 hitting n9 codes is **not** proved; order DP is
exhaustive only for coordinate orders of the fixed K_ORDER D (512-state DP and all-9!
explicit enumeration agree); the n30 result is an additive candidate verified by the
direct-sum hitting theorem plus sampling, not a materialized enumeration or a global proof;
no R_phi≤0 candidate found; no all-n proof; no unconditional Theta; corridor unchanged;
EOH out of scope.

## Reproduce
```
cd scripts
sh run_all.sh    # ~36 s: 01 0.4s, 02 2.2s, 03 0.6s, 04 33.3s, 05 build
```
Or individually with the pinned command:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_verify_baseline.py` (etc.).
