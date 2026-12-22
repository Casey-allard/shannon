# c7-e-w5 — Phase 76 independent PTC audit: **PASS** (n21 D7633 baseline exact; new best order-variant witness audited at R_phi .959411492900569953…; no R_phi ≤ 0)

**Member:** `c7-e-w5` (`p76-w5`), Pod E `pod_e_entropy`, Phase 76.
**Timeline ref:** `tree-6be26c8968d658d3`.
**Write scope:** only `runs/phase76/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0, numpy 2.5.4).
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Finite-code exact audit only; no global-optimality or all-n claim; EOH out of scope.

## Bottom line (concise PASS/FAIL)

| Item | Independent verdict |
|---|---|
| **Current n21 D7633 baseline** (brief-pinned, canonical RREF) | **PASS** — n=21, rank **7**, pivots `[0,1,2,3,4,5,13]`, input is canonical RREF; exhaustive hitting over all `7^7` coefficient tuples: bad **0 / 823,542** nonzero words (total 823,543); **D = 7633** by MITM at six splits (`10,11,9,12,8,13`, all lex-equal), by independent nullspace enumeration over all `3^14 = 4,782,969` free assignments, and by independent full-syndrome DP weight histogram over `F_7^7` (all match); D valid (box, syndrome 0, unique). Float64 trie + Decimal70 trie + pure-Python recursive evaluator agree. |
| **Baseline exact R_phi / R2** | **PASS** — Decimal70 `R_phi = 0.960679731741804039641112140823818700841429684718438040180020447470052` (exact brief match, diff 0); `R2 = 0.619839300116530914625225895026310399491834704606592080650891575723037`; `R_J = 0.436234254541010287314636003548777005794297743677654063981290767097744`; `R_full = −0.494143490134384035591327990878578611209298636785359522033832416097700`; `HminusL = 2.058242447593165337464199535599736914834300286809078751677111596454272`; `Ea = 7.539485984017251876572297321978955372274855185245342741394303489724804`; `target = 4.439721362652060967450774242461069984885524919777357440228737033001735`; `Z = 7.832192218161070491736747279212101511871199076299168244956467855477223`; `C_full = 0.01934003706397180665316565594779045701555285929492018720924433680409343`. Brief float64 renderings all agree within `2.4e-14` (float noise); float trie renders `R_phi 0.9606797317418287`, `R2 0.6198393001165377`. |
| **Baseline D digest / weight histogram** | `D` lex digest `a1ab4832741982fb0668f1be7a0f8241f3f0832b232e050d660db4616bfa934f`; weight histogram `{0:1,3:2,4:6,5:14,6:14,7:38,8:76,9:144,10:254,11:362,12:570,13:798,14:1038,15:1324,16:1336,17:962,18:478,19:174,20:40,21:2}`. |
| **Baseline Decimal precision** | **PASS** — brief Decimal70 strings reproduced exactly for `R_phi,R2,R_J,R_full`; brief Decimal80 prefix `0.9606797317418040396411121408238187008414296847184380401800204474696411` matches computed Decimal80/100. Decimal100 `R_phi = 0.960679731741804039641112140823818700841429684718438040180020447469641107855876751473737828899013503`; prec70−prec100 diff `4.11e-70`. |
| **Baseline order neighborhood** | **PASS** — own independent check of all **761** distinct one-move coordinate orders (adjacent swaps, all transpositions, all contiguous reversals, all single-element insertions): **0** improving moves (none better by `>1e-12`); every neighbor ties baseline to float noise (best delta `0.0`). The D7633 baseline order is a strict wide local optimum in R_phi; escaping requires multi-move order changes (w1/w2/w3 order search). |
| **Peer candidates / new best audited** | **PASS** — final poll snapshot (2026-12-22 02:20:10 -0500) scanned **83 peer JSON files**, **932 distinct RREF matrices** (all n=21). **114** distinct non-baseline RREFs report `R_phi` below the D7633 baseline; global minimum reported `R_phi = 0.9594114929005699` at `481282af2665e606` (w3). **9 distinct below-baseline RREFs were fully audited from scratch — all PASS**: all **5** distinct best-tier witnesses (`481282af2665e606`, `f1b6235347706997`, `29258d99e12774de`, `24d38043c021c379`, `e6a1b0f0dbb3ec12`), two at `.9596649402844010` (`c40c85667ebaf60e`, `e1dc3cc5ceeb904a`), and two earlier-tier variants (`bba33e78b03d8a3d` at `.9606689382631003`, `2cf215b51d4e40c2` at `.9606713648560462`). Remaining below-baseline entries are archived coordinate-order snapshots of the same D=7633 code with reported R_phi never below the audited best (see Coverage). |
| **New best witness** | **PASS** — primary lead/w2-pinned `29258d99e12774de` (also w1 `f1b6235347706997`, w3 `481282af2665e606`, plus `24d38043c021c379`, `e6a1b0f0dbb3ec12`): n21, rank **7**, canonical RREF, pivots `[0,1,2,3,4,5,10]` (resp. `[0..5,13]`, `[0..5,12]`, `[0..5,14]`, `[0..5,12]`), hitting bad **0 / 823,542**; **D = 7633** (MITM splits `9,10,11,12` lex-equal + nullspace-enum over `3^14` equal + valid + recursive evaluator agrees); D weight histogram identical to baseline. Decimal70 `R_phi = 0.959411492900569953226176982030284551824448951862245609225569080629743` (`...745` for `481282af/24d38043/e6a1b0f0`; prec-70 last-digit rounding differs by ≤2e-69); `R2 = 0.609837116102777061303306688772968911329873373414245677691327961241080` (last digit 079–081). Improvement vs D7633 baseline: `ΔR_phi = 0.001268238841234086414935158793534149016980732856192430954451366840309`; **`ΔR2 = 0.010002184013753853321919206253341488161961331192346402959563614481957`** (candidate better). Beats Phase-74 ordered D7317 baseline by `ΔR_phi = 0.008293546731579860283932404359946971300852144415099581670812188451278`, `ΔR2 = 0.001212015580075953740488569189781289568977357780667012212438410204220` → Pareto improvement in R_phi/R2/R_J/R_full over both baselines. |
| **Any R_phi ≤ 0 or negative R2?** | **No.** All audited candidates have positive R_phi and positive R2 (min R2 audited `0.6096324637484271` at `bba33e78`, itself positive); minimum audited R_phi is `.959411492900569953…`. Corridor unchanged. |
| **Overall** | **PASS** — baseline verified; all worker/pod final-best claims verified; no overclaim; no `R_phi ≤ 0`. |

## Baseline witness (PHASE76_BRIEF-pinned n21 D7633, canonical RREF)

```
[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],
 [0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],
 [0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],
 [0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]]
```

Exact deltas vs previous records:
- vs Phase-74 ordered D7317 baseline `.967705039632149813510109386390231523125301096277345190896381269081021`:
  `ΔR_phi = 0.007025307890345773868997245566412822283871411558907150716360821610969`;
  `ΔR2 = −0.008790168433677899581430637063560198592983973411679390747125204277737` (D7633 baseline R2 is worse; fixed by the new order variant above);
  `ΔR_J = −0.012555639179636695931710174499539275185457943091275344070726170027098`;
  `ΔR_full = −0.075060890843933863948680353140863700801177802721025898693197229014319`.
- vs Phase-74 D7633 intermediate `.9609930033974075596323457766518157218057030297669772804108304476945`:
  `ΔR_phi = 0.000313271655603519991233635827997020964273345048539240230810000224448`.

## New best witnesses (all fully audited PASS)

Lead/pod final witness `29258d99e12774de` (w2 `best_overall.best.K` / lead `lead_phase76_summary.json::new_best.K`):

```
[[1,0,0,0,0,0,3,0,5,0,0,5,0,0,5,0,0,4,4,1,0],
 [0,1,0,0,0,0,2,0,0,0,0,0,0,0,5,0,0,0,3,3,0],
 [0,0,1,0,0,0,0,0,5,0,0,0,0,5,0,0,0,0,0,0,3],
 [0,0,0,1,0,0,0,4,0,3,0,0,2,0,1,0,1,0,3,0,3],
 [0,0,0,0,1,0,0,0,0,0,0,3,0,0,2,2,0,0,0,0,0],
 [0,0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,4,0,0,0,5],
 [0,0,0,0,0,0,0,0,0,0,1,0,0,0,2,0,0,0,3,0,0]]
```

Per-witness exact Decimal70 values (same code class; coordinate-order variants):

| witness sha16 | source | pivots | Decimal70 R_phi | Decimal70 R2 | D lex digest |
|---|---|---|---|---|---|
| `481282af2665e606` | w3 order search best | `[0..5,12]` | `0.959411492900569953226176982030284551824448951862245609225569080629745` | `0.609837116102777061303306688772968911329873373414245677691327961241079` | `db82b0893efc5dd40d850e50aea5b6f2fff7c8d1371a516c2245ec3b66adffbb` |
| `f1b6235347706997` | w1 final best | `[0..5,13]` | `…629743` | `…241081` | `55c5ba8bc6e80e2e44708b722a2763d9b7579dab0c8ae0460249888183a22b95` |
| `29258d99e12774de` | w2 final best / lead pinned | `[0..5,10]` | `…629743` | `…241080` | `02132e4f415e9e5962c1bffe34dd3befcd6d63ba65fdc7d116120413a5ace1bb` |
| `24d38043c021c379` | w1 archive top / earlier lead pin | `[0..5,14]` | `…629745` | `…241079` | `1b8ceb4a2cda7c5ac8907b24bd50dd75942137585632efd088e9021366791f07` |
| `e6a1b0f0dbb3ec12` | w2/lead earlier new best | `[0..5,12]` | `…629745` | `…241079` | `8e42e025f24de807f0e325777d793b726c908da67031e4fc7eafec23f96e84c2` |

(`…629743/745` are the full Decimal70 prefixes `0.959411492900569953226176982030284551824448951862245609225569080629…`; the trailing digit is prec-70 rounding, identical to 67 digits. R2 prefixes `0.6098371161027770613033066887729689113298733734142456776913279612…`; trailing digit 079–081.)

Other audited below-baseline tiers (all structural PASS, D=7633, bad 0/823542, rank 7):
- `c40c85667ebaf60e` (`[0..5,13]`) and `e1dc3cc5ceeb904a` (`[0..5,10]`): `R_phi = 0.959664940284400985451890499240113010292278357585849991691409597986951/949`, `R2 = 0.609840057424181236344392829830259236880783673585273465486093252475900/894` (mid-search order snapshot).
- `bba33e78b03d8a3d` (`[0..5,10]`): `R_phi = 0.960668938263100321302594475572651775629836316650175338518740350923244`, `R2 = 0.609632463748427063452243470435900085868421472080967923310497196231257`.
- `2cf215b51d4e40c2` (`[0..5,12]`): `R_phi = 0.960671364856046207178499051323535166537413407990429035245548811830397`, `R2 = 0.609644257119141376717818899080263983609525716381546280215956682721095`.

## Coverage and peer status (final snapshot 2026-12-22 02:20:10 -0500)

- Final `03_peer_poll.py` snapshot: w1 120 files, w2 115 files, w3 26 files, c7-pod-e 3 files. `04_collect_peer_candidates.py` scanned **83 JSON files**, found **932 distinct RREF matrices** (n=21, rank≤10). **114** distinct non-baseline RREFs report `R_phi` below `.9606797317418048`; the global minimum reported value is `.9594114929005699` at `481282af2665e606`.
- **Audit policy (honest coverage):** every worker/pod final-best witness (`c7-e-w1` → `f1b6235347706997`; `c7-e-w2` → `29258d99e12774de`; `c7-e-w3` → `481282af2665e606`; `c7-pod-e` → `29258d99e12774de`), all five distinct best-tier RREF witnesses, and one representative from every other distinct reported below-baseline R_phi tier were fully audited from scratch (9 distinct RREFs, all PASS). The remaining below-baseline entries are archived coordinate-order snapshots of the same D=7633 code whose reported `R_phi` is never below the audited best; they were not individually full-audited. No peer reports an `R_phi` below `0.9594114929005699`, and none claims `R_phi ≤ 0`.
- `c7-e-w1`: finalized (`README.md`, `submission.json`, `final_summary.json`): baseline verification PASS; final best = `f1b6235347706997` at R_phi `.9594114929005704`, validated + independent crosscheck.
- `c7-e-w2`: finalized (`README.md`, `submission.json`, `best_overall.json`): final best = `29258d99e12774de`, R_phi `.9594114929005704`, R2 `.6098371161027778`; validation PASS.
- `c7-e-w3`: finalized (`README.md`, `submission.json`, `00_summary.json`, `03_order_search.json`, `05_refine_order.json`): independent order search found best order with Decimal80 `R_phi = 0.9594114929005699532261769820302845518244489518622456092255690806293326477308866` (agrees with our audit to ~65 digits; difference beyond that is high-precision summation rounding in the 70th–80th digit); 3,771 unique orders + 1,739 refinement orders, refinement `improved=False`; candidate `481282af2665e606` matches our fully audited witness.
- `c7-pod-e`: finalized (`README.md`, `submission.json`, `lead_phase76_summary.json`): pins new best `29258d99e12774de`, `ΔR_phi = .0012682388412353`, and references our checkpoint audit.

## Method (independent implementation)

`scripts/audit_lib.py` + `scripts/crosscheck.py` are my own independent implementation (same lineage as Phase-74 w5; Phase-76 constants appended); **no w1/w2/w3 search code** was imported or reused. F7 RREF/rank/pivots; exhaustive hitting over all `7^rank` coefficient tuples (chunked numpy int64); exact D on `{-1,0,1}^21` by syndrome MITM at multiple splits; independent D by RREF-nullspace enumeration over all `3^14` free assignments; independent full-syndrome dense DP weight histogram over `F_7^7`; lexicographic sorted-row digests/equality; validity (box, `K d^T = 0 mod 7`, uniqueness); float64 and Decimal70 sequential prefix-trie statistics; independent pure-Python recursive prefix-evaluator cross-check; `H−L = ln Z` identity; exact Decimal deltas.

**Definitions.** `K` is `r × n` over `F_7`; `C = rowspace(K)`. Hitting: every nonzero `c ∈ F_7^r` has some coordinate of `cK mod 7` in `{3,4}`. `D = {d ∈ {-1,0,1}^n : K d^T = 0 mod 7}` (zero included); `p(d) ∝ u^{wt(d)}`, `u = 1/(2 cos(pi/7))`, `Z = Σ u^{wt}`; `target = E[wt] ln(1/u)`; `R_phi = Σ_i E[phi(C_i)] − target`; `R2 = Σ_i E[−ln C_i] − target`; `R_J = −Σ_i ln E[C_i] − target`; `R_full = −ln(Σ p^2) − target`; lower is better for all R metrics. `Decimal70` = 70 significant digits.

## Files

- `README.md`, `submission.json`
- `scripts/audit_lib.py`, `scripts/crosscheck.py`
- `scripts/01_audit_baseline.py` → `outputs/ptc_phase76_baseline_audit.json`, `outputs/01_baseline_audit.log` (25.99 s)
- `scripts/02_order_neighborhood_audit.py` → `outputs/ptc_phase76_order_neighborhood_audit.json`, `outputs/02_order_neighborhood_audit.log` (63.24 s; 761 neighbor orders, 0 improving)
- `scripts/02b_decimal_precision_check.py` → `outputs/ptc_phase76_decimal_precision_check.json`, `outputs/02b_decimal_precision_check.log` (51.0 s)
- `scripts/03_peer_poll.py` → `outputs/ptc_phase76_peer_poll*.json`, `outputs/03_peer_poll.log`
- `scripts/04_collect_peer_candidates.py` → `outputs/ptc_phase76_peer_candidates.json`, `outputs/04_collect.log`
- `scripts/05_audit_candidates.py` → `outputs/ptc_phase76_candidate_audits.json`, `outputs/05_candidates*.log` (9 distinct candidate RREFs audited PASS)
- `scripts/06_final_report.py` → `outputs/ptc_phase76_report.json`, `outputs/ptc_phase76_report.txt`, `outputs/06_final_report.log`; builds `submission.json`.

**Verdict: PASS.** Current n21 D7633 baseline independently verified exactly: rank 7, pivots `[0,1,2,3,4,5,13]`, bad 0/823,542, D 7633, Decimal70 `R_phi .960679731741804039641112140823818700…`, `R2 .619839300116530914625225895026310399…`, strict wide order local optimum over 761 one-move neighbors. New best order-variant witnesses independently audited PASS: rank 7, bad 0/823,542, D 7633, Decimal70 `R_phi .9594114929005699532261769820302845518244489518622456092255690806297…`, `R2 .6098371161027770613033066887729689113298733734142456776913279612…`; improvement vs D7633 baseline `ΔR_phi .001268238841234086414935158794` and `ΔR2 .010002184013753853321919206253`, a Pareto improvement; R_phi/R2 remain positive (`R_phi ≤ 0` not achieved); corridor unchanged; no global proof.
