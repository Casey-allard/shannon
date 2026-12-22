# c7-e-w5 — Phase 70 independent PTC audit: PASS

**Member:** `c7-e-w5` (`p70-w5`), Pod E `pod_e_entropy`, Phase 70.
**Timeline ref:** `tree-6be26c8968d658d3`.
**Write scope:** only `runs/phase70/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0, numpy 2.5.4).
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. All evaluations are exact for the specified finite codes; no global-optimality or all-n proof, no unconditional Theta claim; EOH out of scope.

## Bottom line (concise PASS/FAIL)

| Item | Independent verdict |
|---|---|
| **n18 D2069 factor** (rows pinned in PHASE70_BRIEF) | **PASS** — rank 6, pivots `[0,1,2,3,5,9]`, rows equal own RREF; exhaustive hitting bad **0 / 117,648**; D **2069** by MITM splits 9+9, 8+10, 10+8 (all three sets lex-equal, every vector in `{-1,0,1}^18`, syndrome 0, unique); Decimal70 R_phi `0.820148703660028165857767889573380878146407734779547047446448609530270`; rows equal Phase 69 w2 `best_known.json` `K`; all brief claims agree. |
| **line factor `L=(1,2,3)`** | **PASS** — rank 1, pivots `[0]`, RREF; bad **0 / 6**; D **3** (direct 3^3 enumeration = MITM); Decimal70 R_phi `0.1524906629536503240341201809927231619002464937943134859338706106149056`; all brief claims agree. |
| **K6min factor** (brief rows `[[1,0,3,4,6,2],[0,1,0,3,2,0]]`) | **PASS** — rank 2, pivots `[0,1]`, RREF; bad **0 / 48**; D **11** (direct 3^6 enumeration = MITM); Decimal70 R_phi `0.296847404341358024059324325867059632574546522483747689393278185496598`; all brief claims agree. |
| **n21 = n18(D2069) ⊕ line** | **PASS** — full 7×21 block diag is RREF, rank **7**, pivots `[0,1,2,3,5,9,18]`; exhaustive hitting bad **0 / 823,542**; D **6207** by MITM splits 10+11 and 11+10, equals exact Cartesian `D18 × Dline` (2069×3); all claims agree; **NEW n21 R_phi record**. |
| **n24 = n18(D2069) ⊕ K6min** | **PASS** — full 8×24 block diag is RREF, rank **8**, pivots `[0,1,2,3,5,9,18,19]`; exhaustive hitting bad **0 / 5,764,800**; D **22759** by MITM splits 12+12, 11+13, 13+11, equals exact Cartesian `D18 × DK6` (2069×11); all claims agree; **NEW n24 R_phi record**. |
| **Additivity** | **PASS** — direct product Decimal70 trie vs factor sums: max abs residual `7.2e-67` (n21), `4.2e-66` (n24); products for Z/C_full likewise. Float level-wise structure also agrees (block-1 levels 0..17 and block-2 levels after the junction equal factor levels; the junction level 18 mixes the last block-1 coordinate with the first block-2 coordinate). |
| **New-record claims vs incumbents** | **PASS** — incumbents reconstructed read-only from Phase 68 w1 factor matrices (n15_D563 ⊕ K6min; n15_D563 ⊕ n9C1) and re-evaluated with the same Decimal70 trie. n21 improvement **0.01169299377866585…**, n24 improvement **0.000171639198730168…**, both strict and matching the brief to `<= 5e-12` / `<= 1e-14`. |
| **w1 reported records** (`members/c7-e-w1/outputs/01_phase70_w1_products.json`) | **PASS** — w1's reported K21/K24 rows equal the pinned block diags and independently reproduce rank/pivots/D/hitting; all w1 float claims agree with our float trie within **9.3e-15** (n21) / **8.9e-14** (n24); w1 improvement claims agree. |
| **Any R_phi <= 0 or negative R2?** | **No.** All R values positive; R_phi still far above n9 best `.429682791149131`. |

## 1. Method (independent implementation)

`scripts/audit_lib.py` is our own implementation (no code shared with w1/w2/w3): F7 RREF/rank/pivots; exhaustive hitting over all `7^rank` coefficient tuples (chunked numpy); exact D enumeration on `{-1,0,1}^n` by syndrome meet-in-the-middle with two/three different splits; direct `3^n` enumeration for n<=6; lexicographic row canonicalisation/digest and set equality; validity (box entries, `K d^T = 0 mod 7`, uniqueness); sequential prefix-trie statistics in float64 and 70-digit Decimal (`u = 1/(2cos(pi/7))`, `phi(C)` two-valued extremer); `H-L = ln Z` identity. Script 01 audits all factors/products from the pinned brief constants; script 02 audits w1's reported matrices from its output JSON; script 03 polls peers; script 04/05 build the report/submission.

Definitions: `D = {d in {-1,0,1}^n : K d^T = 0 mod 7}` (zero included); `p(d) ∝ u^{wt(d)}`, `Z = Σ u^{wt}`; `target = E[wt] ln(1/u)`; `R_phi = Σ_i E[phi(C_i)] − target`; `R2 = Σ_i E[−ln C_i] − target`; `R_J = −Σ_i ln E[C_i] − target`; `R_full = −ln(Σ p^2) − target`; `H−L = ln Z`. Lower is better for all R metrics.

## 2. Exact results — factors (Decimal70)

| factor | n | rank, pivots | D (splits) | hitting | R_phi | R2 | R_J | R_full | H−L | Z | Ea | target | C_full |
|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| n18 D2069 | 18 | 6, `[0,1,2,3,5,9]` | 2069 (9/8/10) | 0/117648 | `.820148703660028165857767889573380878146407734779547047446448609530270` | `.521008356504971890817095990912725393473224867392198213195894017414507` | `.371550226071576258607469329578994978162013007243367213014573412349838` | `−.366134547234944770865391760945192772458576210540207338554415633357279` | `1.764207812222713146397885316228345927000828817264924644294667082674651` | `5.836946568352739…` | `6.359843424194514…` | `3.745073971007465…` | `.0340835838111303…` |
| line (1,2,3) | 3 | 1, `[0]` | 3 | 0/6 | `.1524906629536503240341201809927231619002464937943134859338706106149056` | `.0812512110886529822391115915653900175981600974952759522821988004245059` | `.0812512110886529822391115915653900175981600974952759522821988004245061` | `.0812512110886529822391115915653900175981600974952759522821988004245059` | `.2940346353704521…` | `1.341830377654359…` | — | — | — |
| K6min | 6 | 2, `[0,1]` | 11 | 0/48 | `.296847404341358024059324325867059632574546522483747689393278185496598` | `.171954789949563063174946768997488733331196071623684327926292665406105` | `.145891019450064142599753279037418891017162165695358657580695483895557` | `.048171111078546654339861584834471105176796100928901904324855082031103` | `.5880692707409045…` | `1.800508762396039…` | — | — | — |

Full 70-digit strings are in `outputs/ptc_phase70_audit.json` (`stats_decimal70`).

## 3. Exact results — products (Decimal70) and additivity

| product | n | rank, pivots | D (splits; cartesian) | hitting | R_phi (Decimal70) | R2 | R_J | R_full | H−L | Z | Ea | target | C_full |
|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| n21 = n18⊕line | 21 | 7, `[0,1,2,3,5,9,18]` | 6207 (10/11; cart 6207 eq) | 0/823542 | `.972639366613678489891888070566104040046654228573860533380319220145284` | `.602259567593624873056207582478115411071384964887474165478092817839151` | `.452801437160229240846580921144384995760173104738643165296772212775064` | `−.284883336146291788626280169379802754860416113044931386272216832932647` | `2.058242447593165337464199535599736914834300286809078751677111596453965` | `7.832192218161070491736747279212101511871199076299168244956467855477274` | `7.124091387305715147630922920511632249519334016390432454900598123834722` | `4.195111018013183370664707268883296365721328509806431638959510352824930` | `.02003593872238952272655440609267481064234854480382935613934273561475037` |
| n24 = n18⊕K6min | 24 | 8, `[0,1,2,3,5,9,18,19]` | 22759 (12/11/13; cart 22759 eq) | 0/5764800 | `1.116996108001386189917092215440440510720954257263294736839726795025941` | `.692963146454534953992042759910214126804420939015882541122186682819878` | `.517441245521640401207222608616413869179175172938725870595268896249546` | `−.317963436156398116525530176110721667281780109611305434229560551326566` | `2.352277082963617528530513754971127902667771756353232859059556110235010` | `10.50947344195660018305304136868768907535843460067737604376126445834566` | `8.130234981800392962332145696782028998844391649559822415054904669476732` | `4.787591356837742190506420941124331591773515611406215307036299420190044` | `.01145157595248657615037154499143929385431844443729577865280608006805613` |

- **Additivity residuals (direct product Decimal70 − factor sum):** n21 max abs `1.084e-70` (R_phi), max over all keys `7.20e-67`; n24 max abs over all keys `4.15e-66`. `Z` and `C_full` multiply: residuals `≤ 2.7e-70` / `≤ 1.9e-69`. All PASS.
- **Level-wise float check** (product trie levels vs factor levels): levels `0..17` equal factor-1 levels; levels `19..n−1` equal factor-2 levels `1..`; level 18 is the expected junction mixing coordinate 17 of block 1 with coordinate 0 of block 2. Max abs diff `≤ 1e-12`, PASS.
- **Float claims:** every brief-predicted product value agrees with our float trie within `1.1e-13` (n21) / `1.2e-13` (n24); the small differences are float64 `phi`/sum rounding (our Decimal70 values are the exact reference).

## 4. Record comparison — honest tradeoffs

Incumbents were reconstructed read-only from `runs/phase68/pod_s_spectral/w1_products/outputs/02_final_n15D563_products.json` (`n15finalD563`, `K6min`, `n9C1`) and evaluated with the same evaluator. Old n21 = `n15_D563 ⊕ K6min` (rank 7, D 6193); old n24 = `n15_D563 ⊕ n9C1` (rank 8, D 23083). Both reproduce the brief-quoted incumbents within float rounding.

| metric | n21 old (Decimal70) | n21 new (Decimal70) | new better? | n24 old (Decimal70) | n24 new (Decimal70) | new better? |
|---|---:|---:|---|---:|---:|---|
| R_phi | `0.984332360392344343450698307015933093270340621015567433106165178523137` | `0.972639366613678489891888070566104040046654228573860533380319220145284` | **YES** (−.011692993778666) | `1.117167747200116358854205559511981714507488111619878852524822612548064` | `1.116996108001386189917092215440440510720954257263294736839726795025941` | **YES** (−.000171639198730) |
| R2 | `.5969902380129774…` | `.6022595675936249…` | no (+.0052693) | `.6864869357148955…` | `.6929631464545350…` | no (+.0064762) |
| R_J | `.4538548610248566…` | `.4528014371602292…` | **YES** (−.0010534) | `.5105934147124607…` | `.5174412455216404…` | no (+.0068478) |
| R_full | `−.2268038639792047…` | `−.2848833361462918…` | **YES** (−.0580795) | `−.3221194175783095…` | `−.3179634361563981…` | no (+.0041560) |
| H−L (= ln Z) | `2.0582424475931653…` | same | = | `2.3522770829636175…` | same | = |
| Ea | `6.999032923941959…` | `7.124091387305715…` | larger | `8.129929224589788…` | `8.130234981800393…` | slightly larger |
| target | `4.121468765404251…` | `4.195111018013183…` | larger | `4.787411307849975…` | `4.787591356837742…` | slightly larger |
| C_full | `.02035019262726539…` | `.02003593872238952…` | smaller | `.01150133814127167…` | `.01145157595248658…` | smaller |

**New records confirmed:**
- **n21:** NEW R_phi record, improvement `0.011692993778665853558810236449829053223686392441706899725845958377853` over incumbent; brief implied `0.0116929937787`, agrees. Also improves R_J and R_full vs incumbent, but R2 regresses (+0.0052693). Note also beats the older absolute reference n12_D153 ⊕ n9C1 (Decimal70 additive `0.988771071438745245…`).
- **n24:** NEW R_phi record, improvement `0.000171639198730168937113344071541203786533854356584115685095817522123`; brief implied `0.0001716391988`, agrees. **Honest tradeoff:** only R_phi (and C_full) improve; R2, R_J and R_full are all slightly worse than the incumbent n24 (bare R_phi record). Beats older absolute reference n12_D153² (Decimal70 additive `1.118176560579230411…`).
- Old-record reproduction caveat: brief's incumbent R_phi values are float renders with ~1e-14–6e-14 float64 rounding noise (our recomputed Decimal70 old n21 = `.984332360392344343…`, old n24 = `1.117167747200116358…`); the improvements are ~10^9–10^10 times larger than this noise.

## 5. Audit of w1's reported records — PASS

Source `members/c7-e-w1/outputs/01_phase70_w1_products.json` (sha256 `…` in `outputs/ptc_phase70_w1_audit.json`). w1's `factor_definitions` equal the brief-pinned matrices; its reported `K_rows` for `n21_new` and `n24_new` equal the pinned block diagonals. Independently re-derived:

| w1 product | rank/pivots | D (splits) | hitting | w1 R_phi (float) | our float R_phi | our Decimal70 R_phi | max abs diff vs w1 claims |
|---|---|---|---:|---|---:|---:|---:|
| n21_new | 7, `[0,1,2,3,5,9,18]` | 6207 (10/11) | 0/823542 | `0.9726393666136968` | `0.9726393666136941` | `0.97263936661367848989…` | `9.33e-15` |
| n24_new | 8, `[0,1,2,3,5,9,18,19]` | 22759 (12/11) | 0/5764800 | `1.1169961080014525` | `1.1169961080014712` | `1.11699610800138618992…` | `8.88e-14` |

w1's improvement claims (`0.011692993778657623`, `0.00017163919872409394`) agree with our Decimal70 improvements to `8.2e-15` and `6.1e-15`. **PASS.**

## 6. Peer poll (brief, snapshot at audit time)

`scripts/03_peer_poll.py` → `outputs/ptc_phase70_peer_poll.json`, `outputs/ptc_phase70_peer_poll_002938.json`.
- **w1:** status PASS; both records reported; independently audited PASS above.
- **w2:** at snapshot its `01_verification.json` was still being written (`all_factors_ok=true`, `products` contained n21 only; `all_ok` absent); its log showed n21 Decimal70 R_phi `.97263936661367848989…` (identical to ours) with additivity true, and n24 rank 8, pivots `[0,1,2,3,5,9,18,19]`, hitting bad 0/5764800, before the JSON snapshot closed. Not treated as complete evidence in our audit; our audit stands alone.
- **w3:** `all_checks_ok=true`; Decimal80 n18/n21/n24 R_phi strings match our Decimal70 values digit-for-digit in their common prefix; confirms new record flags.
- **pod_e root:** no `PHASE70_RESULTS.*` yet at snapshot.

## 7. Files

- `scripts/audit_lib.py` — own independent F7 / hitting / D-MITM / trie / Decimal70 library + Phase 70 inputs.
- `scripts/01_ptc_phase70_audit.py` → `outputs/ptc_phase70_audit.json`, `outputs/01_audit.log` (51.7 s).
- `scripts/02_audit_w1_outputs.py` → `outputs/ptc_phase70_w1_audit.json`, `outputs/02_w1_audit.log` (25.8 s).
- `scripts/03_peer_poll.py` → `outputs/ptc_phase70_peer_poll*.json`, `outputs/03_peer_poll.log`.
- `scripts/04_final_report.py` → `outputs/ptc_phase70_report.json`, `outputs/ptc_phase70_report.txt`, `outputs/04_final_report.log`.
- `scripts/05_build_submission.py` → `submission.json`, `outputs/05_submission.log`.
- `README.md`, `submission.json`.
