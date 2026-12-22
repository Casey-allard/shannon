# c7-e-w5 — Phase 72 independent PTC audit: **PASS** (n21 D6207 & n24 D22759 verified; no new best in available w1/w2 states)

**Member:** `c7-e-w5` (`p72-w5`), Pod E `pod_e_entropy`, Phase 72.
**Timeline ref:** `tree-6be26c8968d658d3`.
**Write scope:** only `runs/phase72/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0, numpy 2.5.4).
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Finite-code exact audit only; no global/all-n claim; EOH out of scope.

## Bottom line (concise PASS/FAIL)

| Item | Independent verdict |
|---|---|
| **n21 = n18(D2069) ⊕ line(1,2,3)** | **PASS** — rank **7**, pivots `[0,1,2,3,5,9,18]`, rows equal own RREF; exhaustive hitting over all `7^7` coefficients: bad **0 / 823,542** nonzero words; D **6207** by MITM splits **9, 10, 11, 12** (all lex-equal); D exactly equals Cartesian `D18 × Dline` (2069×3); every D vector in `{-1,0,1}^21`, syndrome 0, unique; independent full-syndrome DP over `F_7^7` (823,543 states) gives identical weight histogram and size 6207. |
| **n21 exact R_phi / R2** | **PASS** — Decimal70 `R_phi = .972639366613678489891888070566104040046654228573860533380319220145284`; `R2 = .602259567593624873056207582478115411071384964887474165478092817839151`; `R_J = .452801437160229240846580921144384995760173104738643165296772212775064`; `R_full = −.284883336146291788626280169379802754860416113044931386272216832932647`; `Ea = 7.124091387305715147630922920511632249519334016390432454900598123834722`; `target = 4.195111018013183370664707268883296365721328509806431638959510352824930`; `Z = 7.832192218161070491736747279212101511871199076299168244956467855477274`; `C_full = .02003593872238952272655440609267481064234854480382935613934273561475037`; `H−L = 2.058242447593165337464199535599736914834300286809078751677111596453965`. |
| **n24 = n18(D2069) ⊕ K6min** | **PASS** — rank **8**, pivots `[0,1,2,3,5,9,18,19]`, rows equal own RREF; exhaustive hitting over all `7^8` coefficients: bad **0 / 5,764,800** nonzero words; D **22,759** by MITM splits **10, 11, 12, 13** (all lex-equal); D exactly equals Cartesian `D18 × DK6min` (2069×11); every D vector valid/unique; independent full-syndrome DP over `F_7^8` (5,764,801 states) gives identical weight histogram and size 22,759. |
| **n24 exact R_phi / R2** | **PASS** — Decimal70 `R_phi = 1.116996108001386189917092215440440510720954257263294736839726795025941`; `R2 = .692963146454534953992042759910214126804420939015882541122186682819878`; `R_J = .517441245521640401207222608616413869179175172938725870595268896249546`; `R_full = −.317963436156398116525530176110721667281780109611305434229560551326566`; `Ea = 8.130234981800392962332145696782028998844391649559822415054904669476732`; `target = 4.787591356837742190506420941124331591773515611406215307036299420190044`; `Z = 10.50947344195660018305304136868768907535843460067737604376126445834566`; `C_full = .01145157595248657615037154499143929385431844443729577865280608006805613`; `H−L = 2.352277082963617528530513754971127902667771756353232859059556110235010`. |
| **Cross-checks** | **PASS** — Decimal70 additivity product = factor sum/product for `R_phi,R2,R_J,R_full,H−L,Ea,target,Z,C_full` (all residuals `< 1e-55`); level-wise float additivity `<= 1e-12`; independent pure-Python recursive prefix evaluator agrees with numpy trie for all R metrics/levels (`<= 1e-11`); brief-pinned float renders agree within `<= 1e-10`. |
| **w2 final output** (`c7-e-w2`) | **PASS** — `03_search_summary.json`: all 8 roles complete exit 0, budget 360 s each, `best_R_phi = 1.1169961080013726`, `best_D = 22759`, final `best.K` equals pinned n24 baseline rows exactly. No new best. |
| **w1 available states** (`c7-e-w1`) | **PASS (snapshot)** — baseline verification 30/30; available search state bests equal pinned n21 baseline; across 144 distinct peer RREF matrices collected at snapshot, no w1 matrix reported `R_phi` below baseline (w1 min reported `.972639366613679`, baseline-equiv RREF). w1 search was still emitting state files at snapshot (00:59:45); later outputs not audited here. |
| **Near-tie n24 archive state** (`39c659d7be24afbf`, w2 archive_top) | **PASS structurally; NOT a new best** — rank 8, pivots `[0,1,2,3,5,9,18,19]`, hitting bad **0 / 5,764,800**, D **22759** (splits 10/11/12/13 all lex-equal), valid; Decimal70 `R_phi = 1.116996108001386189917092215440440510720954257263294736839726795025972`, differing from baseline by `−3.1e-68` (numerically identical tie; reported float `1.116996108001369` is ~8e-14 float64 rendering noise). Not a new best. |
| **Any R_phi strict improvement or <= 0?** | **No** in audited baselines / available w1/w2 outputs. All R_phi remain positive and far above n9 best `.429682791149`. |
| **w3 corroboration** (`c7-e-w3/outputs/00_summary.json`) | **PASS** — 291/291 checks ok; its Decimal80 baseline R_phi/R2 strings match our Decimal70 values digit-for-digit in the common prefix; w3 claims no new record. |

## Method (independent implementation)

`scripts/audit_lib.py` + `scripts/crosscheck.py` are our own implementation (no w1/w2/w3 search code): F7 RREF/rank/pivots; exhaustive hitting over all `7^rank` coefficient tuples (chunked numpy); exact D on `{-1,0,1}^n` by syndrome meet-in-the-middle at several splits; exact Cartesian product of factor D sets; lexicographic row canonicalisation/digest and set equality; validity (box entries, `K d^T = 0 mod 7`, uniqueness); float64 and 70-digit Decimal sequential prefix-trie statistics; independent full-syndrome dense DP weight histogram over `F_7^r` (in-place descending-weight update, exact counts stored in float64 because `3^24 < 2^53`); separate pure-Python recursive prefix-evaluator cross-check; `H−L = ln Z` identity.

**Definitions.** `K` is `r × n` over `F_7`; `C = rowspace(K)`. Hitting: every nonzero `c ∈ F_7^r` has some coordinate of `cK mod 7` in `{3,4}`. `D = {d ∈ {-1,0,1}^n : K d^T = 0 mod 7}` (zero included); `p(d) ∝ u^{wt(d)}`, `u = 1/(2 cos(pi/7))`, `Z = Σ u^{wt}`; `target = E[wt] ln(1/u)`; `R_phi = Σ_i E[phi(C_i)] − target`; `R2 = Σ_i E[−ln C_i] − target`; `R_J = −Σ_i ln E[C_i] − target`; `R_full = −ln(Σ p^2) − target`; `H−L = ln Z`. Lower is better for all R metrics.

## Peer / candidate audit details (snapshot 2026-12-22 00:59:45 -0500)

- `scripts/03_peer_poll.py` snapshots w1/w2/w3/pod_e outputs at several times (`ptc_phase72_peer_poll_*.json`).
- `scripts/04_collect_peer_candidates.py` scanned **18 peer JSON files**, found **144 distinct RREF matrices** with `n ∈ {21,24}`, `rank ≤ 10` (499 matrix provenance records from w2 states, 40 from w1, 4 from w3); baseline-equivalent RREFs: n21 `9124195af95725e4`, n24 `b59d1fcea4bd578a`.
- Selection rule in `scripts/05_audit_candidates.py`: audit clear reported improvements (`R_phi < baseline − 1e-9`), final/best-named matrices, forced shas, or matrices with no reported R_phi; skip archived non-improving matrices. One near-tie w2 state `39c659d7be24afbf` (lowest reported float among non-baseline n24 matrices) was force-audited and is an exact tie (above). All other non-baseline archived states have reported `R_phi` above baseline by `>= 1e-9` (most much larger; e.g. w1 incumbent-equivalent `.984332...`, `.988771...`, n24 next `.117665...`).
- w2 `03_search_summary.json`: every role `complete=true`, `exitcode=0`; per-role `best_R_phi` all `1.1169961080013726`, `best_D=22759`; `best.K` equals pinned baseline. w2 also wrote `best_known.json` / `baseline_best_known.json` identical to baseline.
- w1 at snapshot: `01_baseline_verification.json` all_pass true 30/30; state files (`colsa1`, `order`, etc.) best R_phi `.972639366613679` equals baseline float; `improved_over_baseline=false`, `improved_over_brief=false`; state archives include incumbent `.984332...` etc. w1 was still running search at snapshot; no w1 final README/submission available at audit time.
- w3 `00_summary.json`: `all_checks_ok=true`, 291 checks; no new record claimed.
- No peer reported `R_phi <= 0`.

## Files

- `README.md`, `submission.json`
- `scripts/audit_lib.py`, `scripts/crosscheck.py`
- `scripts/01_audit_baseline.py` → `outputs/ptc_phase72_baseline_audit.json`, `outputs/01_baseline_audit.log` (47.8 s total: n21 6.1 s, n24 38.8 s including 21.2 s full-syndrome DP)
- `scripts/03_peer_poll.py` → `outputs/ptc_phase72_peer_poll*.json`, `outputs/03_peer_poll.log`
- `scripts/04_collect_peer_candidates.py` → `outputs/ptc_phase72_peer_candidates.json`, `outputs/04_collect.log`
- `scripts/05_audit_candidates.py` → `outputs/ptc_phase72_candidate_audits.json`, `outputs/05_candidates.log`
- `scripts/06_final_report.py` → `outputs/ptc_phase72_report.json`, `outputs/ptc_phase72_report.txt`, `outputs/06_final_report.log`; builds `submission.json`.

**Verdict: PASS.** Both baselines independently verified exactly: n21 rank 7, bad 0/823542, D 6207, Decimal70 `R_phi .972639366613678489891888070566104040...`; n24 rank 8, bad 0/5764800, D 22759, Decimal70 `R_phi 1.116996108001386189917092215440440510720...`. No new R_phi best found in available w1/w2 outputs; representative near-tie n24 archive state is an exact numerical tie (not better); no R_phi ≤ 0. Corridor unchanged.
