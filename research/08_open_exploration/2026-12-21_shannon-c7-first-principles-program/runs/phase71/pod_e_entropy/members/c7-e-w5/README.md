# c7-e-w5 — Phase 71 independent PTC audit: **PASS** (baseline verified; no new best)

**Member:** `c7-e-w5` (`p71-w5`), Pod E `pod_e_entropy`, Phase 71.
**Timeline ref:** `tree-6be26c8968d658d3`.
**Write scope:** only `runs/phase71/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0, numpy 2.5.4).
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Finite-code exact audit only; no global/all-n claim; EOH out of scope.

## Bottom line

| Item | Independent verdict |
|---|---|
| **n18 D2069 baseline** (PHASE71_BRIEF pinned rows) | **PASS** — rank **6**, pivots `[0,1,2,3,5,9]`, rows equal own RREF; exhaustive hitting bad **0 / 117,648**; D **2069** by MITM splits 8/9/10 (all lex-equal) and by an independent exact syndrome-DP over `F_7^6` (same weight histogram); every D vector in `{-1,0,1}^18`, syndrome 0, unique; K equals Phase 69 w2 `best_known.json` RREF. |
| **Baseline R_phi / R2** | **PASS** — Decimal70 `R_phi = .820148703660028165857767889573380878146407734779547047446448609530270`; `R2 = .521008356504971890817095990912725393473224867392198213195894017414507`; `R_J = .371550226071576258607469329578994978162013007243367213014573412349838`; `R_full = −.366134547234944770865391760945192772458576210540207338554415633357279`; `H−L = 1.764207812222713146397885316228345927…`; `Ea = 6.359843424194514652…`; `target = 3.745073971007465758…`; `Z = 5.836946568352739364…`; `C_full = .0340835838111303058…`; all float/decimal70 brief claims agree. |
| **w1 final output** (`c7-e-w1`) | **PASS** — final best is the pinned baseline subspace (RREF equal); reported `R_phi .8201487036600299`, `D 2069`, `R2 .5210083565049737`, `below_baseline=false`, `R_phi_le_0=false`; polish `improved=false`; metrics match our audit within float noise ≤1e-13. |
| **w2 final output** (`c7-e-w2`) | **PASS** — final best is the pinned baseline subspace (RREF equal); reported best equals baseline; `improved_vs_baseline=false`, `improvement_abs=0`, `R_phi_le_zero=false`; totals: 31,620 proposals, 9,811 valid evals, 38,282 order evals, 122 chains; metrics match our audit within float noise ≤1e-13. |
| **New candidate / new best from w1/w2?** | **None.** No R_phi below `.8201487036600299`; no R_phi ≤ 0. Both workers' final bests are baseline. |
| **w1 secondary-R2 candidate** (`secondary_r2_candidate.json`) | **PASS structurally** — rank 6, pivots `[0,1,2,3,5,7]`, bad **0 / 117,648**, D **2069** (MITM splits 8/9/10/11 equal; DP histogram matches); `R_phi = .831372864725247680353088606897522768635750916284939217394168533191042` (worse than baseline by +.01122416), `R2 = .482657330657215391398085946959670967436980095096104876580538167681371` (better than baseline by −.03835103), `R_J .342945820921734…`, `R_full −.3661345472349447…`. Reported metrics agree within float tolerance. **Not an R_phi record and not a Pareto improvement** (R2 all-metric tradeoff candidate only). |
| **w3 guidance neighbour** (`02_guidance.json`) | **PASS structurally; NOT an improvement** — rank 6, bad 0/117648, D 2069; Decimal70 `R_phi` and `R2` strings are bit-identical to baseline (`R_J`/`R_full` agree to <1e-65); its slightly lower float render `.820148703660025` is summation-ordering noise from a column/order-equivalent representative. |

## Method (independent implementation)

`scripts/audit_lib.py` is our own implementation (no w1/w2/w3 search code): F7 RREF/rank/pivots; exhaustive hitting over all `7^6` coefficient tuples (chunked numpy); exact D on `{-1,0,1}^18` by syndrome meet-in-the-middle at several splits; lexicographic row canonicalisation/digest and set equality; validity (box entries, `K d^T = 0 mod 7`, uniqueness); float64 and 70-digit Decimal sequential prefix-trie statistics; `phi(C)` two-valued extremer; `H−L = ln Z` identity.

Additional independent cross-checks added this phase:
- `scripts/01_audit_baseline.py::weight_hist_dp` — exact DP over the syndrome group `F_7^6` (117,649 states, includes zero) gives the exact weight histogram of D completely independently of MITM. Baseline histogram matches MITM exactly: `{0:1, 3:2, 4:4, 5:12, 6:16, 7:38, 8:68, 9:100, 10:152, 11:184, 12:274, 13:412, 14:414, 15:262, 16:104, 17:24, 18:2}` (sum 2069).
- `scripts/crosscheck.py` — separate pure-Python recursive prefix-partition evaluator (no numpy trie/bincount code shared). Agrees with audit_lib float trie: max |ΔR_phi| 1.3e-15, |ΔR2| 5.8e-15, |ΔR_J| 1.0e-13, |ΔR_full| 1.3e-15, sum-level EH vs H 2.7e-15; PASS.

Definitions: `D = {d in {-1,0,1}^n : K d^T = 0 mod 7}` (zero included); `p(d) ∝ u^{wt(d)}`, `Z = Σ u^{wt}`; `target = E[wt] ln(1/u)`; `R_phi = Σ_i E[phi(C_i)] − target`; `R2 = Σ_i E[−ln C_i] − target`; `R_J = −Σ_i ln E[C_i] − target`; `R_full = −ln(Σ p^2) − target`; `H−L = ln Z`. Lower is better for all R metrics.

## Files

- `README.md`, `submission.json`
- `scripts/audit_lib.py`, `scripts/crosscheck.py`
- `scripts/01_audit_baseline.py` → `outputs/ptc_phase71_baseline_audit.json`, `outputs/01_baseline_audit.log`
- `scripts/02_audit_candidate.py` → `outputs/ptc_phase71_candidate_w1_secondary_R2.json`, `outputs/ptc_phase71_candidate_w3_guidance_neighbor.json`, `outputs/ptc_phase71_candidate_w2_best_known.json` (+ `.log`s)
- `scripts/03_peer_poll.py` → `outputs/ptc_phase71_peer_poll*.json`, `outputs/03_peer_poll*.log`
- `scripts/04_collect_peer_candidates.py` → `outputs/ptc_phase71_peer_candidates.json`, `outputs/04_collect_*.log`
- `scripts/05_final_report.py` → `outputs/ptc_phase71_report.json`, `outputs/ptc_phase71_report.txt`, `outputs/07_final_report.log`; builds `submission.json`.

**Verdict: PASS.** Baseline n18 D2069 independently verified (rank 6, bad 0/117648, D 2069, exact R_phi/R2 above). Polled w1/w2 final outputs: both best = baseline, no new R_phi best. Only candidate improvement found is w1's secondary-R2 code (R2 improves, R_phi worsens; structurally exact). No R_phi ≤ 0. Corridor unchanged.
