# c7-pod-e/p84-w5 — independent PTC audit, Phase 84 (FINAL)

**Scope (write only):** `runs/phase84/pod_e_entropy/members/c7-e-w5/`.
**Tree:** `tree-6be26c8968d658d3` · **Parent:** `c7-pod-e` · **Status:** FINAL.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Corridor (unchanged):** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Finite-code exact audit only; no global/all-n claim; EOH out of scope.

## Bottom line (PASS)

| Item | Independent verdict |
|---|---|
| **Baseline n18 D2069** | **PASS** — `K18` from `PHASE84_BRIEF.md` is canonical RREF, rank **6**, pivots `[0,1,2,3,5,9]`; exhaustive hitting over all `7^6` coefficient tuples: bad **0 / 117,648** nonzero words; **D = 2069**; every D vector in `{-1,0,1}^18`, syndrome 0 mod 7, unique. |
| **D exactness** | **PASS** — MITM splits **9, 8, 10** all give 2069 and are lex-equal; lex digest `5f9770446cfecfbc3b6276596d160d1f8e39391560dc54f1bf8f6ac40b6c5c09`; independent exact syndrome DP over `F_7^6` (117,649 states) gives identical weight histogram and size 2069. Histogram: `0:1, 3:2, 4:4, 5:12, 6:16, 7:38, 8:68, 9:100, 10:152, 11:184, 12:274, 13:412, 14:414, 15:262, 16:104, 17:24, 18:2`. |
| **Exact baseline R_phi Decimal160** | `0.820148703660028165857767889573380878146407734779547047446448609530180340647422895299525395195111306783507257124625184319209116862140378467152453435101011515359` |
| **Exact baseline R2 Decimal160** | `0.521008356504971890817095990912725393473224867392198213195894017414429004643210204065012513918095858609251243266492571467462758959194086274214294021906125643105` |
| **Exact baseline R_J / R_full Decimal160** | `R_J = 0.371550226071576258607469329578994978162013007243367213014573412349742427557360603058982232733820936723784696296545426252233511902439756471758255340882310504772`; `R_full = -0.366134547234944770865391760945192772458576210540207338554415633357237205118612690347066317497898983396672786871859709106648747884485547572130900322333644831227` |
| **Float64 trie** | `R_phi = 0.8201487036600268`, `R2 = 0.5210083565049679`, `R_J = 0.37155022607156596`, `R_full = -0.36613454723494465`; `Ea=6.35984342419451465…`, `target=3.74507397100746575…`, `Z=5.83694656835273936…`, `C_full=0.03408358381113030…`; independent pure-Python recursive evaluator agrees to `<=1.3e-15` on R_phi/R2/R_full and `<=1.1e-13` on R_J. |
| **Precision note** | Decimal160 is authoritative (stable vs prec240 through 150 printed digits). Brief Decimal70 matches through 68 significant digits then differs by `8.97e-68`; w3's Decimal80 matches through 79 digits then differs by `1.05e-79`; w2's Decimal80 differs at ~68th digit. These are naive-trie last-digit precision noise, all far below the `1e-30` tie/record threshold. The exact value continues `...180340647422895...`, not `...4230`. |
| **Candidate pool (all pods polled)** | Scanned 72 peer JSON + 6 JSONL files under `runs/phase84/**` (own dir excluded): **533 distinct n18 RREFs = 1 baseline + 532 non-baseline**. No non-n18 matrices. |
| **Audited near-band candidates** | **57** structurally audited (rank6, exhaustive hitting, MITM D splits 9/8/10 lex-equal, `D_valid`, float trie + Decimal80 trie + independent recursive check): **0 structural FAIL**. |
| **Classification** | **0 strictly better R_phi; 56 exact R_phi ties; 1 worse; 0 with R_phi<=0; 0 with R2<=0.** All 56 ties have **D=2069**, identical weight histogram, and R2 also equal to baseline within Decimal80 noise (`|ΔR2| ~1e-77`); their RREFs differ by sign/order/shear gauge (pivots include `[0,1,2,3,5,9/10/11/13/14]`). The single worse candidate `3ff49c3ecf1ca2a1` has R_phi `0.8751201915`, D=2069 (R2-tradeoff order; not an R_phi record). |
| **Clearly worse, not decimal-audited** | **478** remaining non-baseline RREFs have reported R_phi >= `0.8201601732874404` (well above baseline; no possibility of a new best); structurally not audited, clearly worse by reported value. |
| **New n18 D2069 record?** | **No.** No R_phi below exact baseline `0.820148703660028165857767889573380878…` in any audited peer output; no R_phi<=0, no R2<=0. |

## Method (independent implementation)

`scripts/audit_lib.py` + `scripts/crosscheck.py` are own implementations (no w1/w2/w3 search code): F7 RREF/rank/pivots; exhaustive hitting over all `7^6` coefficient tuples; exact `D = ker(K) ∩ {-1,0,1}^18` by MITM splits 9/8/10; lex canonical digest and validity; float64 prefix trie; Decimal70/80/160 tries; independent full-syndrome weight-histogram DP over `F_7^6`; separate pure-Python recursive prefix evaluator.

Definitions: `K` is `r×n` over `F_7`, `C = rowspace(K)`. Hitting: every nonzero `c ∈ F_7^r` has some coordinate of `cK mod 7` in `{3,4}`. `D = {d ∈ {-1,0,1}^n : K d^T = 0 mod 7}` (zero included); `p(d) ∝ u^{wt(d)}`, `u = 1/(2 cos(pi/7))`, `Z = Σ u^{wt}`; `target = E[wt] ln(1/u)`; `R_phi = Σ_i E[phi(C_i)] − target`; `R2 = Σ_i E[−ln C_i] − target`; `R_J = −Σ_i ln E[C_i] − target`; `R_full = −ln(Σ p^2) − target`; lower is better.

Scripts: `01_audit_baseline.py` (full baseline), `02_scan_candidates.py` (all-pod poll/inventory), `03_batch_audit.py` (near-band candidate audit; `--prec 80 --skip-dp` for ties, full Decimal160/DP for potential new bests), `04_normalize_audit_results.py` (validity flag independent of pivot positions), `03_peer_poll.py` (pod-E worker snapshot), `05_final_report.py` (report + submission). `audit_lib.py`, `crosscheck.py` shared own libraries. Validity requires candidate rank6, n18, exhaustive hitting bad0/117648, D splits lex-equal and D valid; pivot positions may differ from baseline for column-order/sign variants.

## Peer outputs polled and worker findings

- **w1 (`c7-pod-e/p84-w1`)** — submission `finalized_on_parent_order`; `new_best=false`, `best_is_baseline=true`; no improvements, no solution claims. Single-column sweep completed columns `[0,1,2,3,4,5,6,7,8,10,12,13,14,16]`, incomplete `[9,11,15,17]` (interrupted by finalize), 22,013 exact feasible evals, 144,910 admissible total. Seed archive `outputs/seeds/prior_valid_seeds.json` has 377 unique n18 hitting subspaces; 8 near-band reported entries were all audited here (all ties; RREFs included in the 56).
- **w2 (`c7-pod-e/p84-w2`)** — submission `BASELINE_HOLDS_NO_STRICT_IMPROVEMENT`. Exhaustive sign-quotient single-column replacement **complete**: 72,455/72,455 exact evals, 298.7 s, top reported `0.8201487036600281` (evaluator rounding; our audit of its near-tie RREFs: exact ties). Order SA **complete** (fixed seed 840102): 22,016 evals, 17 chains, `improvements=0`, best baseline `.8201487036600299`. Shears 918 feasible evals, beam 4,477 evals (`new_best:0`), ILS etc. — all best baseline/worse. `saA` stopped at 170.9 s on finalize (partial, best baseline, current candidates D 1491–2117, all worse).
- **w2 audit alert (resolved)** — `03_order_sa.py` block-swap slice assignment resized order lists when `l1!=l2` (len 19); the 04:39 state showed `archive_top` orders of length 19 and log `chain_best=-0.228737708`. That negative is a **phantom from a 19-column D, not a valid n18 permutation and not a candidate**; `improvements=0` and `best` never changed. Worker independently fixed the swap to a length-preserving rotation, added `len(q)==18` / permutation asserts, killed the old run, deleted the bad state, and restarted seed 840102. 02_exhaustive_cols was unaffected.
- **w3 (`c7-pod-e/p84-w3`)** — baseline verification 95/95 checks PASS; guidance 58/58 checks PASS; probes 29/29 checks PASS. Single-column feasibility total 144,910; single-entry feasible 312; feasible shears 936; order landscape 136 orders, 0 beating natural order (9 adjacent swaps worse, 8 ties beyond first-9 boundary); no record claimed (`no_record_claimed_by_w3=true`). w3 outputs contain no K candidates beyond baseline.
- **Cross-pod corroboration** — Pod S w5 independently PASSed baseline n18 D2069 (`audit_complete:true`); Pod S `POD_REPORT.md` reports no lower/no R_phi<=0 across w1–w4; Pod V w5 independently PASSed baseline (MITM D2069, bad0/117648) and reported no strict lower. Pod S w1's `archive_top20` RREFs (different pivots due to column-order/sign variants) are included among our 56 audited exact ties.
- **Propagation** — no strict n18 improvement, so n39 = n21 ⊕ n18 (`1.7670465138314233`) and all other additive records unchanged.

## Precision details

- Baseline Decimal70 (brief, naive trie): `...4479530270`; true Decimal160: `...4479530180340647422895…`. Difference `8.97e-68`; both agree on the first 68 significant digits.
- w3 Decimal80: `...44795301803406474230` vs true `...42895…`; 80th-digit rounding difference `1.05e-79`.
- w2 Decimal80: `...44795301803406474159`; differs from true at ~68th digit (naive precision). Our Decimal160 (checked against prec240) is the reference used for all classifications.
- All exact-tie Decimal80 deltas are at `~1e-68` (Decimal80 noise floor), far below the `1e-30` tie threshold; no audited candidate shows a genuine R_phi reduction.

## Files

- `README.md`, `submission.json`
- `scripts/`: `audit_lib.py`, `crosscheck.py`, `01_audit_baseline.py`, `02_scan_candidates.py`, `03_batch_audit.py`, `03_peer_poll.py`, `04_collect_peer_candidates.py` (legacy pod-E-only collector), `04_normalize_audit_results.py`, `05_final_report.py`
- `outputs/`:
  - `ptc_phase84_baseline_audit.json`, `01_baseline_audit.log`
  - `ptc_phase84_candidate_inventory.json`, `02_scan_candidates.log`
  - `ptc_phase84_candidate_audits.json` (57 audited), `03_batch_near.log`, `03_batch_extra.log`, `04_normalize.log`
  - `ptc_phase84_peer_poll.json` + timestamped snapshot, `03_peer_poll_final.log`
  - `ptc_phase84_report.json`, `ptc_phase84_report.txt`, `05_final_report.log`

**Verdict: PASS.** Baseline n18 D2069 independently verified (rank6, bad0/117648, D2069, exact Decimal160 R_phi/R2 above). **57** near-band peer RREFs audited: **56 exact ties, 1 worse, 0 structurally invalid, 0 strictly better, 0 R_phi<=0, 0 R2<=0**; 478 other reported candidates clearly worse. No new n18 record; no propagation; corridor unchanged.
