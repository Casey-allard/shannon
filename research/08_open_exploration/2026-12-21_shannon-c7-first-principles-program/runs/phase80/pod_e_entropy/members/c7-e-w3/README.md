# Phase 80 / Pod E / `c7-e-w3` (p80-w3) — D7721 baseline re-verification, gauge theory, fresh-seed order/gauge probes

**Write scope:** only `runs/phase80/pod_e_entropy/members/c7-e-w3/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed; **55/55 checks pass** (48 baseline + 7 gauge/probe). **No new best found**; baseline verified exact; corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
**Library:** self-contained `scripts/own_lib.py`/`hit_lib.py`/`mitm_lib.py` + `baseline_data.py` carried from phase78 w3 (own from-scratch code; no w1/w2/w5 evaluator imported).

> **Headline.** n21 **D7721** from `PHASE80_BRIEF.md` is independently verified: canonical RREF rank **7**, pivots **[0,1,2,3,4,7,11]**, nullspace dim 14, hitting **bad 0 / 823,542**, **D = 7,721**, and high-precision Decimal metrics strictly positive for `R_phi`, `R2`, `R_J`; `R_full` negative. All 48 baseline checks pass. No `R_phi <= 0`; no new best. Truth about gauges: the only exact gauges of the fixed-order trie objective are row `GL(7,7)` (kernel unchanged) and coordinate sign flips; a column permutation preserves `R_phi` **only when the evaluation order is transported with it**. A column permutation at the fixed identity order (the phase77/78 `--gauge` step) is simply re-evaluating the same D at a different coordinate order — not an invariance of the fixed-order record, and not a new D/kernel. General structural rescaling/mixing changes D, hitting and `R_phi` and is not a symmetry.

## 1. Exact baseline verification (`scripts/01_verify_baseline.py` -> `outputs/01_verify_baseline.json`)

- Brief rows parsed from `PHASE80_BRIEF.md` == hard-coded D7721 copy; shape 7x21; entries in F7; canonical RREF; rank 7; pivots `[0,1,2,3,4,7,11]`; nullspace basis dim 14 in kernel, rank 14.
- Hitting by two independent enumerations (own brute + `hit_lib` staged): **bad 0 / 823,542** nonzero codewords; hit min 1/max 14; exact hit sum 4,941,258; per-coordinate hits all 235,298; projective-line formula matches; **974 single-hit words**, values 3/4 counts `{3: 487, 4: 487}`, per-coordinate `[22,6,24,4,116,4,4,46,48,180,44,2,202,92,6,94,2,2,48,6,22]`.
- `D = K^perp ∩ {0,±1}^21`: **7,721** by own MITM; kernel-exact; zero present; no duplicates; negation closed; weight histogram `{0:1,3:2,4:6,5:12,6:20,7:44,8:64,9:140,10:258,11:372,12:546,13:698,14:958,15:1374,16:1472,17:1058,18:510,19:156,20:28,21:2}`; second MITM splits (10,11),(11,10),(9,12) equal; exact syndrome-DP histogram equal.
- Trie node counts `[3,9,27,81,243,729,1053,1521,4563,7137,7527,7721,7721,...,7721]`; first injective level index 11 (after 12 coordinates), tail 12..20 exact zero-split.

**Exact Decimal metrics — authoritative converged values at precision 150 (repr Decimal150; precision 200 agrees to max abs diff `4.23e-146`):**

| quantity | value |
|---|---|
| `R_phi` | `0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405732584` |
| `R2` | `0.60357900719669150260595503033876018136815408748761716838957095242259764640638063583740462624281988478345040506939417704912089065240104671092617293326` |
| `R_J` | `0.41616886729187927862097268009683569862674670111470598352501236070505997408920441035813186014184151261598093333206877276212122975397319440918489388685` |
| `R_full` | `-0.46817531913866795098323858594837838187506616645179020555535424410437798071585663485897670981307025614370137099390539394835703890894408779245168679764` |

Float64 own trie: `R_phi 0.9468978101681422`, `R2 0.6035790071966955`, `R_J 0.41616886729181246`, `R_full -0.4681753191386564`, `Ea 7.495250506851095`, `target 4.413672744300885`, `Z 7.832192218161072`, `C_full 0.01934159298139176` (within the brief float range; float ordering differs only in summation noise).

**Precision-noise adjudication (important for record claims).** Decimal80 is accurate only to ~76 digits, Decimal100 to ~94–98 digits (seen by convergence to Decimal150/200: prec100 vs 150 max diff `3.93e-96`). The Decimal100 tokens in the brief are Decimal100 evaluations whose last ~2–5 digits are rounding noise: against the converged Decimal150 value the brief/w5 tokens agree to **96** (`R_phi`, residual `7.08e-98`), **97** (`R2`, `1.48e-98`), **94** (`R_J`, `3.60e-96`), **96** (`R_full`, `1.67e-97`) leading digits; all residuals `< 1e-94` and consistent with Decimal100 rounding, not differences in value. The brief's 70-digit `R_phi` prefix matches our Decimal80 prefix all 70 digits. **Use Decimal150+ (or compare with tolerance) before calling a difference a record; do not call float-level `.9468978101681191` vs `.9468978101681209` a new best.**

## 2. Gauge theory and guidance (`scripts/02_gauge_theory.py` -> `outputs/02_gauge_theory.json`)

**True gauges (verified on fresh seeds):**
- **Row `GL(7,7)`**: `K -> M K`, `M` invertible. Kernel/D identical, hitting unchanged, `R_phi/R2/R_J/R_full` identical. 3 fresh matrices (seed 830302): RREF returns `K`, MITM D set-equal baseline, `abs_delta_R_phi = 0.0`.
- **Coordinate sign flips**: `D -> D diag(s)`, `s_i in {±1}`; only digit labels swap; trie masses/C unchanged. Decimal80 check (seed 830306) on a fresh signed permutation: diffs `0e-79`, `1e-79`, `0e-79`, `0e-79` for R_phi/R2/R_J/R_full.
- **Coordinate permutation + transported order**: `K -> K[:,pi]`, `D -> D[:,pi]`, evaluate at order `pi`; identical trie (float nodes equal, metric diffs `<1e-12`; 3 fresh trials seed 830301; Decimal80 diff `<1e-65`).
- If the coordinate order is optimized jointly with D, the optimum over orders is permutation invariant (same code, relabeled coordinates).

**Not a symmetry of the fixed-order record:**
- **Column permutation at fixed identity order** (`K0 = K[:,pi]`, the phase77/78 `--gauge` step): `D' = D[:,pi]`, and evaluating `D'` at identity order is exactly evaluating the *same* `D` at order `pi` (verified set-level for one fresh permutation). It is a coordinate/order relabeling, not an `R_phi`-preserving gauge and not a new kernel/D type. Fresh 60-order probes (seeds 830303 full / 830304 prefix-only): full-random `R_phi` min **1.140722433649**, median **1.456048231443**, mean 1.427831; prefix-first-12 random min **1.045738635099**, median **1.336298796233**; **0/60** below baseline in both. So an un-transported column permutation is a large *uphill* move for fixed-order `R_phi`; treating it as a symmetry of `R_phi` is wrong (it is only a relabeling of the same code).
- **General structural changes** `K -> K E` with `E in GL(21,7)` not a signed permutation (column shears/replacements/linear mixing): kernel becomes `E^{-1} ker K`; D, weight histogram, hitting feasibility and `R_phi` all change. Fresh 10 random column shears (seed 830305; `K[:,j] += a K[:,k]`): **5 feasible / 5 infeasible**; predictor matched direct brute on both spot checks (trial 0 feasible, bad 0; trial 1 infeasible, bad 116). Feasible shears changed D and worsened `R_phi`: `(j,k,a,D,R_phi)` = `(7,15,3,6509,1.082384)`, `(3,9,1,7617,.988198)`, `(10,9,4,8125,1.087573)`, `(17,11,1,7503,1.054034)`, `(11,13,5,8037,.970465)` — all worse than baseline; none equals the baseline D set. (Phase77/78 w3 exhaustive shear sweep: 1251/2520 feasible, 0 improving — consistent.)

**Guidance for fresh-seed workers (w1/w2):**
1. Seed provenance: Phase78 used 781xxx/782xxx; Phase80 w1 uses 801001–801012, w2 uses 802001–802012; **this worker used fresh 830301–830306** (none reused from Phase78). Record seed blocks per worker.
2. A `--gauge`/`--fullgauge` restart with a random column permutation either (a) transports the evaluation order -> identical `R_phi`, pure relabeling, gives no new objective information; or (b) keeps identity order -> it is an order/relabeling move on the same D (equivalent to a random order of D), not a new structural point. Do not count it as new D or report it as a symmetry; its feasible `R_phi` values are mostly far above baseline.
3. Sign flips and row `GL(7,7)` are genuine exact symmetries; they also cannot generate new objective values.
4. For new D structure use column replacements/shears/multi-entry edits with exact feasibility screening and exact MITM D; adjudicate any candidate within float noise in Decimal150+.
5. `R_phi` is the record criterion; `R2/R_J` are order-sensitive secondary diagnostics. Fresh independent order probe confirms the earlier record: **820 one-move orders** (210 transpositions, 420 insertions -> 400 unique, 210 reversals) around identity order: **0 improving**, with `R_phi`-tied moves (transpositions 57, insertions 117, reversals 57) and R2-improving moves (68, 118, 36) — R2 moves are tradeoffs, not `R_phi` improvements. The `R2`-better tie order (pivots `[0,1,2,3,4,7,9]`, `R2 .6032225582098106`) remains a secondary tie only.

## 3. Honest limits / no overclaim

- Baseline verification is exact for the pinned n21 D7721 witness. The order probes are float-level heuristics over explicitly listed finite sets (60+60 fresh random orders, 820 one-move orders, 10 shears); they do not prove global optimality over `S_21`, over all generators, or anything about all `n`.
- No new best below D7721, no new generator/D, no `R_phi <= 0`, no negative `R2`/`R_J`; `R_phi` remains `0.946897810168119... > 0`, far above n9 `.429682791149`. `R_full` remains negative. Corridor unchanged; EOH out of scope.
- **Decimal caveat:** we report converged Decimal150 strings (confirmed by Decimal200 to `<1e-140`); brief/w5 Decimal100 tokens agree only to 94–97 leading digits (their last few digits are precision/rounding noise at ~`1e-96..1e-98`). No claim is made that the full 99-digit tokens are exact.

## 4. Files and reproduction

- `scripts/`: `own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py`, `baseline_data.py`, `01_verify_baseline.py`, `02_gauge_theory.py`, `03_finalize.py`, `run_all.sh`.
- `outputs/`: `00_summary.json`, `01_verify_baseline.json` (+`.log`), `02_gauge_theory.json` (+`.log`), `03_finalize.log`.
- `README.md`, `submission.json`.
- Reproduce: `cd runs/phase80/pod_e_entropy/members/c7-e-w3 && bash scripts/run_all.sh` (~2.2 min on the shared machine).
