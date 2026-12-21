# c7-v-w1 — Phase-3 submission (focused Q_H exact audit)

**Worker:** c7-v-w1 (Pod V, lead c7-pod-v). **Phase:** 3. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-65. **Write scope:** only
`runs/phase3/pod_v_verify/c7-v-w1/` (phase0–2/other pods read-only; no git/
installs/pycache/protected). Pinned env:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Status:** complete snapshot; `ALL_EXACT_SELFTESTS_PASSED`,
`ALL_PHASE3_SELFTESTS_PASSED`, `PHASE3_CLAIM_AUDIT_COMPLETE`,
`HASHES_AND_HYGIENE_OK`. Reproduce: `bash scripts/run_all.sh` (~40 s). Raw
receipts in `outputs/`; details in `README.md`.

## 1. Answer to the Phase-3 question

**No complete proof, no equality `Θ(Q_H)=θ(Q_H)`, and no strict asymptotic
upper bound `Θ(Q_H)<θ(Q_H)` exists in the audited phase-3 Q_H materials.**
The conditional equality theorem (`Θ(Q_H)=θ(Q_H) ⇔ Θ(C7)=θ`) remains open on
its hypothesis. **Θ(C7) corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.

New rigorous finite-level result: **`21 ≤ α(Q_H²) ≤ 23`** (both bounds
independently verified here; improved from Phase-2 [20,27]). It is finite-only
and **cannot** be promoted to a Θ(Q_H) or Θ(C7) bound. `α(Q_H³)∈[80,141]`.

## 2. Exact verification receipts

### Q_H — all eight quotients `H=<(1,b,c)>`, bc≡±1 mod7
* `|V|=49`, edges637, degree26.
* **α(Q_H)=4**, **ω(Q_H)=8** exact B&B + witnesses, all eight.
* Independent-set counts k=0..5: **[1,49,539,1372,735,0]** exact, all eight.
* Exact spectrum in Q(y): 11 distinct values; **λ_min=−1−3y=−6.405813207414515…**
  mult6; λ_max=26; trace0 exact.
* **θ(Q_H)=θ(C7)³/7=−35+98y−42y²=5.216754752740542… in Q(y)** for all eight,
  exact primal/dual circulant SDP LP certificates over Q(y) (all49 Fourier
  eigenvalues nonnegative exactly; primal=dual). Weighted theta of 49-coset
  weight-7 blocks `7θ(Q_H)=θ(C7)³` exactly.
* Theta-tightness OPEN; standard upper screens (θ, θ′, Delsarte, fractional
  clique cover 49/8=6.125, Haemers) show no gap below θ(Q_H).

### α(Q_H²) lower ≥21 (and earlier20)
* Pod L w1 21-set `q2_21set.json` / `q2_ils_cpp.json`: independently verified
  from raw coordinates: **size21, zero conflicts** in Q_H². Indices:
  `[0,1430,99,69,397,811,1102,1807,2073,1040,774,1139,2172,712,1844,1745,1417,1516,2135,476,384]`.
* Explicit lift to C7^6: **1029 words** (=21×49), brute-force zero-conflict
  check over all 728 nonzero `{−1,0,1}^6` shifts: **0 conflicts**.
  Rates `√21=4.58257569495584`; lift rate `1029^(1/6)=3.1773805236628263`.
* Phase-2/3 20-set also independently verified: zero conflicts; explicit lift
  980 words C7^6 zero conflicts; rate√20=4.472135955, lift rate3.151647805.

### α(Q_H²) upper ≤23
1. **≤24 (Pod L w3, independently verified):** for independent S⊂Q_H², row
   fibres over a clique C are jointly independent in Q_H ⇒
   `Σ_{x∈C}|S_x|≤α(Q_H)=4`. A maximum clique C (size8, verified) has 49
   distinct translates covering each vertex exactly8 times ⇒
   `8|S|≤49·4=196 ⇒ |S|≤24.5 ⇒ |S|≤24`. (Equivalent to 294 Aut images weight
   1/48; total weight49/8.)
2. **≤23 (c7-v-w5; lead reproduced; independently reproduced here):**
   own Bron–Kerbosch on Q_H gives **1379 maximal cliques =49 size8 +1330
   size7**, all valid. Row sizes `m_x=|S_x|` are integers in0..4 and satisfy
   `Σ_{x∈C}m_x≤4` for **every** maximal clique C. Integer LP
   `max Σm_x` over m∈{0..4}^49: LP relaxation optimum **24.5** (all cliques;
   size-8-only gives24), integer optimum **23** (m 0/1 sum23, all constraints
   satisfied), and `Σm_x≥24` is **INFEASIBLE** (HiGHS status2). Hence
   `|S|=Σm_x≤23`. **21≤α(Q_H²)≤23**; exact value OPEN.

### α(Q_H³)
Independently verified product of the 21-set with an α(Q_H)=4 witness gives
**84 triples, zero conflicts in Q_H³**; rate `84^{1/3}=4.379519139887889`;
lift expected 28812 words in C7^9 (rate `3.1297392488370765`; quotient+ker
lemma, no brute 28k× shifts). `α(Q_H³)∈[84,141]` (upper floor θ(Q_H)^3).
Phase-2 lower80 superseded.
`α(G')=α(Q_H²)−1∈[20,22]` for 1672-vertex G'=Q_H²[N̄(0)]; `ω(G')=64`.

## 3. Invalid/overclaimed artifacts found, reported, corrected

* **Pod L lead `exact_alpha_q2_milp.{json,txt}` (INVALID; RETRACTED):** claimed
  MILP optimal total24 and a 24-word set. Audit: script has only **98
  row/column fibre clique constraints (nnz26752), no Q_H² conflict-edge
  constraints**; it is the fibre relaxation. Returned set has **76 exact
  conflicts in Q_H²** (e.g. `(0,3,1,0)` vs `(3,0,5,5)`, `(3,5,3,3)`,
  `(3,6,2,4)`); obj23/total24 vs dual−22 inconsistent. Reported immediately
  to lead/pod; lead retracted at 14:22:47 (`exact_alpha_q2_milp.RETRACTED.txt`,
  JSON `RETRACTED:true`, `do_not_cite`). **Do not cite as α(Q²)=24/code.**
  Recorded in `outputs/phase3_claim_audit.json`.
* **w1 `qh_cliques_aut.txt` weight slip (corrected in later proof):** 49
  distinct cliques have coverage8; correct weight is **1/8** per clique
  (total49/8=6.125), equivalent to counting 294 Aut images with multiplicity
  weight **1/48**. Early text said weight1/48 with orbit49/coverage8.17; w1's
  later `q2_upper24_proof.txt` uses the correct 49-clique/1/8 version. Bound≤24
  unaffected; superseded by≤23.
* **w1 `qh_cliques.py`** had a no-op clique assertion (`if False else True`);
  independently all 49 listed cliques are valid with coverage8.
* **No exact α(Q²) from MILPs/B&B (final statuses):** w1 full-conflict ILP
  (`solve_q2_ilp.py`, 444588 edge constraints+49 row/col cliques+valid cut
  sum_free≥20) **did_not_complete** (~3min; no dual bound); w1 long ILS
  stopped without improvement (best21); w1 maxclique B&B timed out/empty;
  lead `structural_milp_q2.py` (full conflict edges+1379 cliques, 449747 rows,
  nnz1658296) **LP optimum 24.0**, MILP did not finish; lead `fibre2_lp_q2`
  LP did not finish; w4 B&B timed_out (best G'=19); w5 MILP on Q² timed out
  no incumbent/bound; Delsarte-integer Q2b M=27 time-limit (240s), M=26
  feasible (necessary only). Lead `bonus_lp_status.txt` records structural/
  fibre2 as scratch not used for certified bounds. **Rigorous interval
  remains [21,23]; exact α(Q²) open in {21,22,23}.**

## 4. Verdict

Phase-3 produced a genuine finite improvement: **21≤α(Q_H²)≤23**, with the
upper23 from an exact maximal-clique row-fibre integer LP independently
reproduced here and lower21 from a zero-conflict 21-set with explicit
zero-conflict 1029-word lift into C7^6. It does **not** resolve
`Θ(Q_H)=θ(Q_H)`, does **not** give a strict asymptotic upper bound, and does
not raise the certified Θ(C7) lower bound (√21=4.5826<θ(Q)=5.2168; lifted
rate3.1774<3.25884 checkpoint). The only claimed exact α(Q²)=24 artifact was
invalid and retracted. Hash manifest: `outputs/hashes.json`; mirrored in
`submission.json`.
