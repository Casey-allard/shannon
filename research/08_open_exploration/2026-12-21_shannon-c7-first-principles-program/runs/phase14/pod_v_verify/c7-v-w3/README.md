# c7-v-w3 — Phase-14 independent adversarial audit: m4 Q_H² codes/bounds for G=Q_(1,1,2,3); Pod L absent at close

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-114`.
**Write scope:** `runs/phase14/pod_v_verify/c7-v-w3/` only (phase0–13 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**

**Pod L:** `runs/phase14/pod_l_lower/` **absent at close** (only pod_e_entropy,pod_s_spectral,pod_v_verify). No Phase14 Pod L files to audit. Phase13 m4 α closures carried; **α(C7^4)=108 NEVER an upper bound; authority 108≤α(C7^4)≤112 (Lean114).**

### Q_H² for G=Q_(1,1,2,3) — baseline/lift verified, no code>225, upper299
- **G:**343v degree80 edges13720 simple symmetric; α=15 exact phase13; my `audit_qh2_codes.py` independently confirms A symmetric zero diag degree80, 15-set zero conflicts.
- **Product225:** A×A in G⊠G (117649v degree6400); I independently checked 25200 pairs, **0 conflicts**. Best verified lower; no code≥226 found.
- **Lift:** H=span(1,1,2,3), H∩D4={0} (verified; nonzero H elements in D4 none). C7^8→G² quotient H² order49; preimage independent size49m. Baseline 225→**11025** words (w5 verified zero-conflict); targets226→11074,248→12152 **not reached**; even targets finite rates below carried3.2588407547; no corridor move.
- **Search negative (non-exhaustive):** w2 ILS ~110s no improvement; baseline saturated, only2/328 outside vertices have single neighbor in A; all225 single-removal greedy refills no gain; random destroy-repair k1..8 no improved incumbent; best225 `found_gain False`. w3 46 sampled max IS private-neighbor rows form clique, max independent private subset≤1, single-row reduction gain≤0; no construction>225. No proof product optimal.
- **Upper:** θ(G²)=θ(G)²=17.307456172184565²=**299.5480391520896** ⇒ α(G²)≤299 (floor299). w4 corrected θ(G)=17.30745617218466, θ′(G)=17.307456172184615 tight; X_G⊗X_G nonnegative feasible for θ′(G²) gives θ′(G²)=θ(G²)=299.548039152 ⇒ **no Schrijver improvement**. Inertia(43705,73944,0)/Hoffman20048 useless; α(C7^8) theta ceiling floorθ^8=14677/49→299 same.
- **Row-fibre relaxation weak:**14798 maximal cliques (max16); scalar m row LP upper **321.5625**; HiGHS MILP120s kTimeLimit incumbent sum_m310 (m values0/1/2, **not realizable code**) / dual upper **320**, both>299; no bound below299/no proof product optimal.
- **Exact α(G²): 225≤α(G²)≤299 OPEN.** No α(Q_H²)≥226/248/260/290 claim found/reached. **≥300 impossible** by θ²=299.548<300⇒α≤299. No new C7^8 code beyond11025 baseline; no Theta improvement.

### Errata
1. Pod L absent;108 never upper (108≤α≤112 Lean114).
2. w4 initial theta′ draft buggy (S_size81,θ′6797.59/19.8) flagged w5; current file replaced corrected S_nonzero_size80,D4incl0=81,θ=θ′=17.3074561721846; w5 updated audit accepts theta values, residual S_size text typo flagged; ignore old draft.
3. Row-fibre MILP incumbent310 relaxation not code; dual320>299; best upper299.
4. Targets226/248/260/290 open/unreached;≥300 refuted; α∈[225,299] open; search non-exhaustive.
5. Finite lifts only below carried; no corridor movement.
6. No Theta(C7)/theta-tightness proof; exact α(Q²)=21 old Q_H finite carried.

## Deliverables
- `submission.json` — 5 candidates, 6 errata/scope notes.
- `submission.md` — full report.
- `scripts/` — `audit_qh2_codes.py`, `build_submission.py`, inherited phase12 receipts.
- `outputs/` — `audit_qh2_codes.{json,out}`, `phase14_pods_poll.log`.

**Bottom line:** Pod L absent. G=Q_(1,1,2,3) α15 exact; product225 zero conflicts; lift11025 words C7^8; no code≥226 found (ILS/single-removal/46 max-set analysis non-exhaustive); upper θ²=299.548⇒α≤299; θ′=θ tight no Schrijver improvement; row-fibre LP321.56/MILP dual320 weak; α(G²)∈[225,299] open; targets226/248/260/290 open,≥300 impossible. No Θ(C7) proof; corridor unchanged.
