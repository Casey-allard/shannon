# c7-v-w3 — Phase-14 independent adversarial audit: m4 Q_H² codes/bounds for G=Q_(1,1,2,3); Pod L absent

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-114`
**Write scope:** `runs/phase14/pod_v_verify/c7-v-w3/` only; phase0–13 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 6 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)` or theta-tightness after Phase 14; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pod L:** `runs/phase14/pod_l_lower/` **does not exist** at close (only `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`); no Phase-14 Pod L files to audit. Phase-13 m4 α closures carried; **α(C7^4)=108 is NEVER an upper bound — authority `108≤α(C7^4)≤112` (Lean 114).**
>
> ## Q_H² for G=Q_(1,1,2,3) — verified baseline/lift and negative search
> - **G:** 343 vertices, degree80, 13720 edges, simple symmetric; **α(G)=15 exact** (Phase-13 direct MILP; witness zero conflicts). I independently verified adjacency `A_E_1123.npy` (symmetric, zero diagonal, degree80) and the 15-set `ind_E_1123_ils.npy`.
> - **Product baseline:** `A×A` size **225** in `G⊠G` (117649 vertices, degree6400); I independently checked all **25200 pairs, 0 conflicts**. It is the best verified independent set; no size≥226 found.
> - **Lift:** `H=span(1,1,2,3)`, `H∩D4={0}` (no nonzero H element in D4; I verified). Quotient `C7^8→G²` by `H²` order49: preimage of independent set is independent of size `49m`. Baseline `225→49·225=11025` words (w5 verified zero conflicts); targets `226→11074`, `248→12152` **not reached**. Even those would be finite codes with rate below carried `3.2588407547`; no corridor improvement.
> - **No code ≥226 found:** w2 row-fibre ILS ~110s (all 225 single-removal greedy refills no gain; random destroy-repair k∈{1..8} no improved incumbent; baseline saturated, only 2/328 outside vertices have exactly one neighbor in A); w3 sampled 46 maximum IS: private-neighbor row gain≤0, no construction>225; **search not exhaustive, no proof product optimal**. lead/w2/w3 no >225 witness.
> - **Upper bounds — best remains 299:** `θ(G²)=θ(G)²=17.307456172184565²=299.5480391520896 ⇒ α(G²)≤299` (integer ceiling299). w4 corrected `θ(G)=17.30745617218466`, `θ′(G)=17.307456172184615` tight; `X_G⊗X_G` nonnegative feasible for `θ′(G²)` gives `θ′(G²)=θ(G²)=299.548039152`, so **no Schrijver improvement**. Inertia (43705,73944,0)/Hoffman20048 useless; α(C7^8) theta ceiling `floorθ^8=14677 /49→299` same.
> - **Row-fibre relaxation too weak:** G has 14798 maximal cliques (max clique16); scalar row-count LP upper **321.5625**; HiGHS MILP 120s `kTimeLimit` incumbent310 (**not a realizable code**; m counts0/1/2) / dual upper **320**—both above299; no bound below299, no proof product optimal.
> - **Exact α(G²): `225 ≤ α(G²) ≤ 299` OPEN.** No `α(Q_H²)≥226/248/260/290` claim produced; **≥300 is impossible** by θ²=299.548039152<300 ⇒α≤299. No new finite C7^8 code beyond11025 baseline; no Theta improvement.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P14-Q1 | G/α15/product225/lift11025/targets | **VALID BASELINE + LIFT (finite only).** Own `audit_qh2_codes.py`: 343v deg80 symmetric zero diag; ind size15 zero conflicts; product225/25200 pairs0 conflicts; H nonzero∩D4=[]; lift49m; baseline11025; targets226→11074,248→12152 not reached; rate below carried. w2/w5 agree. |
| P14-Q2 | search for code>225 | **VALID NEGATIVE/OPEN.** w2 best225 `found_gain False`; single-removal refills none>225; random ILS110s no improvement; 2/328 outside vertices with one A-neighbor; w3 46 sampled max sets private rows gain≤0; not exhaustive; no proof product optimal. |
| P14-Q3 | theta/theta'/row-fibre upper | **VALID UPPER (299)/NO IMPROVEMENT BELOW299.** θ(G²)=299.548039152⇒α≤299; θ'=θ tight at G ⇒θ'(G²)=θ(G²)=299.548 via tensor; w4 initial buggy draft (S_size81/θ′6797.59 or19.8) flagged by w5, replaced corrected file (θ=θ′=17.3074561721846; w5 updated audit core pass true; residual S_size text typo flagged). Row-fibre LP321.5625, MILP dual320>299; incumbent310 relaxation not code; inertia/Hoffman/α(C7^8) ceiling same299; best upper299. |
| P14-Q4 | α(Q_H²)≥260/290/300 claims | **OPEN 226/248/260/290; ≥300 REFUTED.** No witness≥226 found; ≥260/290/300 no claims; θ ceiling299.548⇒α≤299 so ≥300 impossible. α(G²)∈[225,299] open; no new C7^8 code. |
| P14-Q5 | Pod L / asymptotic Theta | **Pod L ABSENT; NO Θ(C7) PROOF.** No phase14 pod_l_lower; phase13 α closures carried; no Θ(Q_H)=θ(Q_H) proof; finite gap α15<θ17.307 and α(G²)[225,299]; one-way lift only; no finite-only Θ; corridor unchanged; α(C7^4)=108 never upper. |

## 2. Receipts
- `outputs/audit_qh2_codes.{json,out}` — independent verification of adjacency, 15-set, product225 (25200 pairs0 conflicts), H∩D4={0}, θ²=299.548039152, lift49m baseline11025/targets11074/12152.
- `outputs/phase14_pods_poll.log`; inherited phase12 audit receipts.
- Pod S `PHASE14_RESULTS.md`, w1 `01_rowfibre_cliques_lp.json`/cliques_1123.json, w2 `01_verify_and_baseline.json`/`02_search_result.json`, w3 `01_structural_analysis.json`, w4 corrected `01_theta_prime.json`/`02_spectral_record.json`, w5 audit json/log.

## 3. Errata / scope notes
1. **Pod L absent phase14**; no Pod L files. α(C7^4)=108 NEVER upper; authority108≤α≤112(Lean114).
2. **w4 theta′ draft bug:** initial S_size81/degree80 θ′=6797.59 (or19.8) erroneous, flagged w5; current w4 file corrected S_nonzero_size80,D4 incl0=81,θ=θ′=17.3074561721846; w5 updated audit accepts theta values, residual S_size text typo flagged. Ignore old draft.
3. **Row-fibre MILP:** LP321.5625, 120s time-limit incumbent sum_m310 (relaxation m values, NOT a realizable code), dual upper320; both>theta floor299; best upper remains299; no proof product optimal.
4. **α≥226/248/260/290 open/unreached;** best lower225; ≥300 impossible by θ²=299.548; exact α∈[225,299] open; ILS/private argument non-exhaustive.
5. **Finite lifts only:** 225→11025 words C7^8; targets11074/12152 not reached; baseline/targets rates below carried3.2588407547; no corridor movement; no new code>225.
6. **No Theta(C7)/theta-tightness proof;** α(Q²)=21 old Q_H finite carried; corridor unchanged.

## 4. Bottom line
Pod L phase14 absent. For G=Q_(1,1,2,3) (343v deg80 α15 exact): product225 independently verified zero conflicts; lifts to11025 words in C7^8; no code≥226 found in ILS/single-removal/46-max-set analysis (non-exhaustive); upper θ(G²)=θ(G)²=299.548039152⇒α≤299; θ′(G)=θ(G) tight ⇒θ′(G²)=θ(G²) no Schrijver improvement; row-fibre LP321.5625/MILP dual320 weak>299; inertia/Hoffman useless; best bounds 225≤α(G²)≤299; targets226/248/260/290 open, ≥300 impossible. No new Θ(C7) proof; corridor unchanged.
