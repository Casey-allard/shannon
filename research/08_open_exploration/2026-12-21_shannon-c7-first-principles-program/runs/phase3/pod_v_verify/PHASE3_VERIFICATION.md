# PHASE3_VERIFICATION — Pod V focused Q_H audit (Phase 3)

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 3 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-65` (`solve-p3-v`)
**Date:** 2026-12-21. All Phase-3 Pod V writes under `runs/phase3/pod_v_verify/`; earlier phases and other pods read-only; no git/installs/protected paths/pycache in Pod V scope; all Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof appear? NO.**

- Pod L Phase-3 final report and workers audited. **No proof of `Theta(Q_H)=theta(Q_H)` (equality branch), no strict multiplicative upper bound below `theta(Q_H)`, no all-n lower family approaching `theta(Q_H)`, no corridor movement.** Certified corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
- **New rigorous finite result (consensus of w1, w2, w3, w4, w5, lead):** `21 <= alpha(Q_H^2) <= 23`; exact `alpha(Q_H^2)` OPEN in `{21,22,23}` (NOT 27, NOT exact 24). `alpha(Q_H)=4`, `omega(Q_H)=8`, `theta(Q_H)=theta(C7)^3/7=-35+98y-42y^2=5.216754752740535` exact in Q(y) for all eight Q_H; `theta(Q_H^2)=theta(Q_H)^2=27.214530150240957`; `theta'=Delsarte LP=theta` on Q and Q^2 (no gap); complement theta 9.3928126436; no strict upper bound below theta(Q_H).
- **Best all-n lower rate:** `Theta(Q_H) >= sqrt(21)=4.582575694956` via verified 21-set in Q² (improves sqrt20); lift 1029 words in C7⁶ zero conflicts, rate `1029^{1/6}=3.1773805236628263` below corridor lower 3.2588407547; Q³ 84-set rate `84^{1/3}=4.379519`; threshold to beat C7 checkpoint via coset lift `B³/7≈4.9438` not reached.
- **Ledger:** **52 entries** (5 lead-curated + worker-audited candidates: w2 10, w3 9, w4 19, w5 9; w1 exact reproductions recorded in curated `P3-W1-REPRO`). Classes: `VALID_FRAGMENT=27`, `PROVED_FRAGMENT=6`, `REFUTED=5`, `CONDITIONAL=3`, `OVERCLAIM=2`, `OPEN=5`, `PRIOR_ART=3`, `OTHER=1`. **solution_claims=0.** All five workers wrote README.md/submission.json/submission.md/scripts/outputs before final rebuild.
- **Ledger class note:** lead's `exact_alpha_q2_milp` claiming exact alpha=24 is REFUTED/RETRACTED (see §2); the valid finite claims are bounds [21,23], not a value.

---

## 1. Independent verification receipts

### 1.1 Exact Q_H facts (w1, w2, w3, w5; re-verified)
- Eight `Q_H=Cayley(Z7²,S_H)`, `H=<(1,b,c)>`, `bc≡±1 mod7`; all GL(2,7)-isomorphic (one class, stabilizer6, Aut order294); 49 vertices, 637 edges, 26-regular connected, 3038 triangles, rank-11 translation association scheme, not SRG/Paley/product.
- `alpha(Q)=4` exact (MILP/B&B; 735 maximum 4-sets; independent-set counts k=0..6 = 1,49,539,1372,735,0,0; total 2696); `omega(Q)=8` exact (max clique C0 size8, e.g. `[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]`).
- `theta(Q)=theta(C7)^3/7=-35+98y-42y^2=5.216754752740535` in `Q[y]/(y³-y²-2y+1)`, `y=2cos(π/7)`; w1 exact primal/dual circulant LP certificates for all eight (11 primal/14 dual vars, all 49 Fourier eigenvalues ≥0 exact); w3 exact polynomial reduction + direct CLARABEL/LP matches to ≤1e-13; w5 diff ~7e-15.
- `theta(Q²)=theta(Q)^2=27.214530150240957` (w3 symmetry-reduced Fourier LP under Aut_lin(Q) wr S2 gives 27.214530150240986, full Delsarte 27.214530150240744; diff ≤3e-14); `theta'(Q)=theta`, `theta'(Q²)=theta(Q)^2`; complement theta 9.3928126436; `theta*theta(complement)=49`.
- Spectrum in Q(y): 11 distinct eigenvalues, trace0; λ_min=−1−3y=−6.4058132074 mult6, λ_max=26; complementary spectrum check.
- `G'=Q²[N̄(0)]`: 1672 vertices, 444,588 edges, complement 952,368 edges, degrees215..648, stabilizer K order72, 45 vertex orbits, 42,816 ordered-pair orbits, inertia (557,1115,0) bound557 weak, `omega(G')=64` exact, fractional clique cover ≥1672/64=26.125, `theta(G')` unsolved (27 PSD blocks/42,816 vars not solved), `alpha(G')∈[20,22]`.

### 1.2 alpha(Q²) rigorous interval [21,23] (all workers independently)
- **Lower 21:** Pod L w1 C++ ILS on G' found 20-set; plus origin gives 21-set in Q². Decoding caveat: `set_Gprime` entries are LOCAL indices into `q2_meta['allowed']`, not global (global interpretation fails 60 conflicts). Verified set: `[0,1430,99,69,397,811,1102,1807,2073,1040,774,1139,2172,712,1844,1745,1417,1516,2135,476,384]`: 21 distinct, 210 pairs 0 conflicts (w1, w2, w4, w5, lead).
- **Lift:** 21×49=1029 words in C7⁶, brute-neighbor check 0 conflicts over all 728 shifts (w1; w4 independently built 1029 distinct zero-conflict words), rate `1029^{1/6}=3.1773805236628263` (below corridor lower); Q³ product with alpha4 set gives 84-set zero conflicts, rate `84^{1/3}=4.379519139888`; all-n product family gives `Theta(Q_H)>=sqrt21=4.582575694956`.
- **Upper 24 (valid, w3/w1/w2/w4):** max clique C0 size8; 49 distinct translates cover every vertex exactly8 times (or 294 Aut images each multiplicity, coverage48); for independent S in Q², row fibres over clique form independent set in Q ⇒ sum_{x∈C}|S_x|≤alpha(Q)=4; summing: `8|S|≤49*4=196 ⇒ |S|≤24.5 ⇒ ≤24`. Valid but superseded.
- **Upper 23 (w5; independently reproduced w1/w2/w3):** row counts `m_x=|S_x|` are integers 0..4 satisfying `Σ_{x∈C}m_x≤4` for every clique C (all maximal cliques suffice). All maximal cliques enumerated by Bron–Kerbosch: **1379 = 49 size8 + 1330 size7** (matches w1/w2/w3). 49-variable integer LP `max Σm_x`: LP bound 24.5, **integer optimum 23** (HiGHS optimal, dual −23; m integral sum23 satisfiable; `Σm_x≥24` infeasible); restricting to size8 only gives24 (explains lead's relaxation). Rigorous `alpha(Q²)≤23`.
- **Exact value open in {21,22,23}.** Exact attempts all incomplete: w1 full-conflict ILP (1672 vars, 444,588 conflict edges +49 clique constraints) did_not_complete ~180s; w5 2401-var MILP timed out (presolve 85s, time limit 180s, incumbent total14); w4 BnB timed out best G'=19; lead structural MILP (1672 free vars, 444,588 edges +5159 clique rows =449,747 rows) only LP bound24.0, MILP unfinished; lead fibre2 LP unfinished; lead Delsarte parity M=27 timed out 60s/240s (no infeasibility), M=26 feasible necessary condition only. No exact alpha.
- **No asymptotic inference:** alpha is supermultiplicative not submultiplicative; `alpha(Q²)≤23/24` gives NO all-n upper bound `Theta(Q)≤sqrt23`; finite-level only.

### 1.3 Theta-tightness, implication and upper-bound claims
- No proof or refutation of `Theta(Q)=theta(Q)`; no multiplicative upper bound below theta(Q); no all-n code family approaching theta(Q). `theta(Q²)=theta(Q)²` exact algebraic equality; standard screens all equal theta (theta', Delsarte LP, Fourier LP), fractional Haemers only `sqrt21≤Theta(Q)≤H_f≤6.125`; theta(G') unsolved.
- **Conditional implication is ONE-WAY:** `Theta(Q)=theta(Q) ⇒ Theta(C7)=theta(C7)` via `Theta(C7) ≥ (7Theta(Q))^{1/3}` / quotient lift. Contrapositive: `Theta(C7)<theta ⇒ Theta(Q)≤Theta(C7)^3/7<theta(Q)`. **Converse `Theta(C7)=theta ⇒ Theta(Q)=theta(Q)` NOT proved** (could have C7 equality with Theta(Q)<theta(Q)); proving `Theta(Q)<theta(Q)` alone does NOT prove `Theta(C7)<theta`. Pod L PHASE3_RESULTS draft and w3 submission A1 initially said "iff"/"equivalence"; corrected before final snapshot to implication only (PHASE3_RESULTS updated 14:28).
- Quotient reduction audited (w4): π:Z7³→Z7² kernel H size7, 49 fibers size7, π(B3\{0})=S_H |S|26; B2⊂S_H so identity C7²→Q is a surjective homomorphism; lift sizes 7^n|I|; rate identities `(7Theta(Q))^{1/3}`, `Theta(Q)≤Theta(C7)^3/7` and `≤Theta(C7)^2` verified; invalid converses flagged.
- w5 prior-art: Q_H subgroup quotient concept prior (Cycle-18 `cycle18_sift.md` Thm S18.1 exhaustive k=1,2 subgroup quotients; §1.2 refutes arbitrary-I coset projection upper bounds); 49-vertex theta-tightness specialization and alpha(Q²) interval are new finite targets; no prior exact alpha found. Umbrella/Bessel/weighted clique cover prior; TRMI/EOH/Q~/F2/VBP prior map unchanged.
- No multiplicative/equality claim reaches corridor: best Q-derived lift 1029-word C7⁶ rate 3.1773805 < certified lower 3.2588407547; Q³ 84-set rate 4.3795 lifted 7³·84? per w4 earlier 27,440 words rate 3.112818; all below corridor; no corridor movement.

---

## 2. Adversarial corrections / retractions (also in `P3-CORR-REGISTER`)

1. **Pod L lead `exact_alpha_q2_milp.{json,txt}` claiming exact alpha(Q²)=24 — INVALID/RETRACTED 14:22:47.** Script built only 98 row/column fibre clique inequalities over 49 size-8 cliques, omitting all 444,588 Q² conflict-edge constraints. Returned 24-word set has **76 exact conflicts** in Q² (e.g. `(0,3,1,0)` conflicts with `(3,0,5,5),(3,5,3,3),(3,6,2,4)`); status obj23/total24 vs mip dual −22 inconsistent. It is only the fibre-relaxation upper bound 24 (same as w3 bound), supplies no 24-independent set. Lead added `exact_alpha_q2_milp.RETRACTED.txt` and rewrote JSON (`RETRACTED:true`, interval [21,23], do_not_cite); final root docs record retraction. Do not cite alpha=24 or the set as code.
2. **"iff"/equivalence wording:** only one-way implication proved; Pod L PHASE3_RESULTS draft §0 and w3 submission A1 said `Theta(Q)=theta(Q) ⇔ Theta(C7)=theta(C7)`; corrected in final Pod L PHASE3_RESULTS (14:28) to ⇒ + contrapositive + explicit converse not established; w3 submission wording flagged. Any synthesis quoting old iff must be corrected.
3. **w1 `qh_cliques_aut.txt` weight slip:** said 49 orbit cliques weight1/48; correct is 49 distinct cliques weight1/8 (coverage8, total49/8=6.125), equivalently 294 images each weight1/48 (coverage1). Bound α(Q²)≤24 unchanged; later files corrected.
4. **Delsarte parity M=26 C-vector Fourier verification sign/index bug (lead script):** reported min_fourier −25.83; w2 rebuilt L/K and true min Fourier over all dual orbit reps is +0.085805≥0 with sum325=RHS325 → valid necessary state; M=27 timed out 240s, no infeasibility; necessary condition only, weaker than 23, no bound.
5. **w2 phase2 `verify_q2_20.json` `independent_Q2:false` variable-shadow bug** while text/witness says True; witness itself valid (190 pairs 0 conflicts; lead earlier verified). Corrected status.
6. **Exact solver statuses:** all incomplete/timeouts as listed §1.2; no exact alpha, no upper below theta(Q). Long ILS no >21; maxclique BnB empty/timeout.
7. **Finite alpha invalid as Theta bound:** sqrt23/sqrt24 not valid Theta(Q) upper bounds; alpha supermultiplicative; Phase-2 alpha(Q²)≤theta² finite floor.
8. **Deliverable completeness:** Pod L phase3 root PHASE3_RESULTS/BLOCKER/LEDGER/POD_REPORT.json/md/ROSTER present; root README not present at w2 snapshot; all five workers (w1..w5) wrote README.md/submission.json/submission.md/scripts/outputs by final rebuild; w4/w2 older READMEs cite stale [21,24] superseded by root [21,23].

---

## 3. Open obligations after Phase 3 (all unresolved)

- **alpha(Q_H²) exact value in {21,22,23}:** need a 22- or 23-set (or prove no such set via exact ILP/SAT/branch-and-bound with certificate) or improve row-fibre/clique-cover/theta bound to matching.
- **Theta(Q_H)=theta(Q_H):** no equality construction/all-n family approaching 5.216754753; no multiplicative upper bound below theta(Q_H); theta(Q)=theta³/7 exact, theta'=theta, Delsarte LP=theta; theta(G') unsolved (27 PSD blocks/42,816 vars); fractional Haemers only ≥sqrt21.
- **Q_H→C7:** one-way implication only; best lift 1029 words rate 3.17738 < corridor lower; threshold B³/7≈4.9438 not reached; no strict C7 bound.
- **Q_H theta-tightness is the only live equality-branch target; no complete proof exists.**

---

## 4. Worker/harness inventory (Phase 3)

| Worker | Deliverables / receipts | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | `shannon_calib` + phase3 selftests; `submission.json/md`, README, 50 files; hashes sha256 `a5f5618e…`; ALL_PHASE3_SELFTESTS_PASSED | Exact Q_H structure/theta Q(y) all 8; 21-set/1029 lift; upper24/23; detected lead exact24 invalid; no exact alpha/no theta-tightness/no proof |
| **c7-v-w2** | 10 audited entries + 8 doc issues, README/submission.md/json, scripts40–42,45, outputs40–44, Pod L snapshot107 files | Upper23 verified; 21-set local-index decoding; exact attempts incomplete; Delsarte M26 sign bug; root docs audit honest after iff fix; no proof |
| **c7-v-w3** | 9 candidates, README/submission.json/md, audit receipts (exact theta field certificates all 8, fibre/exact-upper audits) | Independent Q(y) identity, theta/theta'/Delsarte Q & Q²; fibre bound24; maximal cliques1379 & upper23; flagged iff wording; alpha(Q²)∈[21,23] finite-only |
| **c7-v-w4** | 19 candidates, README/submission.json/md, scripts/outputs | 21-set/1029 lift zero conflicts, 84-set Q³, quotient reduction audit, upper24; flagged lead exact24 invalid; no proof |
| **c7-v-w5** | 9 candidates, README/submission.md/json, 9 scripts, 18 outputs | Found upper23 via 1379 maximal cliques row-fibre ILP; verified 21-set; Q_H prior art Cycle-18 S18.1; no exact alpha/theta-tightness/proof |

No Pod V `__pycache__`/`.pyc` remained at final check.
