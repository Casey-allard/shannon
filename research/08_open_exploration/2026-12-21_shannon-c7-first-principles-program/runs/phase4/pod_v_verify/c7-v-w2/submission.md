# c7-v-w2 — Phase 4 submission: Pod L Q_H exact-alpha / theta-tightness audit

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-71; tree-6be26c8968d658d3). **Target (read-only):** `runs/phase4/pod_l_lower/` and Pod A Q_H probes. **Machine-readable:** `submission.json` (6 entries, 8 doc issues).

## 0. Explicit answer

**No complete proof, no exact α(Q²) determination, no equality proof, and no strict upper bound below θ(Q) or θ(C7) exists in Pod L phase 4.** The rigorous advance is the finite interval **`21 ≤ α(Q_H²) ≤ 22`** (was [21,23]); exact value **OPEN in {21,22}**, `α(G′)∈[20,21]`. No 22-set found. Theta-tightness `Θ(Q)=θ(Q)` remains open; no multiplicative upper bound below θ(Q); no theta-rate family; only one-way `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)`.

## 1. Verdict ledger

| id | claim | verdict |
| :--- | :--- | :--- |
| P4-ALPHA-Q2-UPPER-22 | row-fibre ILP 23 → all optima 0/1 → unique Aut(Q) orbit147 → no hom Q[S0]→complement(Q) | **PROVED_FRAGMENT** (independently audited chain) |
| P4-ALPHA-Q2-LOWER-21-AND-OPEN | lower21; interval [21,22]; exact open {21,22}; no 22-set | **CONDITIONAL** |
| P4-THETA-QH-AND-IMPLICATION | θ values, θ′=θ, Delsarte LP=θ; no strict upper; θ(G′) unsolved; one-way implication | **OPEN** |
| P4-DELSARTE-INTEGER-AUDIT | parity Delsarte M27 timeout, M26 feasible; reported min_fourier sign bug; no bound | **OPEN** |
| P4-OTHER-QH-BOUNDS-PODA-SCREEN | Pod A Q_H box-secant/G_p/fractional-rank probes no strict all-n bound | **VALID_FRAGMENT** (screen only) |
| P4-FINAL-ROOT-DOCS-AUDIT | PHASE4_RESULTS, LEDGER, BLOCKER, POD_REPORT, ROSTER | **VALID_FRAGMENT** (honest; chain accepted) |

## 2. Upper-22 chain — what I independently checked

1. **Row-fibre ILP = 23.** Q: 49 vertices, 637 edges, degree 26, α(Q)=4 exact, ω=8. 1379 maximal cliques: 49 size-8 + 1330 size-7. For independent S in Q², row counts m_x=|S_x| satisfy Σ_{x∈C}m_x≤α(Q)=4 for every clique C (fibres over clique disjoint, union independent in Q); valid integer relaxation with max 23 (LP 24.5). My phase-3 `outputs/43_rowcount_ilp.{txt,json}`: optimal 23, dual −23.000000000000252, m feasible; w1/w3/w4/w5/lead reproduce.
2. **All size-23 optima are 0/1.** By vertex-transitivity of Aut(Q), any m_x≥2 would translate to m_0≥2; m_0≥2 max =22 (lead/w4: m_0≥3→19, m_0≥4→16). My `50_rowfibre_probe_verify.txt`: for every x no feasible sum-23 m with m_x≥2; max sum with any m_x≥2 =22 (x=19). ✓
3. **Unique orbit147.** Aut(Q)=Z7²⋊C6 order294. My independent build (6 linear matrices × 49 translations; brute force det≠0 preserving S): orbit of my witness support has 147 members; all feasible. MILP binary m, Σm=23, clique constraints, no-good Σ_{x∈S'}m_x≤22 for all 147 orbit members → **infeasible** (`51_unique_support_realize.txt`, 28.3s). Lead/w3/w4 same (w4: after 147 cuts optimum=22; w1 partial 78 supports/orbit78 incomplete and explicitly superseded). ✓
4. **No lift (CSP).** 0/1 row support S0 lifts iff graph hom `f:Q[S0]→complement(Q)` (edges of Q[S0] map to one of 22 allowed nonedge differences; nonadjacent rows unconstrained). Q[S0]: 23 vertices, 128 edges, degrees (12^8,11^10,10^5), 204 triangles, 101 K4s. Lead C++ exact AC+MRV: **INFEASIBLE nodes1128**. My independent Python bitmask AC-3+MRV (`52_hom_csp_check.txt/json`): **UNSAT for R1 and R2 (two orbit representatives), edges128, nodes1128 each** (97s,152s). w3 (with translation fix f(S0[0])=0) nodes23; w1 nodes24; w4 nodes23. ⇒ no 23-set, **α(Q²)≤22**. ✓
5. **Lower 21:** Phase-3 verified 21-set (21 distinct, 210 pairs, 0 conflicts) re-checked by w4; lift 1029 words C7^6 rate 3.1773805; α(Q³)≥84 rate 4.379519; Θ(Q)≥√21=4.5825757. No 22-set found: w1 4×150s ILS, w5 min-conflicts/FC (26 supports, non-exhaustive budgets), support MILP timeouts — honest negative, not proof. ⇒ **21≤α(Q²)≤22**, exact open {21,22}.

## 3. Theta / Delsarte / retractions / other pods

- **Theta:** θ(Q)=−35+98y−42y²=θ(C7)³/7=5.216754752740535 (verified to 7e-15); θ(Q)²=27.214530150240957 (to 8e-14); θ′=θ, Delsarte LP=θ on Q and powers; fractional Haemers only √21≤Θ(Q)≤H_f≤H≤6.125, no d/s<5.21675; θ(G′) unsolved (27 irreps bases exact; barrier stalled y≈1915); ω(G′)=64 blocks clique cover <26. No strict multiplicative upper bound below θ(Q).
- **Implication:** ONE-WAY only `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)` via `Θ(C7)≥(7Θ(Q))^{1/3}`; contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; converse not established. Final root docs state one-way (earlier "iff" corrected in phase 3).
- **Parity Delsarte integer:** M=27 timeout 60s/240s (no infeasibility); M=26 feasible (C sum325). My rebuild of L/K and evaluation of lead's C gives **min Fourier +0.085805≥0**, max676 — their `min_fourier=-25.828` is a verification sign bug, not a counterexample. Necessary condition only; no bound; weaker than 22.
- **Retractions/corrections retained:** Phase-3 lead `exact_alpha_q2_milp` was fibre-relaxation only; reported 24-set has 76 conflicts; overwritten RETRACTED, not cited. w1 `qh_rowlp` earlier stored lp_bound 23 was ILP value; true LP24.5, ILP23. w1 partial 78/orbit78 incomplete (true147). Root docs honest; no residual overclaim.
- **Pod A Q_H screen:** no strict all-n bound below θ(Q) found in outputs read. Box-secant r₊(Q)∈[3,5] (best rank5) ⇒ Φ_box∈[4,6], >θ(Q); rank≤4 strict fit not found (rank4 best margin +0.00225); finite-level only, not submultiplicative (cannot refute theta-tightness). G_p/seeded d2 values large (~36–48)>θ; fractional rank probes no rank≤5. Screen, not full audit.

## 4. Deliverables / receipts

`README.md`; `submission.json`; `submission.md`; `scripts/{40,41,42,45,50?}` — note: scripts present are `40_qh_verify.py`, `41_qh_phase3_receipts.py`, `42_fibre_lp_allcliques.py`, `45_build_submission_p4.py`, `50_rowfibre_probe_verify.txt` is output-only inline, `51_unique_support_realize.py`, `52_hom_csp_check.py`, carried `03/04/poll`; `outputs/{50_rowfibre_probe_verify.txt,51_unique_support_realize.txt,51_unique_support_realize.json,52_hom_csp_check.txt,52_hom_csp_check.json,pod_l_poll.log}`. **Caveat:** `51_unique_support_realize.json`'s `realize_sol=[]` is from an early buggy run (row sums not equality) — ignore realize fields; the exclude-orbit infeasible result and the independent CSP UNSAT `52` are the authoritative checks. All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
