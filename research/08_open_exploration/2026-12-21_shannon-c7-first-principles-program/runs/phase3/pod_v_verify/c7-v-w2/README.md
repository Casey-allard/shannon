# c7-v-w2 — Phase 3 focused audit of Pod L: Q_H, α(Q_H²), code constructions

| Field | Value |
| :--- | :--- |
| Worker | c7-v-w2 (Pod V, lead c7-pod-v); phase 3, shared task-65, timeline tree-6be26c8968d658d3 |
| Write scope | ONLY `runs/phase3/pod_v_verify/c7-v-w2/` (phase0–2 read-only; never edit other pods) |
| Target (read-only) | `runs/phase3/pod_l_lower/` (Pod L phase 3) and phase-2 Q_H receipts |
| Status | audit complete; Pod L root docs pending at last poll (14:27); all worker receipts audited directly |

Campaign root: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program`.

## 0. Bottom line

- **α(Q_H²) is NOT 27 and NOT exactly determined. Rigorous interval: `21 ≤ α(Q_H²) ≤ 23`.** The "α(Q_H²)=27?" test is answered **NO** (27 impossible, even 24 impossible). Exact α(Q_H²) remains OPEN.
- **Lower 21 (w1, verified):** C++ ILS found a 20-set in G'=Q²[Nbar(0)]; adding the origin gives a **21-set in Q²**. I independently verified 21 distinct points, 210 pairs, **0 conflicts**. The report's entries are LOCAL indices into `q2_meta['allowed']`; mapping through allowed + origin gives the valid set (global-index interpretation fails 60 conflicts). Product with α(Q)=4 gives an 84-set in Q³ (rate `84^{1/3}=4.379519`); all-n rate improves `√20=4.472136 → √21=4.5825757`. Lift `7²·21=1029` words in C7^6, rate `1029^{1/6}=3.1773805` (w1; below global record 3.25884 → no corridor change).
- **Upper 24 (w3, independently re-proved):** Q has 49 vertices, degree 26, 637 edges, `α(Q)=4` exact (my MILP). Explicit 8-clique `C0=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]` valid. For independent S⊂Q², row fibres over any clique C form an independent set in Q (≤4); translating C covers each vertex exactly 8 times → `8|S|≤49·4=196` → `|S|≤24.5` → **≤24**. My independent check: Q edges 637, clique valid, coverage min=max=8, α(Q)=4.
- **Upper 23 (row-fibre integer relaxation, lead/Pod V c7-v-w4, independently reproduced):** for S independent, row counts `m_x=|S_x|` are integers 0..4 with `Σ_{x∈C} m_x ≤ α(Q)=4` for every clique C → all maximal cliques suffice. I independently enumerated **all 1379 maximal cliques** (49 of size 8 + 1330 of size 7) by Bron–Kerbosch and solved the **49-variable ILP**: optimal `Σm=23`, dual −23, `m` feasible all clique constraints; LP relaxation 24.5. Hence `α(Q²) ≤ 23` rigorously.
- **RETRACTED false 24-set:** lead `exact_alpha_q2_milp.py` imposed only 98 row/column clique inequalities (no conflict edges); its objective 24 is a relaxation upper bound. I independently checked its reported 24-point S: **76 conflicting pairs in Q² — NOT an independent set**. Lead added `exact_alpha_q2_milp.RETRACTED.txt` and rewrote JSON; retraction correct. Final docs must not cite it as a code or exact α.
- **Exact α(Q²) NOT proved.** w1 exact ILP (1672 free vars, 444,588 conflict edges + 49 clique constraints, objective cut ≥20) did not complete (~180 s; no bound); lead structural MILP (1672 vars, conflict edges + 5159 clique rows) MIS timed out (LP bound 24.0 only); lead fibre2 LP did not finish; w5 2401-var MILP timed out; w4 BBMC/BnB tests timed out (best seeded 19 in G'); lead parity Delsarte integer M=27 timed out (no infeasibility), M=26 feasible.
- **Theta facts:** `θ(Q)=−35+98y−42y²` with `y=2cos(π/7)`; numerically equals `θ(C7)^3/7=5.216754752740535` (diff 7e-15; y cubic residual 0). `θ(Q)²=θ(C7)^6/49=27.214530150240957` (diff 8e-14); `27<θ(Q)²<28`. θ'(Q)=θ, Delsarte LP = θ on Q and all powers (phase2), no strict upper bound below θ(Q); no all-n theta-rate family.
- **Logical correction (watch for overclaim):** only **one-way** implication holds: `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)` (lift `Θ(C7)^3 ≥ 7Θ(Q)`); contrapositive `Θ(C7)<θ(C7) ⇒ Θ(Q)≤Θ(C7)^3/7<θ(Q)`. The converse/"iff" `Θ(Q)=θ(Q) ⇔ Θ(C7)=θ(C7)` is **FALSE/unproved**: Θ(C7)=θ does NOT force Θ(Q)=θ(Q); proving Θ(Q)<θ(Q) alone does NOT prove Θ(C7)<θ(C7). w3 phase-3 submission A1 says "iff" — flag.

## 1. Audit rubric (Q_H-specialised)

| Law | Statement | Test |
| :--- | :--- | :--- |
| Q0 | Q Cayley on Z7², B=(1,2,3), |S_H|=26, degree 26, 637 edges, all 8 lines GL(2,7)-equivalent | my build |
| Q1 | α(Q)=4 exact; 8-clique valid; ω(Q)=8 | MILP + clique |
| L1 | any code S⊂Q^n: distinct, pairwise non-adjacent in strong product Q^n (for two codewords at least one coordinate pair is distinct non-adjacent) | explicit pairwise check |
| L2 | fibre upper bound for S⊂Q²: for every clique C of Q, Σ_{x∈C}|S_x|≤α(Q)=4; row/column both valid | proof + clique enumeration |
| L3 | row-count ILP relaxation over ALL maximal cliques is a valid upper bound | integrality + α(Q)=4 |
| L4 | lift: I⊂Q^n → H^n-invariant code in C7^{3n} of size 7^n|I| (π:C7³↠Q) | size/rate + (structural theorem) |
| L5 | all-n: `Θ(Q)≥limsup |I_n|^{1/n}`; product families `√m2`; θ(Q) is only an upper bound, not equality; `Θ(Q)=θ(Q)` needs all-n family | no finite-level claim |
| L6 | implication one-way only (above) | lift inequality |
| L7 | G27 quality: any new spectral point must be ≤7; α(Q²) etc finite only | calibration |

## 2. Scripts / outputs (this scope)

| file | purpose |
| :--- | :--- |
| `scripts/40_qh_verify.py` | Q_H build/verify utilities; strong-product code verification |
| `scripts/41_qh_phase3_receipts.py` → `outputs/41_qh_phase3_receipts.{txt,json}` | independent receipts: Q edges637 deg26; w3 clique valid; my max-clique search=8; α(Q)=4 MILP; coverage=8; bound 24; phase2 20-set valid (210? 190 pairs, 0 conflicts); w1 21-set valid; wrong index interpretation fails |
| `scripts/42_fibre_lp_allcliques.py` → `outputs/42_fibre_lp_allcliques.{txt,json}` | all 1379 maximal cliques; 2401-var z LP=24.5; z-MILP timed out dual24 (not used) |
| `outputs/43_rowcount_ilp.{txt,json}` (run via inline; script logic in `42…` style) | **49-var row-count ILP: opt 23, dual −23, LP 24.5** |
| `outputs/44_theta_algebra.txt` | numeric check θ(Q)=−35+98y−42y²=θ7³/7; θ(Q)²=θ7⁶/49; 27<θ²<28 |
| `scripts/30–33` (carried) | Q_H calibration, reflexive, theta' checks (phase2) |
| `scripts/poll_pod_s.sh` → `outputs/pod_l_poll.log` | 15 s poll of Pod L phase3 |

All runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

## 3. Phase-3 verdict ledger

| id | object/claim | verdict |
| :--- | :--- | :--- |
| P3-FIBRE-UPPER-24 | w3 row-fibre averaging via 8-clique | **PROVED_FRAGMENT** (α(Q²)≤24; independent proof) |
| P3-ROWCOUNT-UPPER-23 | row-count ILP over all 1379 maximal cliques | **PROVED_FRAGMENT** (α(Q²)≤23; independent ILP reproduction) |
| P3-21SET-LOWER | w1 21-set in Q² | **VALID_FRAGMENT** (independently verified; 1029-word lift; rate √21) |
| P3-ALPHA-Q2-OPEN | "α(Q²)=27?" / exact α(Q²) | **CONDITIONAL/OPEN** — 27 false, interval [21,23]; exact not proved |
| P3-RETRACTED-24SET | lead exact_alpha_q2_milp "total24" S | **OVERCLAIM corrected/RETRACTED** — S has 76 conflicts; relaxation only; do not cite |
| P3-THETA-VALUES | θ(Q)=θ7³/7=5.21675475274, θ(Q)²=27.21453015024, θ'=θ, Delsarte LP=θ | **VALID_FRAGMENT** |
| P3-EQUALITY-IMPLICATION | Θ(Q)=θ(Q) ⇒ Θ(C7)=θ; "iff" is wrong | **VALID_FRAGMENT (one-way only)**; flag "iff" |
| P3-GPRIME-STRUCTURE | G' 1672 verts 444588 edges, 45 orbits order72, ω=64, spectrum/inertia 557, θ(G') open | **VALID_FRAGMENT/PRIOR_ART** (no new bound) |
| P3-ALLN-FAMILIES | w5 linear/product/hom families; no theta-rate family; lift rates | **VALID_FRAGMENT** |
| P3-DELSARTE-INTEGER | parity Delsarte integer M=27 timeout, M=26 feasible | **OPEN/no bound** (my recompute min Fourier +0.0858≥0; verify sign bug) |
| P3-FINAL-ROOT-DOCS-AUDIT | Pod L phase-3 root docs | pending / filled at final |

## 4. Poll log

`outputs/pod_l_poll.log`. Pod L phase-3 first files 14:17:5x (w1 export graph, w5 ILS); main results 14:18–14:27.
