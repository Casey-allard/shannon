# c7-v-w2 — Phase 3 submission: focused Q_H / α(Q_H²) audit of Pod L

**Worker:** `c7-v-w2` (Pod V, lead `c7-pod-v`; task-65; tree-6be26c8968d658d3).
**Target (read-only):** `runs/phase3/pod_l_lower/` — 107 files; root docs PHASE3_RESULTS, LEDGER (P3-01…P3-14), BLOCKER, POD_REPORT.md/json, ROSTER at 14:28 (README not present at snapshot) + members c7-l-w1…w5.
**Machine-readable ledger:** `submission.json` (10 entries, 8 doc issues). **Prior phases:** `runs/phase1,2/pod_v_verify/c7-v-w2/`.

## 0. Bottom line

- **α(Q_H²) is NOT 27 and NOT exactly determined. Rigorous interval: `21 ≤ α(Q_H²) ≤ 23`.** The "α(Q_H²)=27?" test is answered **NO** (27 impossible; even 24 impossible). Exact value open in {21,22,23}. Equivalently α(G′)=α(Q²)−1 ∈ {20,21,22}.
- **Lower 21 — VALID_FRAGMENT (independently verified):** w1 C++ ILS on G′=Q²[N̄(0)] found a 20-set; adding the origin gives a **21-set in Q²**. My check: 21 distinct, 210 pairs, **0 conflicts**. Critical decoding: the report's `set_Gprime` entries are **local indices into `q2_meta['allowed']`**, not global Q² indices (global interpretation fails 60 conflicts; mapped interpretation passes). Lift: 7²·21=**1029 words in C7^6**, rate `1029^{1/6}=3.1773805237` (w1 verified lift; below global record 3.25884 → no corridor change). Product with α(Q)=4: **84-set in Q³**, rate `84^{1/3}=4.379519`; all-n rate **√21=4.5825757** (was √20=4.472136). No family beats √21.
- **Upper 24 — PROVED_FRAGMENT (independently re-proved):** Q has 49 vertices, 637 edges, degree 26, **α(Q)=4** exact (my MILP), **ω(Q)=8**. Explicit 8-clique `C0=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]` valid. For independent S⊂Q², row fibres over a clique C form an independent set in Q (≤4); translating C covers each vertex exactly 8 times ⇒ `8|S|≤49·4=196` ⇒ |S|≤24.5 ⇒ **≤24**. My independent check: clique valid, coverage min=max=8, α(Q)=4.
- **Upper 23 — PROVED_FRAGMENT (independently reproduced):** S independent ⇒ row counts `m_x=|S_x|∈{0..4}` integers with `Σ_{x∈C}m_x ≤ α(Q)=4` for every clique C (maximal cliques suffice). I independently enumerated **all 1379 maximal cliques** (49 size 8 + 1330 size 7) by Bron–Kerbosch and solved the **49-variable row-count ILP**: optimal `Σm=23`, dual −23.000000000000252, `m` feasible all clique constraints; LP relaxation 24.5. This is a rigorous upper bound ⇒ **α(Q²)≤23**. (Pod V c7-v-w4 and lead reproduced; same numbers.)
- **Retracted false 24-set — OVERCLAIM corrected:** lead `exact_alpha_q2_milp.py` imposed only 98 row/column clique inequalities (49 cliques × row/col; **no conflict edges**) on 1672 free vertices and returned objective 23 + origin = "24". That is a fibre relaxation upper bound only. I independently checked its 24-point S: **76 conflicting pairs in Q² — not an independent set**. Lead added `exact_alpha_q2_milp.RETRACTED.txt` and rewrote JSON (RETRACTED:true; interval [21,23]; do_not_cite); **retraction is correct** and root docs honour it.
- **Exact α(Q²) not proved.** w1 exact ILP (1672 free vars, 444,588 conflict edges + 49 clique constraints, objective cut ≥20) stopped ~180 s without optimum/dual bound; w5 2401-var MILP timeout; w4 BBMC/BnB timeouts; lead structural MILP (1672 free vars, 444,588 edges + 5159 clique rows + product clique cuts) MILP timeout, **LP bound 24.0 only**; lead fibre2 LP did not finish; lead parity Delsarte integer M=27 timeout (60 s and 240 s; no infeasibility), M=26 feasible (necessary only). No exact optimum.
- **Theta facts:** `θ(Q)=−35+98y−42y²` with `y=2cos(π/7)`; numerically equals `θ(C7)^3/7=5.216754752740535` to 7e-15 (cubic residual 0), `θ(Q)²=θ(C7)^6/49=27.214530150240957` to 8e-14; `27<θ(Q)²<28`. `θ′=θ` on Q and tested powers; Delsarte LP = θ on Q and all powers (phase2). No strict multiplicative upper bound below θ(Q) found; fractional Haemers only √21 ≤ Θ(Q) ≤ H_f ≤ 6.125; θ(G′) unsolved (27 PSD blocks / 42,816 vars).
- **Implication is ONE-WAY only:** `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)` via lift `Θ(C7)≥(7Θ(Q))^{1/3}`; contrapositive `Θ(C7)<θ ⇒ Θ(Q)≤Θ(C7)^3/7<θ(Q)`. The converse/"iff" `Θ(Q)=θ(Q) ⇔ Θ(C7)=θ(C7)` is **FALSE/unproved**: Θ(C7)=θ gives only Θ(Q)≤θ(Q) (already true); proving Θ(Q)<θ(Q) alone does NOT prove Θ(C7)<θ(C7). Root docs final wording is correctly one-way (LEDGER P3-13 "not equivalence", BLOCKER, POD_REPORT, updated PHASE3_RESULTS); an earlier draft/w3 submission had "iff" and was corrected — no residual root overclaim.

## 1. Verdict ledger (details in submission.json)

| id | object/claim | verdict |
| :--- | :--- | :--- |
| P3-FIBRE-UPPER-24 | w3 row-fibre averaging via 8-clique | **PROVED_FRAGMENT** |
| P3-ROWCOUNT-UPPER-23 | 49-var row-count ILP over all 1379 maximal cliques | **PROVED_FRAGMENT** |
| P3-21SET-LOWER | w1 21-set in Q² | **VALID_FRAGMENT** |
| P3-ALPHA-Q2-OPEN | "α(Q²)=27?" / exact α(Q²) | **CONDITIONAL** (27 false; [21,23]; exact open) |
| P3-RETRACTED-24SET | lead relaxation "24-set" | **OVERCLAIM** (retracted; 76 conflicts; do not cite) |
| P3-THETA-AND-IMPLICATION | θ values, θ′=θ, Delsarte LP=θ; one-way implication | **VALID_FRAGMENT** |
| P3-GPRIME-STRUCTURE | G′ 1672 verts, 444588 edges, 45 orbits, ω=64, inertia weak, θ(G′) open | **VALID_FRAGMENT** |
| P3-ALLN-FAMILIES-AND-LIFTS | w5 linear/product/hom families; lifts; rates | **VALID_FRAGMENT** |
| P3-DELSARTE-INTEGER-AND-SOLVER-STATUS | parity Delsarte / solver timeouts | **OPEN** (no bound) |
| P3-FINAL-ROOT-DOCS-AUDIT | root docs | **VALID_FRAGMENT** (honest; retraction honoured; one-way corrected) |

## 2. Exact receipts (this scope)

- `scripts/40_qh_verify.py`: Q builder; strong-product code verifier.
- `scripts/41_qh_phase3_receipts.py` → `outputs/41_qh_phase3_receipts.{txt,json}`: Q edges637 deg26; w3 clique valid; my max-clique search ω=8; α(Q)=4 MILP; coverage 8; bound 24; phase2 20-set valid (0 bad pairs; projections 17,10); **w1 21-set valid (size21 distinct, 0 bad pairs, 210 pairs)**; wrong global-index interpretation 60 bad pairs.
- `scripts/42_fibre_lp_allcliques.py` → `outputs/42_fibre_lp_allcliques.{txt,json}`: 1379 maximal cliques {7:1330, 8:49}; 2401-var z LP=24.5; z-MILP timed out (incumbent22, dual24) — not used.
- `outputs/43_rowcount_ilp.{txt,json}` (inline run of same logic): **49-var row-count ILP optimal 23, dual −23.000000000000252, LP 24.5, m feasible**.
- `outputs/44_theta_algebra.txt`: θ(Q) formula vs θ7³/7 (diff 7.1e-15), θ(Q)² vs θ7⁶/49 (diff 7.8e-14), cubic residual 0, 27<θ²<28.
- `outputs/pod_l_poll.log`: 15 s poll; `outputs/pod_l_snapshot_final.json`; `outputs/03_claim_scan_final.json`.

## 3. Root-doc audit (PHASE3_RESULTS, LEDGER, BLOCKER, POD_REPORT.md/json, ROSTER)

- **Honest, no finite-level/Theta overclaim:** interval [21,23] labelled rigorous finite bracket; exact open in {21,22,23}; "strict finite gap below θ(Q²)=27.21453" explicitly finite only; no Theta(Q)<θ(Q) or Theta(C7)<θ claim; corridor unchanged; no all-n theta-rate family claimed.
- **Retraction honoured:** PHASE3_RESULTS §5, POD_REPORT key result 7, LEDGER P3-09, BLOCKER P3-8 all say exact_alpha_q2_milp was fibre-only, reported 24-set has 76 conflicts, not cited as a bound/code, overwritten RETRACTED.
- **Implication corrected:** final root docs consistently one-way (`⇒`), converse explicitly NOT established; LEDGER bottom line "conditional implication (not equivalence)"; w3 submission/README corrected. No residual "iff" in final root docs.
- **No strict upper bound claim:** θ, θ′, Delsarte LP = θ; fractional Haemers gives only upper 6.125 and no d/s<5.21675; θ(G′) open; w1/w4/w5/lead exact attempts honestly reported as timeouts/scratch.
- **Minor doc issues (not overclaims):** README absent at snapshot; earlier drafts had "iff" and w5 older [20,27] bounds (corrected/superseded); lead's Delsarte Q2b JSON `min_fourier=-25.828` is a verification sign bug (my rebuild of M=26 C vector gives min Fourier +0.085805≥0); phase-2 `verify_q2_20.json` field `independent_Q2:false` is a variable-shadow bug while its txt printed True (witness valid); w2/w4 worker READMEs may still cite [21,24] (root says superseded by ≤23).

## 4. Explicit answer

**No complete proof, no equality proof, no strict upper bound below θ(Q) or θ(C7) exists in Pod L phase 3.** The main finite target is answered negatively: α(Q²)≠27; best rigorous result is **21 ≤ α(Q²) ≤ 23**, with a verified 21-set, verified 1029-word C7^6 code (rate 3.1773805, below global record), and an elementary/ILP upper bound. Exact α(Q²)∈{21,22,23}, Θ(Q)=θ(Q) (and hence equality for C7), θ(G′), fractional Haemers <θ(Q), and all-n theta-rate codes all remain OPEN.
