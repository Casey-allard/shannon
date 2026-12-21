# c7-v-w2 — Phase 4 audit of Pod L: Q_H exact α(Q_H²), theta-tightness, Delsarte/retractions

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-71; tree-6be26c8968d658d3).
**Scope:** only `runs/phase4/pod_v_verify/c7-v-w2/`; target read-only `runs/phase4/pod_l_lower/` and Pod A Q_H probes.
**Status:** FINAL. Pod L root docs audited: PHASE4_RESULTS.md, LEDGER.md, BLOCKER.md, POD_REPORT.md/json, ROSTER.json (root README.md not present at snapshot).

## Bottom line

- **New rigorous finite interval: `21 ≤ α(Q_H²) ≤ 22`** (was `[21,23]`); exact value **OPEN in {21,22}**; `α(G')∈[20,21]`. **No exact α(Q²) proof; no 22-set found.**
- **Upper 22 — PROVED_FRAGMENT, independently audited chain:**
  1. Row-fibre integer relaxation over **all 1379 maximal cliques** (49 size-8 + 1330 size-7) of Q has optimum **23** (LP 24.5); valid because for every clique C of Q, row fibres of an independent S form an independent set in Q (Σ_{x∈C}|S_x|≤α(Q)=4). (My phase3 43 ILP; Pod L/lead/w1/w3/w4/w5 reproduce.)
  2. No size-23 relaxation solution has any `m_x≥2`: transitivity sends x→0, and `m_0≥2` gives max **22**. My independent check: for all 49 x no feasible size-23 m with m_x≥2; max sum with any m_x≥2 = **22** (`outputs/50_rowfibre_probe_verify.txt`).
  3. All 0/1 size-23 supports form **one Aut(Q)-orbit of size 147** (Aut(Q)=Z7²⋊C6 order 294, stabilizer 2; 69 contain 0). My independent build: 6 linear matrices × 49 translations =294; witness support orbit size147; every orbit member feasible; **MILP with no-good cuts for all 147 orbit masks + binary sum23 + clique constraints is INFEASIBLE** (`outputs/51_unique_support_realize.txt`; 28.3s). Lead/w3/w4 same.
  4. A 0/1 row support lifts to a 23-point independent set in Q² **iff** a graph homomorphism `f:Q[S0]→complement(Q)` exists (adjacent rows require f(x)−f(x')∉S∪{0}, i.e. one of 22 allowed nonedge differences; non-adjacent rows unconstrained). `Q[S0]`: 23 vertices, **128 edges**, max degree 12, degrees (12^8,11^10,10^5), 204 triangles, 101 K4s. **Exhaustive AC-3 + MRV backtracking UNSAT** for the representative: lead C++ INFEASIBLE **nodes 1128**; my independent Python implementation **UNSAT for two different orbit representatives R1/R2, nodes 1128 each** (`outputs/52_hom_csp_check.txt/json`; 97s/152s); w3 (fix f(S0[0])=0) nodes23; w1 nodes24; w4 nodes23.
  ⇒ no size-23 independent set; **α(Q²)≤22**.
- **Lower 21 — VALID_FRAGMENT:** Phase-3 verified 21-set (21 distinct, 210 pairs, 0 conflicts; w4 re-verified); lift 1029 words C7^6 rate 3.1773805; α(Q³)≥84 rate 4.379519; Θ(Q)≥√21=4.5825757. Phase-4 searches found no 22-set: w1 four 150s ILS runs from 21-set no improvement; w5 26 supports min-conflicts/FC no hom (budgets not exhaustive); support MILP timed out. Exact remains {21,22}.
- **Theta(Q): OPEN / no strict upper.** θ(Q)=θ(C7)³/7=5.216754752740535; θ(Q)²=27.214530150240957; θ′=θ, Delsarte LP=θ on Q and powers; fractional Haemers only √21≤Θ(Q)≤H_f≤H≤6.125, no d/s<5.21675; θ(G′) unsolved (order-72 isotypic bases: 27 irreps 12×1d+15×2d, 1672 columns, max‖BᴴB−I‖=6.36e−14, 6759 edge orbits; barrier stalled y≈1915, no value); ω(G′)=64 ⇒ fractional clique cover ≥26.125>26. No theta-rate all-n family. **One-way implication only:** Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7) (lift Θ(C7)≥(7Θ(Q))^{1/3}); converse not established; proving Θ(Q)<θ(Q) alone does NOT prove Θ(C7)<θ(C7). Final root docs state this correctly (no "iff").
- **Delsarte parity integer audit:** lead M=27 timed out (60s, 240s; no infeasibility), M=26 feasible (C sum325). I rebuilt L/K and evaluated C: min Fourier +0.085805≥0, max676 — feasible necessary state; lead's reported `min_fourier=-25.828` is a verification sign bug, not a counterexample. Necessary condition only; no bound; weaker than 22.
- **Retractions/corrections retained:** Phase-3 lead `exact_alpha_q2_milp` was fibre-relaxation only; reported 24-set has 76 conflicts; overwritten RETRACTED and not cited. w1 phase-4 partial enumeration (78 supports/orbit78) is incomplete (time limit); true total 147 in one orbit — w4/lead/w3 flag, root docs authoritative. w1 `qh_rowlp` lp_bound earlier stored 23 was ILP value; true LP 24.5, ILP 23. Root docs honest; no residual overclaim.
- **Other phase-4 pods screen (Pod A Q_H probes):** no strict all-n bound below θ(Q) found in outputs read. Box-secant: 3≤r₊(Q)≤5 (best rank5 witness) ⇒ Φ_box(Q)∈[4,6]; rank≤4 strict fit not found (rank4 best margin +0.00225); Φ_box finite-level only and not submultiplicative — a finite value <θ(Q) would not refute Θ(Q)=θ(Q). G_p/seeded d2 values large (~36–48) >θ; fractional rank probes no rank≤5; F2 circulant probe only. Nothing changes Pod L interval or theta-tightness open status. (Screen, not full audit.)

## Receipts (this scope)

- `scripts/40_qh_verify.py` — Q builder / strong-product code verifier (carried from phase3).
- `scripts/41_qh_phase3_receipts.py` — phase3 receipts (21-set, fibre24, 20-set).
- `scripts/42_fibre_lp_allcliques.py` — all 1379 cliques, z-LP 24.5, z-MILP timeout dual24 (not used).
- `outputs/43_rowcount_ilp.json` (phase3) — 49-var row-count ILP opt23 dual−23.000000000000252.
- `outputs/50_rowfibre_probe_verify.txt` — no size-23 m with m_x≥2; max with any m_x≥2 =22.
- `scripts/51_unique_support_realize.py` + `outputs/51_unique_support_realize.{txt,json}` — orbit147, exclude-orbit MILP infeasible. NOTE: JSON `realize_sol=[]` comes from an earlier buggy run (row sums were not equality); ignore that field; fixed realizability MILP was still running at finalization. The exclude-orbit result is valid.
- `scripts/52_hom_csp_check.py` + `outputs/52_hom_csp_check.{txt,json}` — independent exact AC-3+MRV CSP; UNSAT R1/R2, edges128, nodes1128.
- `scripts/45_build_submission_p4.py` → `submission.json` (6 entries, 8 doc issues).
- `outputs/pod_l_poll.log` — 15s poll of Pod L phase4.

All runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.
