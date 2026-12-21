# c7-v-w1 — Phase-4 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 4. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-71. **Write scope:** only
`runs/phase4/pod_v_verify/c7-v-w1/`. Pinned env `CUDA_VISIBLE_DEVICES=""
PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
Baseline docs `README_phase3_baseline.md`, `submission_phase3_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**New rigorous finite result: `21 ≤ α(Q_H²) ≤ 22`** (previous [21,23];
exact value open in {21,22}; finite-level only, never promoted to Θ).
**New exact Q~ certificates:** four hard 77-escape tensors E77_9, E77_20,
E77_8, E77_30 have `Q(T)≥4` accepted via our own exact-rational Krawczyk64
verification (all 64 D4 equations).

## 1. α(Q_H²) ≤ 22 — full chain independently audited (own code)

1. Own Bron–Kerbosch: **1379 maximal cliques** of Q_H (49 size8+1330 size7).
   Row-fibre ILP `max Σm_x`, m∈{0..4}^49, `Σ_{x∈C}m_x≤4` all C: optimum
   **23**. Adding binary z, `2z_x≤m_x`, `Σm=23`: max Σz = **0** (optimal,
   ~1e-12) ⇒ every optimal sum-23 row-fibre vector is **0/1**, support size23,
   `|S0∩C|≤4` all cliques.
2. Representative
   `S0=[2,4,6,7,8,10,11,14,17,18,22,23,26,29,30,32,33,36,38,41,44,45,48]`
   valid. Own full affine Aut(Q) orbit (6×49): **147 distinct supports**, all
   satisfy all clique constraints. Binary MILP with clique constraints,
   Σz=23, and all147 no-good cuts `Σ_{x∈S}z_x≤22`: **HiGHS status2
   INFEASIBLE** (26.9s, gap0) ⇒ all optimal supports are exactly this orbit.
3. 0/1 lift is a graph homomorphism `Q[S0]→complement(Q)`. Own independent
   exact AC-3 + MRV bitmask backtracking (fix f(rep[0])=0 WLOG): **NO
   homomorphism**, exhaustive **nodes=23** (0.75s). H=Q[S0]:23 vertices,
   128 edges, triangles204, K4=101.
4. Hence no independent 23-set in Q_H² ⇒ **α(Q_H²)≤22**. Lower21 remains
   phase-3 verified 21-set (zero conflicts; explicit lift1029 words C7^6
   zero conflicts; rate√21=4.582575695, lift rate3.177380524).
   **21≤α(Q_H²)≤22 rigorously established (no gap).** Receipts:
   `outputs/support_orbit_audit.json`, `outputs/hom_refutation_audit.json`.
   Pod L lead/w3/w5 and Pod V agree.

## 2. Krawczyk64 exact-rational audits (general non-symmetric maps)

Pod T w3 `p4_krawczyk_general.json` and `p4_krawczyk64_certificates.json`:
84 vars, 64 free/20 fixed, rank64 maps Jacobian, full 64×64 subsystem on all
64 D4 equations. Own exact Fraction interval verification
(`scripts/audit_krawczyk64_exact.py`): rational center den1e6, exact F0/J,
rational B den1e8, exact intervals; strict K(X)⊂int(X):

| tensor | exact min margin | radius |
| :--- | ---: | ---: |
| E77_9_rank(7,7,7)_sz33 | 3.0577018e-7 | 1e-6 |
| E77_20_rank(7,7,6)_sz34 | 3.5806821e-7 | 1e-6 |
| E77_8_rank(7,7,6)_sz34 | 4.44709995e-7 | 5e-7 |
| E77_30_rank(7,7,6)_sz34 | 4.78762424e-9 | 1e-6 |

⇒ real (A,B,C) with `(A⊗B⊗C)T=D4` ⇒ Q(T)≥4 and H(T)≥4>θ for every admissible
H on these four sparse 77-escape tensors. Receipt:
`outputs/krawczyk64_exact_audit.json`; Pod T root PHASE4_RESULTS.md records
acceptance. All other hard P3/77 and O34 F567 remain numeric-only; no Q(T)=3,
no Q~<θ, no new H<θ.

## 3. Other audits/corrections

* Baseline all8 Q_H re-verified (α=4, ω=8, counts [1,49,539,1372,735,0],
  λ_min=−1−3y mult6, exact θ(Q_H)=θ³/7 in Q(y) primal/dual LP). Theta-tightness
  still OPEN. G_p N7 d=2 baseline re-checked (p=1/200≈3.512151>θ,
  p=1/2≈4.949747>θ).
* **Pod L w1 qh_rowlp.json mislabel:** recorded lp_bound=23 but that is the
  MILP optimum (res overwritten before dump); true LP=24.5. Reported,
  acknowledged; no bound change. `cliques_rowlp.txt` correct.
* **Pod A:** no subtheta exact G_p/fractional-Haemers/new spectral point in
  audited outputs; outputs numeric/exploratory only. `QH_adjacency.npy` etc are
  in Pod A scope, not ours.
* **Pod S:** no translation-invariant rank≤4 PSD box witness; w2 monomial
  candidates giving F(Q)=√21 invalid (α violations 20–31 + monotonicity
  violations); no new valid spectral point. Quotient-corner outputs restate
  covering relation only.
* **Pod E:** K1 n=2 rational replay reports PASS (m_K1≥92765173/10^9 <
  candidate m₂=143104/1534511); no all-n TRMI proof, no certified-global
  counterexample in window seen. Secondary K1 181×181 matrix not re-derived
  here; no Theta claim.
* **Pod T root:** PHASE4_RESULTS.md agrees E77_9/E77_20 exact accepted, no
  Q=3/Q~<θ/new H; now E77_8/E77_30 also Pod V accepted.

## 4. Verdict / receipts

No complete proof, no equality, no strict asymptotic bound. New finite result
`21≤α(Q_H²)≤22` rigorously audited; four E77 tensors Q≥4 exact-verified.
Hashes in `outputs/hashes.json` (mirrored `submission.json`); receipts:
`outputs/selftest_phase4.json`, `outputs/phase4_claim_audit.json`,
`outputs/krawczyk64_exact_audit.json`, `outputs/support_orbit_audit.json`,
`outputs/hom_refutation_audit.json`, `outputs/check_hashes.txt`.
