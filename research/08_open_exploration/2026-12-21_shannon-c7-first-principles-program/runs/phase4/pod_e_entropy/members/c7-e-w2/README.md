# c7-e-w2 — Phase 4: exact replay of the K1 n=2 certificate, copositive/K1/K2 and KKT-MILP status

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-70`) |
| Target | exact global classification/copositivity: replay rational K1 n=2 certificate; close gaps via K2/K1 cuts/CLARABEL; K1 n=3; KKT-MILP n=2; test any certified global point against TRMI |
| Status | **partial / negative** — exact replay of the rational K1 n=2 certificate PASSES; no gap closed; no global certificate and no certified-global TRMI counterexample |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no finite-only Theta claim |
| Artifacts | `README.md`, `submission.json`, `scripts/{k1_lib.py,k1_n3_lib.py,01_replay_k1_n2_cert.py,02_k1_n2_dedup_clarabel.py,03_k1_n3_clarabel.py,04_kkt_milp_n2.py,04b_kkt_milp_n2_lb.py,05_caseA_H40_dnn.py,06_k1_translation_ansatz.py}`, `outputs/01`–`06` |

---

## 0. Outcome in one screen

1. **Exact rational K1 n=2 certificate replayed and verified [replay PASS,
   exact finite arithmetic].** Loaded the saved `h_orbit_rationals` (181
   rationals with denominator `10^9`) from
   `outputs/phase2_k1_n2_rational_cert_source.json`; reconstructed
   `H_0[i,j]=h[orb[i,j]]` using `scripts/k1_lib.py::orbit_maps(2)`; verified
   exact rational `LDL^T` positive definiteness (minimum pivot
   `4.64466835e-09`), reconstructed all K1 inequalities with
   `build_k1_constraints(2,F(3,5),maps)`, checked every inequality is
   `>=0` at `m_saved`, and recomputed the exact minimum over rows:
   `m_cert = 92765173/1000000000 = 0.092765173`. Thus
   `m_K1(0.60) >= 92765173/1000000000` is a rigorous finite K1 lower bound
   (not a global-optimality proof for `m_2`). The exact gap to the n=2
   candidate `m_2=143104/1534511` is
   `143104/1534511 - 92765173/1000000000 = 754821614597/1534511000000000
   = 0.00049189716763` (`0.5275%` of candidate). Artifact:
   `outputs/01_k1_n2_replay.json`.

2. **Deduplicated SDPs / gap-closing attempts.**
   - CLARABEL on the deduplicated K1 n=2 SDP (73 unique inequalities; raw
     307) gives `m_K1 = 0.0910803567 / 0.0919546224 / 0.0927651605` at
     `s=.56/.58/.60` (status `optimal_inaccurate`, ~6 s each). The s=.60
     value is `1.2e-8` below the exact rational bound; the exact rational
     certificate is authoritative. Artifact:
     `outputs/02_k1_n2_dedup_clarabel.json`.
   - No additional valid K1 cut was found that improves the K1 optimum; K1
     remains at `.09276517` with gap `.000491897`.
   - Prior Phase-4 receipt (not recomputed here): corrected Parrilo K2 n=2
     dual bound `<= 0.093122280` at s=.60 (gap `.000134790` = `0.1445%` of
     candidate); K2 primal ~`.093126284` with inequality violation
     `5.68e-4`; earlier K1 `.092765171`; DNN `.090851972`. K2 does not close.
     K3 (degree 10/12) was not attempted. Therefore **no global
     optimality proof for the n=2 s=.60 candidate is obtained**; the
     remaining certified/numeric gap is at least `1.35e-4` (K2) and
     `4.919e-4` (K1 exact rational).

3. **K1 at n=3: constructed; CLARABEL on the deduplicated 564-constraint SDP
   did not produce a value before wrap (no bound claimed).**
   Deterministic reductions: N=343, point group order 48, **Kh=1536**
   H-orbit variables, `Kd_nonzero=19`, `Ktr=2867`, raw constraints 2887,
   exact deduplicated constraints **564**. A CLARABEL run was launched on the
   564-row SDP; it did not complete/return within the available time (see
   `outputs/03_k1_n3_status.json`, status incomplete; process stopped at
   wrap). Prior SCS attempts were also incomplete. **No K1 n=3 lower bound is
   claimed.**
   - A valid **translation-invariant H_0 ansatz** was solved exactly as a
     small LP (20 sigma orbits; Fourier PSD constraints): at n=2 it gives
     `0.090851972`, at n=3 it gives `0.027384293`, i.e. exactly the DNN value
     `vartheta^{-n}`. Thus the fully translation-symmetric H_0 subspace of K1
     collapses to the DNN lower bound; the n=2 K1 improvement requires
     non-translation-invariant H_0 (181 orbit variables), consistent with
     Kh=1536 at n=3. Artifact:
     `outputs/06_k1_translation_ansatz.json`.
   - Prior DNN n=3 `.0273842934`; recorded Lasserre-2 `.02751686`; candidate
     `m_3=2218112/77998197=.028437990688`; gaps `3.705%` (DNN), `3.239%`
     (Lasserre-2).

4. **KKT-MILP at n=2, s=3/5 (4-case symmetry reduction + Stage-30 cuts).**
   Formulation: variables p_i (49), m, z_i binary; KKT `Wp_i-m>=0` all i,
   `Wp_i-m<=M(1-z_i)`, `p_i<=m` atom cap, `p_i<=z_i`, canonical max
   `p_0>=p_i`, plus 2x2-clique, Hamming-1-edge and 1D-fiber cuts; cases
   `A, B2, B1a, B1b` as defined in Stage-30 (case A isolated 0; B2 diagonal
   neighbour and no Hamming; B1a horizontal (0,1) and no vertical; B1b both
   Hamming). HiGHS via `scipy.optimize.milp`, 30 s per case:
   - Run 04 (`M=10`, default m bounds): **A** time limit, incumbent
     `0.0941090644`, dual bound `0.0617584456`, gap `34.38%`, 950 nodes,
     support 18; **B2** time limit, no incumbent/dual returned; **B1a** time
     limit, no incumbent/dual returned; **B1b** time limit, incumbent
     `0.0987755102` (uniform all-49), dual `0.0607690402`, gap `38.48%`,
     1127 nodes. Artifact: `outputs/04_kkt_milp_n2.json`.
   - Run 04b (tighter `m in [K1_lower=0.092765173, candidate=0.093257070]`,
     row-tight big-M `M_i=rowsum_i-m_lb`, `p_i<=m_ub z_i`): all four cases
     hit 30 s time limit with no incumbent/dual returned. Artifact:
     `outputs/04b_kkt_milp_n2_lb.json`.
   - **Case A reduced H40 check:** if state `(0,0)` is isolated in support,
     `m_A = m_H40/(1+m_H40)` exactly, where H40 is the 40-state subgraph
     outside the closed confusability neighbourhood of 0. DNN on H40 gives
     primal/dual `0.101101854 / 0.101101848`, below the threshold
     `m_candidate/(1-m_candidate)=0.102848412` needed to rule out Case A; so
     **Case A is not ruled out by this cheap bound**. Artifact:
     `outputs/05_caseA_H40_dnn.json`.
   - Prior record (not rerun): Stage-30 KKT-MILP without cuts at n=2 s=.60
     dual `.06449` vs incumbent `.09373481` (31% gap, 120 s); with cuts dual
     `.07774234` vs incumbent `.09408245` (17.4% gap, 419 s); Stage-30 global
     certifications at s=.70–.95 via K1 + exhaustive 4-case KKT-MILP.
   - **No case was proved infeasible; no case was closed to the candidate;
     KKT-MILP is a negative/weak-bound route at s=3/5.**

5. **No global certificate, no certified-global counterexample, no TRMI
   test at a newly certified global point.** The n=2 candidate
   `143104/1534511` and n=3 `p*` remain strict local KKT candidates with
   global optimality open. Since nothing was certified global here, no new
   TRMI evaluation is claimed; recorded window candidate ratios remain
   `n=2 s=.60: 0.1636008`, `n=3 p*: 0.1452883`, both `>1/8`.

6. **TRMI all-n proof / other routes:** not advanced in this round (this
   slot was the copositivity/KKT assignment); no new all-n inequality and no
   EOH revival. Corridor unchanged.

---

## 1. Exact replay details (n=2 K1 certificate)

- Input file copied for self-containment:
  `outputs/phase2_k1_n2_rational_cert_source.json` (contains
  `h_orbit_rationals` of length 181, rational denominator `10^9`,
  `m_K1_rational_certificate="92765173/1000000000"`).
- `scripts/01_replay_k1_n2_cert.py`:
  - `orb = orbit_maps(2)['orb_pair']`; `Hq[i][j]=F(h[orb[i][j]])`;
  - symmetry checked; exact rational LDL^T all pivots `>0`
    (min pivot `4.6446683517e-09`);
  - `A,b = build_k1_constraints(2,F(3,5),maps)`; exact coefficient rows
    recovered as integers `-1,-2,-3`; every row evaluated at `m_saved` is
    `>=0` (minimum exactly `0` on active constraints);
  - recomputed exact `m_cert = min_rows rhs/|coef_m| =
    92765173/1000000000`, equal to saved m.
- This is a rigorous K1 relaxation lower bound only; it does **not** prove
  `m_2(3/5)` candidate global.

---

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_replay_k1_n2_cert.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_k1_n2_dedup_clarabel.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_k1_n3_clarabel.py   # long; was incomplete
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_kkt_milp_n2.py 30
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04b_kkt_milp_n2_lb.py 30
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_caseA_H40_dnn.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/06_k1_translation_ansatz.py
```

| file | content |
| :--- | :--- |
| `scripts/k1_lib.py`, `k1_n3_lib.py` | deterministic K1 orbit/constraint builders (n=2 / n=3) |
| `scripts/01_replay_k1_n2_cert.py` → `outputs/01_k1_n2_replay.json` | exact replay of phase-2 rational certificate |
| `scripts/02_k1_n2_dedup_clarabel.py` → `outputs/02_k1_n2_dedup_clarabel.json` | CLARABEL on 73-row dedup K1 n=2 |
| `scripts/03_k1_n3_clarabel.py` → `outputs/03_k1_n3_status.json` | K1 n=3 CLARABEL attempt; incomplete, no bound |
| `scripts/04_kkt_milp_n2.py`, `04b_kkt_milp_n2_lb.py` → `outputs/04*.json` | 4-case KKT-MILP runs/logs |
| `scripts/05_caseA_H40_dnn.py` → `outputs/05_caseA_H40_dnn.json` | Case A H40 reduction + DNN lower bound |
| `scripts/06_k1_translation_ansatz.py` → `outputs/06_k1_translation_ansatz.json` | translation-invariant H0 LP ansatz = DNN |

No installs/network/git; CPU only; writes only this member directory; no pycache.

---

## 3. Handoff to `c7-pod-e`

- **Replay [PASS]:** exact rational `H_0` (181 h-values saved in
  `phase2_k1_n2_rational_cert_source.json`) is PSD by exact LDL^T and all K1
  inequalities hold at `m_saved=92765173/1000000000`; recomputed exact
  `m_cert=92765173/1000000000`. Gap to `143104/1534511` is
  `754821614597/1534511000000000 = 0.000491897168`.
- **Gap closing:** CLARABEL dedup n=2 values match (within `1e-8`) K1; K2
  prior dual `<=.093122280` (gap `1.35e-4`) remains the best recorded n=2
  lower bound and does not close; no new K1 cut; K3 not attempted.
- **K1 n=3:** Kh=1536, 564 dedup constraints; CLARABEL run incomplete
  (status file); translation-invariant H0 ansatz gives exactly DNN
  (`0.027384293` n=3 / `0.090851972` n=2), so it does not improve the DNN
  floor. No K1 n=3 bound claimed.
- **KKT-MILP:** 4 cases, 30 s each: A/B1b weak incumbents/duals (see exact
  numbers), B2/B1a no incumbent; tighter run 04b no incumbent/dual in 30 s;
  Case A H40 DNN `.10110185 < needed .10284841`, so not ruled out. No case
  proved infeasible, no case closed. Prior Stage-30 global n=2 certs only
  `.70–.95`.
- **No global certificate, no global counterexample; no new TRMI test;**
  status partial/negative; corridor unchanged.
