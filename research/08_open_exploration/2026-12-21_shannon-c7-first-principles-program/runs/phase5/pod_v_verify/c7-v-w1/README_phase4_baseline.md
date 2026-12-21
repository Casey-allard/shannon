# c7-v-w1 — Phase-4 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 4 (goal round 3), shared
task-71, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase4/pod_v_verify/c7-v-w1/`; phase0–3 and all other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs copied: `README_phase3_baseline.md`, `submission_phase3_baseline.md`.
Reproduce core audits: `bash scripts/run_all.sh` (build → selftest_phase4 →
phase4_claim_audit → exact Krawczyk64 → hashes; exact Krawczyk64 ~90 s).
Support-orbit/hom audits were run as standalone exact computations whose JSON
receipts are in `outputs/`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-4 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic upper bound
`Θ(Q_H)<θ(Q_H)`, no strict Θ(C7) improvement: corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.

**New rigorous finite result, fully independently audited:**
`21 ≤ α(Q_H²) ≤ 22` (previously [21,23]). Exact α(Q_H²) remains open in
{21,22}; **no 22-set found**, no 23-set. Finite-level only — it does NOT
prove `Θ(Q_H)<θ(Q_H)` or any Θ(C7) bound.

**New exact sparse Q~ certificates (independently accepted):** four hard
77-escape tensors now have computer-assisted-exact `Q(T)≥4` via our own
exact-rational Fraction interval verification of general-map 64×64 Krawczyk:
`E77_9_rank(7,7,7)_sz33`, `E77_20_rank(7,7,6)_sz34`,
`E77_8_rank(7,7,6)_sz34`, `E77_30_rank(7,7,6)_sz34`. This seals every
admissible H at ≥4>θ for these sparse tensors (still finite/tensor-level, not
a Θ(C7) proof).

---

## 2. Independent audit of α(Q_H²) ≤ 22 (own code, no Pod-L reuse)

1. **Maximal cliques / row-fibre bound.** Own Bron–Kerbosch on Q_H gives
   exactly **1379 maximal cliques =49 size8 +1330 size7**. Integer LP
   `max Σ_x m_x`, `m_x∈{0..4}`, `Σ_{x∈C}m_x≤4` for every clique C: optimum
   **23** (HiGHS optimal). Add binary `z_x` with `2z_x≤m_x`, enforce
   `Σ m_x=23`: `max Σz_x = 0` (optimal, ~1e-12) ⇒ **every optimal sum-23
   row-fibre vector is 0/1 with support size23** and `|S0∩C|≤4` all cliques.
2. **All optimal supports = one Aut(Q)-orbit of size147.** Representative
   `S0=[2,4,6,7,8,10,11,14,17,18,22,23,26,29,30,32,33,36,38,41,44,45,48]`
   verified valid. Generated the full affine Aut(Q) orbit (6 linear
   matrices × 49 translations): **147 distinct supports**, all satisfy all
   1379 clique constraints. Adding all 147 no-good cuts
   `Σ_{x∈S}z_x≤22` to the binary system (clique constraints, `Σz=23`)
   gives **HiGHS status 2 INFEASIBLE** (26.9 s, gap0). With step 1 this
   exhausts all optimal supports. Receipt: `outputs/support_orbit_audit.json`.
3. **No 0/1 lift = no homomorphism Q[S0]→\overline{Q}.** A 0/1 row-fibre lift
   chooses y_x for each x∈S0 such that every edge xx' of Q[S0] maps to a
   pair (y_x,y_x') distinct and non-adjacent in Q (edge differences in the
   22-element nonedge connection set). Own independent exact AC-3 +
   MRV bitmask backtracking, WLOG f(rep[0])=0 by vertex-transitivity of
   complement Q: **no homomorphism exists**; exhaustive search `nodes=23`
   (0.75 s), root AC feasible then all branches fail. H=Q[S0]: 23 vertices,
   128 edges, degree [10^5,11^10,12^8], triangles204, K4=101.
   Receipt: `outputs/hom_refutation_audit.json`.
4. Any independent 23-set in Q_H² would give such an optimal row-fibre vector
   and homomorphism; contradiction. Therefore **α(Q_H²)≤22**. Lower
   `α(Q_H²)≥21` remains the independently verified phase-3 21-set (zero
   conflicts; explicit 1029-word C7^6 lift zero conflicts; rate√21,
   lift rate 1029^(1/6)=3.177380524). Hence **21≤α(Q_H²)≤22** rigorously.
   Pod L lead/w3/w5 independent implementations agree (lead/w3/w5 UNSAT and
   all 3 steps; Pod V full-chain audit above).

---

## 3. New exact Q~ certificates — Krawczyk64 (general non-symmetric maps)

Pod T w3 `p4_krawczyk_general.json` / `p4_krawczyk64_certificates.json`
provide 84-variable maps (A,B,C∈R^{4×7}), rank-64 maps-only Jacobian,
64 free/20 fixed variables and a full 64×64 square subsystem covering **all
64 D4 equations** (no omitted residuals). We re-verified each with our OWN
exact-rational Fraction interval arithmetic (`scripts/audit_krawczyk64_exact.py`):
rational center den1e6, exact F0 and Jacobian, rational B den1e8, exact
Fraction interval J(X), strict Krawczyk inclusion K(X)⊂int(X):

| tensor | support/ranks | exact min margin | radius |
| :--- | :--- | ---: | ---: |
| E77_9_rank(7,7,7)_sz33 | 33 offdiag +7 diag, ranks(7,7,7) | **3.0577018e-7** | 1e-6 |
| E77_20_rank(7,7,6)_sz34 | 34 offdiag, ranks(7,7,6) | **3.5806821e-7** | 1e-6 |
| E77_8_rank(7,7,6)_sz34 | 34 offdiag, ranks(7,7,6) | **4.44709995e-7** | 5e-7 |
| E77_30_rank(7,7,6)_sz34 | 34 offdiag, ranks(7,7,6) | **4.78762424e-9** | 1e-6 |

Strict inclusion ⇒ real (A,B,C) with `(A⊗B⊗C)T=D4` ⇒ **Q(T)≥4**, hence
H(T)≥4>θ for every admissible H, for these four hard77 escape tensors.
Receipt: `outputs/krawczyk64_exact_audit.json`. Pod T w1/w5 exact audits
independently agree; Pod T root PHASE4_RESULTS.md records acceptance.
All other hard P3/77 candidates remain numeric-only; O34 F567 numeric-only;
no Q(T)=3, no Q~<θ, no new H<θ. Pod T also proved all-T coordinate-sealed
support-size threshold 7 offdiag (support≤13), but that is not a new
certificate beyond exact Q≥4.

---

## 4. Other Phase-4 audits / status

* **Baseline Q_H (all8) re-verified:** α=4, ω=8, independent-set counts
  [1,49,539,1372,735,0], λ_min=−1−3y mult6, θ(Q_H)=θ³/7=−35+98y−42y² exact
  in Q(y) via exact primal/dual LP certificates; θ-tightness OPEN.
* **Pod L w1 qh_rowlp label error:** `outputs/qh_rowlp.json` recorded
  `lp_bound=23`; that is the MILP optimum because `res` was overwritten
  before dump. True LP relaxation is **24.5**; ILP optimum23. Reported to
  Pod L (acknowledged); no bound change. `cliques_rowlp.txt` was correct.
* **Pod A phase4:** no exact subtheta G_p/fractional-Haemers bound or new
  spectral point found in audited outputs; block-circulant/seeded G_p,
  minrank probes, Fourier fractional/nuclear, box-secant and G_p bounds are
  numeric/exploratory and stay above θ(Q_H)=5.21675 (or above θ(C7)=3.31767
  for C7). G_p baseline N7 exact d=2 representation re-checked
  (`selftest_phase4`: p=1/200 value≈3.512151 >θ; p=1/2≈4.949747>θ).
* **Pod S phase4:** lead: no translation-invariant rank≤4 PSD box witness on
  Q_H; w2 monomial candidates with `F(Q)=√21≈4.5826<θ(Q)` are **invalid as
  bounds** — validation shows α violations/up to 20–31 connected/disconnected
  violations and monotonicity violations (lead_F/small_F/extended_F all fail);
  no proof or valid new spectral point <θ. w4 quotient-corner calculations
  restate covering relation `Θ(Q)≤Θ(C7)^3/7` and no new valid strict bound.
* **Pod E phase4:** K1 n=2 exact rational PSD/inequality replay reported PASS
  (m_K1≥92765173/10^9, still below candidate m₂=143104/1534511); RENYI(3/2)/
  PSD/MGF tests are candidates/negative partials; no all-n TRMI proof and no
  certified-global counterexample inside window in audited outputs. No direct
  Θ improvement; conditional bounds remain conditional. We did not re-derive
  the 181×181 K1 rational matrix here (secondary global-optimization claim).
* **Pod T root PHASE4_RESULTS.md reviewed:** agrees E77_9/E77_20 exact
  (Pod V accepted), E77_8/E77_30 exact, no Q=3/no Q~<θ/no new H; all hard
  remaining candidates numeric-only.

---

## 5. Files

```
c7-v-w1/
├── README.md, README_phase3_baseline.md, submission.md,
│   submission_phase3_baseline.md, submission.json
├── shannon_calib/                 copied phase3 exact harness (Q_H, theta, G_p certifiers)
├── scripts/
│   ├── selftest_phase4.py         Q_H exact + G_p N7 baseline
│   ├── audit_phase4_claims.py     baseline Q_H² + Pod L scans + all-pod snapshots + final additions
│   ├── audit_krawczyk64_exact.py  own exact-rational Krawczyk64 for all four E77 entries
│   ├── run_all.sh, build_certificates.py, selftest.py, hash_manifest.py, check_hashes.py
├── certificates/, data/           baseline exact assets
└── outputs/
    ├── selftest_phase4.json/txt, phase4_claim_audit.json/txt
    ├── krawczyk64_exact_audit.json/txt
    ├── support_orbit_audit.json, hom_refutation_audit.json
    ├── build_certificates.txt, selftest.json/txt, hashes.json, check_hashes.txt
```

**Final verdict:** no complete proof; no equality/strict asymptotic bound.
New rigorous finite `21≤α(Q_H²)≤22` fully independently verified; four hard
sparse 77-escape tensors E77_9/20/8/30 have independently exact-rational
verified `Q(T)≥4`; all other claims audited are numeric/partial or invalid.
