# c7-v-w1 — Phase-2 exact verification harness & independent audits (Q_H / sparse Q~)

Pod V worker `c7-v-w1` (lead `c7-pod-v`), round 2 / phase 2, tree
`tree-6be26c8968d658d3`, shared task-63. **Write scope:** only
`runs/phase2/pod_v_verify/c7-v-w1/`. Phase 0/1 and all other pod dirs are
read-only sources. No git/installs/pycache/protected paths.

Pinned env for every command:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
```

Reproduce everything (about 2–3 minutes, deterministic):

```bash
cd "<campaign_root>/runs/phase2/pod_v_verify/c7-v-w1"
bash scripts/run_all.sh
```

Expected: `ALL_EXACT_SELFTESTS_PASSED`, `ALL_PHASE1_SELFTESTS_PASSED`,
`ALL_PHASE2_SELFTESTS_PASSED`, `PHASE2_CLAIM_AUDIT_COMPLETE`,
`EXACT_RATIONAL_KRAWCZYK40_AUDIT_COMPLETE`, `HASHES_AND_HYGIENE_OK`.

---

## 1. What is new in phase 2

Self-contained stdlib-only package `shannon_calib/` (phase-1 harness copied into
this scope; baseline docs in `README_phase1_baseline.md` /
`submission_phase1_baseline.md`). New:

| file | contents |
| :--- | :--- |
| `shannon_calib/quotient.py` | Eight 49-vertex quotient graphs `Q_H = Cayley(Z7²,S_H)`, exact cyclotomic spectrum in `Q(y)`, exact `alpha`, `omega`, and **exact primal/dual Fourier-LP SDP certificates for `theta(Q_H) = theta(C7)^3/7 = -35+98y-42y²` in `Q(y)` for all eight lines**; weighted coset theta check |
| `fields.solve_field_linear` | exact Gaussian elimination over `Fraction` / `QRoot5` / `QSeven` (used for exact SDP LP certificates) |
| `scripts/selftest_phase2.py` | self-test of all Q_H exact facts + overclaim checks |
| `scripts/audit_phase2_claims.py` | independent audits of Pod L Q_H power witnesses and invalid outputs, Pod T O7 + Krawczyk claims, Pod A rank-14 G_p candidate, Pod S reflexive densities |
| `scripts/audit_krawczyk40_exact.py` | **exact rational interval** Krawczyk verification of Pod T's repaired 40×40 O34_allones certificates (no float-interval dependence; uses exact Fraction intervals) |

### Q_H exact results (all eight lines `H=<(1,b,c)>`, `b,c∈{2,3,4,5}`, `bc≡±1 mod 7`)

`S_H = { (x1−x0 b, x2−x0 c) mod 7 : x∈{−1,0,1}³\{0} }`, `|S_H|=26`; graph on
Z7² (49 vertices, 637 edges, degree 26), verified for all 8:

| Fact | Exact value / certificate |
| :--- | :--- |
| vertices / edges / degree | 49 / 637 / 26 |
| α(Q_H) | **4** exact (branch-and-bound + witness, all 8) |
| ω(Q_H) | **8** exact (clique B&B + witness, all 8) |
| spectrum | 11 distinct eigenvalues in Q(y): `λ_min = −1−3y = −6.405813207414515…` mult 6; `λ_max=26` mult 1; exact trace 0; all 49 characters verified |
| **θ(Q_H)** | **θ(C7)³/7 = −35+98y−42y² = 5.216754752740542… in Q(y)** for all 8, exact primal/dual circulant LP certificates (11/14 variables; every Fourier eigenvalue ≥0 exactly; primal=dual=θ³/7) |
| weighted coset block system | weights 7 on 49 cosets: `θ_w = 7θ(Q_H) = θ(C7)³` exactly (saturates Pod L's universal ceiling) |
| theta-tightness / capacity | **OPEN**: no proof that `Θ(Q_H)=θ(Q_H)`; no strict upper obstruction (`<θ(Q_H)`) found. If `Θ(Q_H)=θ(Q_H)` then `Θ(C7)=θ(C7)`; conversely `Θ(C7)<θ` implies `Θ(Q_H)<θ(Q_H)` |

This upgrades Pod L's numerical SDP value to a rigorous exact-algebraic
certificate. `θ(Q_H²)=θ(Q_H)²=θ(C7)^6/49` follows from Lovász multiplicativity
(numerical 2401-vertex LP 27.21453015 matches).

**Exact Q_H power lower witnesses independently verified** (`audit_phase2_claims.py`):
`q2_ils` size 20 (also `q2_witness.txt` 20), `qh2_uniform_best` 18,
`qh2_search` 16, `q3_witness.txt` 80 (all zero conflicts under our own
`S_H` conflict check). Rates: `√20=4.472136`, `80^{1/3}=4.308869`,
`√18=4.242641`, `√17=4.123106` — all far below θ(Q_H)=5.216755. Lifted C7
rates from these quotient codes: `(7^k·M)^{1/(3k)}` = 3.15165 (k=2,M=20),
3.11282 (k=3,M=80), etc. — below the corridor lower 3.25884; no Θ(C7)
improvement. Pod L lead reports `α(Q_H²)∈[20,27]` (27 from floor θ(Q_H)²),
`α(Q_H³)∈[80,141]`; only lower witnesses are exact.

---

## 2. Phase-2 audits: what reproduced, what was wrong and corrected

### Pod L — Q_H candidate
* **Verified valid:** α=4, ω=8, all 8 spectra/GL-equivalent structure, exact
  θ(Q_H) (our exact certificate above), Delsarte n=1 LP value (corrected) equals
  θ(Q_H), Q_H^2/Q_H^3 independence lower witnesses (sizes above).
* **Found INVALID and reported to Pod L; Pod L corrected/discarded:**
  - `c7-l-w1/outputs/q2_milp.json` early draft claimed MILP optimum 9 (+vertex 0
    = size 10) but its reported "independent set" had **3 exact conflicts** in
    Q_H²; sparse constraint matrix was malformed (vertex indices used as row
    indices). Corrected file now says `did_not_complete`, no upper bound
    claimed; α(Q_H²) only in [20,27].
  - `c7-l-w1/outputs/q2_delsarte_lp.json` early draft reported n=1 infeasible
    (impossible; b=0 feasible) and reversed allowed/forbidden differences.
    Corrected version gives n=1=θ(Q_H), n=2 not completed.
* **Status of Q_H:** theta-tightness OPEN; standard screens (θ, θ′, Delsarte,
  fractional clique cover 49/8=6.125, complement θ=49/θ≈9.3928, Haemers probes
  with best explicit rank ≥30) give no separation below θ(Q_H). No proof or
  refutation of Θ(Q_H)=θ(Q_H).

### Pod T — sparse Q~ escape tensors / dominance certificates
* **Valid exact certificate verified:** lead `block_ansatz_O7_cert.json` for the
  coordinate-blocking O7 support
  `O=[(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)]` (7 off-diagonal
  triples, P3 and all three 77-family supports): blocks
  `[(0,1,2,5),(3),(4),(6)]`, A=B block indicators, C with rows
  `[0,1/2,0,0,0,0,0]`, `[0,-1,1,0,0,0,0]`, `[0,0,0,0,1,0,0]`,
  `[1,-1/2,0,0,0,0,0]`; **`(A⊗B⊗C)T = D4` exactly over Q** → `Q(T)≥4`
  (hence `Q~(T)≥4>θ`, every admissible H≥4) for this sparse O7 tensor.
* **Original Krawczyk 36×36 claim for O34_allones REFUTED by audit; retracted by
  Pod T:** full symmetric maps-only Jacobian has rank **36 (F357) / 39 (F367,
  F567)** (64×56 SVD); the pivoting loop fixed only 36 equations, leaving 3
  independent equations unconstrained for F367/F567. Independent perturbed
  solves of only the 36 selected equations satisfy selected residual ~1e-14 but
  **full D4 residual up to 0.00615 (F367) / 0.00318 (F567)**; image affine span
  of (M,M,C)→(M⊗M⊗C)T is 40 for all three. Therefore 36-eq Krawczyk does not
  prove Q(T)≥4. Pod T's w5 adopted this finding and `p2_krawczyk.json` is
  marked `retracted:true`.
* **Repaired certificate audited:** Pod T w3 produced `p2_krawczyk40.json` on
  **all 40 distinct symmetric equations** with 40 free variables (16 fixed).
  We verified independently:
  - the 40 distinct rows cover exactly the symmetry orbits (all D4 diagonal
    entries included), rank-40 recomputed at claimed seeds (`357`:40, `367`:40);
  - **our own exact-rational interval Krawczyk check** (exact Fraction intervals,
    no float-interval reliance; `audit_krawczyk40_exact.py`) gives
    **K(X) ⊂ int(X)** for **F357 and F367** (min exact margins ≈2.15e-6 and
    3.37e-6). Hence `(A⊗B⊗C)T=D4` has a real solution in the box for those two
    O34_allones tensors: their `Q(T)≥4` is now certified (computer-assisted,
    exact rational interval verification performed by us).
  - **F567 remains numeric-only**: no rank-40 symmetric point found (last rank
    37); no exact D4 certificate from this route. O34_allones F567 is NOT
    certified here.
* Other Pod T phase-2 results read: 11 coordinate-sealed sparse strata (all-T
  coordinate-projection Q≥4), O7 coordinate-blocking minimal hitting set 7,
  escape support counts/ranks (P3 60 supports, 77-family 31 supports sizes
  31–34, rank-5 tensors), Koszul border-rank lower bounds 7–9, retraction of
  "containment ⇒ generic stratum dominance" (only maps-only rank 64 is a valid
  IFT criterion). None gives `Q(T)=3`, `Q~(T)<θ`, or new H<θ.

### Pod A — G_p / Schatten-p block functional
* Phase-2 searches remain numerical/no sub-theta witness. Independently checked
  `candidate_integer_rank14_d2.json`: valid exact d=2 representation of C7
  (14×14 0/1); our charpoly/Sturm certifier gives `G_p ≤ 7.00553446` at
  p=1/200 — far above θ(C7)=3.31767; not a sub-theta bound.
* Exact clique witness `N_7` (rank7, N²=2N, singular values 2×7) remains best:
  `G_p(C7)≤3.5·2^p >θ` for all p>0; Phase-2 proved Fourier reduction, lower
  bound `L_p(d)=(3d−1+(4d+1)^p)/d` (below witness), similarity-orbit theorem,
  and that `G_p≥n^p` is open/unrefuted (Phase-1 erroneous counterexample stays
  corrected). No `G_p<θ`, no proof `G_p≥H_f`, no Θ bound.

### Pod E — TRMI(1/8) / entropy global minimizers
* No new exact global counterexample inside the stated windows and no all-n
  proof in phase-2 outputs at audit time. Exact prior verified points remain:
  p* (n=3, s=3/5) m=2218112/77998197 with TRMI/EOH margins positive; S62/S65
  exact KKT TRMI holds, EOH fails; n=2 branch exact points EOH holds ≤0.61,
  fails ≥0.62 outside window; certified-global crystals s≥0.70 fail both
  (outside window). Phase-2 w4 K1 SDP/KKT-MILP attempts are partial/numeric;
  no global certification of m_2(3/5) or counterexample inside window.
* RENYI(3/2)/spectral sublemmas remain unproved candidates; conditional bounds
  (TRMI→Θ≤3.3093664483, EOH→3.3165633946) are conditional only.

### Pod S — closures / F_2 / corners
* Phase-2 lead notes prove exact multiplicativity of reflexive homomorphism
  densities `t(F,G^refl)` and exact values: we verified
  `t(K2,C5^refl)=3/5`, `t(K2,(C5²)^refl)=9/25=(3/5)²`, `t(K2,C7^refl)=3/7`,
  `t(K2,(C7²)^refl)=9/49=(3/7)²`. Complement densities are non-multiplicative:
  `t(K2,C5bar)=2/5`, `t(K2,(C5²)bar)=16/25≠(2/5)²` (w5 corrected lead-draft
  values). Positive-exponent reflexive monomials fail validity; negative ones
  fail monotonicity/validity on small witnesses (e.g. f=1/t(K2,·) gives 9/5 on
  K2⊔K1 < α=2; monotone violation 9/5>9/7). No new spectral point below θ.
* F_2: supermultiplicative Fekete closure exists and is ≥Θ (Phase-1 analytic
  proof); H3 with constant C remains open (C≥5/4 exact from C5²); finite
  values θ-tight numerically; no all-n strict bound. Pod S phase-2 corner/
  inertia/ESH work contains no strict Θ bound below θ; K̄₂ forcing and
  asymmetric-corner obstructions are analytic/numeric, not fresh exact
  certificates needing reproduction beyond reflexive values above.

---

## 3. Files created (phase 2)

```
c7-v-w1/
├── README.md                       this file
├── README_phase1_baseline.md, submission_phase1_baseline.md   copied baselines
├── submission.json / submission.md phase-2 report + hashes
├── certificates/, data/            rebuilt/copied exact assets
├── shannon_calib/                  phase-1 modules + quotient.py, fields.solve_field_linear
├── scripts/
│   ├── build_certificates.py, selftest.py, selftest_phase1.py (baseline)
│   ├── selftest_phase2.py          Q_H exact certification selftest
│   ├── audit_phase2_claims.py      Pod L/T/A/S audit
│   ├── audit_krawczyk40_exact.py   exact rational interval Krawczyk40 audit
│   ├── hash_manifest.py, check_hashes.py, run_all.sh
└── outputs/                        captured JSON/text + hashes.json + check_hashes.txt
```

**Honest overall verdict:** no complete proof of Θ(C7) exists in the audited
Phase-2 materials. `Q_H` theta-tightness is open; exact θ(Q_H)=θ³/7, α=4, ω=8
and power lower witnesses are verified, but no proof/refutation of
Θ(Q_H)=θ(Q_H). Sparse Q~: O7 exact Q≥4 verified; O34_allones F357/F367 now
computer-assisted exact via repaired 40-equation Krawczyk (verified by our exact
rational interval audit); F567 numeric-only. No `Q(T)=3`, no `Q~<θ`, no new
`H<θ`, no G_p<θ, no TRMI global counterexample inside window, no F_2/H3
collapse to a strict bound. Two early Pod L outputs (`q2_milp`, `q2_delsarte`)
were invalid and corrected after our audit; Pod T's original 36-eq Krawczyk
claim was invalid and retracted/repaired after our audit. No finite numeric is
promoted to an all-n Θ bound.
