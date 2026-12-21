# c7-v-w1 — Phase-2 submission (exact Q_H verification, sparse Q~ audits, claim corrections)

**Worker:** c7-v-w1 (Pod V, lead c7-pod-v). **Phase:** 2. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-63. **Write scope:** only
`runs/phase2/pod_v_verify/c7-v-w1/` (all other dirs read-only; no git/installs/
pycache/protected).

**Status:** complete snapshot. Selftests `ALL_EXACT_SELFTESTS_PASSED`,
`ALL_PHASE1_SELFTESTS_PASSED`, `ALL_PHASE2_SELFTESTS_PASSED`; audits
`PHASE2_CLAIM_AUDIT_COMPLETE` + `EXACT_RATIONAL_KRAWCZYK40_AUDIT_COMPLETE`;
hashes `HASHES_AND_HYGIENE_OK`. **No complete proof of Θ(C7) found; corridor
unchanged.** Reproduce: `bash scripts/run_all.sh`; full API/results in `README.md`,
raw receipts in `outputs/`.

## 1. Main new exact result: all eight Q_H certified

For the eight independent lines `H=<(1,b,c)>` in Z7³ with
b,c∈{2,3,4,5}, bc≡±1 mod7 (listed in README), `Q_H = Cayley(Z7²,S_H)` with
`S_H = π({−1,0,1}³\{0})`, 49 vertices, 637 edges, degree 26. Independently
verified for **all eight**:

* **α(Q_H)=4** exact (B&B + witness), **ω(Q_H)=8** exact (clique B&B + witness).
* **Exact spectrum in Q(y)**: 11 distinct eigenvalues, 49 characters exact,
  trace 0; `λ_min = −1−3y = −6.405813207414515…` multiplicity 6;
  `λ_max=26`.
* **θ(Q_H) = θ(C7)³/7 = −35+98y−42y² = 5.216754752740542… in Q(y)** — exact
  primal/dual circulant SDP certificates reduced by translation symmetry to an
  11/14-variable LP over Q(y): all 49 Fourier eigenvalues verified ≥0 exactly,
  primal objective = dual objective = θ³/7 for every line. This replaces Pod
  L's numerical SDP by an exact-algebraic certificate.
* Weighted theta of the 49-coset weight-7 block system is exactly
  `7θ(Q_H)=θ(C7)³` (saturates Pod L's universal ceiling).
* **Theta-tightness / capacity remains OPEN.** No proof that
  `Θ(Q_H)=θ(Q_H)`; no strict upper obstruction `<θ(Q_H)` found. Conditional:
  `Θ(Q_H)=θ(Q_H) ⇒ Θ(C7)=θ`; `Θ(C7)<θ ⇒ Θ(Q_H)<θ(Q_H)`.

Power lower witnesses independently verified (own S_H conflict check):
`α(Q_H²)≥20` (`q2_ils`, `q2_witness.txt`; also proven 20 via non-product set),
`qh2_uniform_best` 18, `qh2_search` 16, `α(Q_H³)≥80` (`q3_witness.txt`).
Rates `√20=4.472136`, `80^{1/3}=4.308869` far below θ(Q_H)=5.216755; lifted
C7 rates 3.15165/3.11282 below corridor lower 3.25884 — no Θ(C7) improvement.
Pod L reports `α(Q_H²)∈[20,27]`, `α(Q_H³)∈[80,141]` (upper from floor θ^n).

## 2. Audits and corrections

### Pod T — sparse Q~ / dominance
* **O7 exact certificate verified:** lead `block_ansatz_O7_cert.json` for
  `O=[(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)]` (7 offdiag
  triples; P3 + all 77 supports), blocks `[(0,1,2,5),(3),(4),(6)]`, rational A,B,C;
  independently checked **`(A⊗B⊗C)T = D4` exactly over Q** ⇒ `Q(T)≥4`, so
  `Q~(T)≥4>θ` and every admissible H≥4 for this sparse tensor.
* **Original 36×36 Krawczyk claim for O34_allones REFUTED by audit; retracted
  by Pod T.** Full symmetric maps-only Jacobian ranks 36 (F357) / 39 (F367,
  F567) (64×56); only 36 equations constrained → 3 independent equations
  unconstrained for F367/F567. Perturbed solves of only the 36 selected
  equations: selected residual ~1e-14 but **full D4 residual 0.0023–0.0062
  (F367) and 0.0002–0.0032 (F567)**; image affine span =40 for all three.
* **Repaired 40×40 Krawczyk certificate audited and ACCEPTED for F357/F367:**
  Pod T w3's `p2_krawczyk40.json` uses all 40 distinct symmetric output
  equations (the omitted 24 are exact mode-swap duplicates). We confirmed the
  40 rows cover all symmetry orbits (incl. all 4 D4 diagonal rows), reran the
  rank check at seeds (rank 40 for F357,F367), and **independently verified the
  interval Krawczyk inclusion using our own exact-rational Fraction interval
  arithmetic** (`scripts/audit_krawczyk40_exact.py`): `K(X) ⊂ int(X)` holds
  with min exact margins ≈2.147e-6 (F357) and ≈3.367e-6 (F367). Therefore
  `(A⊗B⊗C)T=D4` has a real solution in the box for those two O34_allones
  tensors ⇒ `Q(T)≥4` certified (computer-assisted exact). **F567 remains
  numeric-only** (no rank-40 symmetric point found; last rank 37); not certified.
* Other Pod T results read (coordinate-sealed strata, O7 minimality,
  escape-support counts, Koszul lower bounds 7–9, retraction of containment-only
  stratum-dominance): no `Q(T)=3`, no `Q~<θ`, no new H<θ.

### Pod L — Q_H
* Valid exact/verified: α=4, ω=8, spectra, exact θ(Q_H) (above), power lower
  witnesses above, Delsarte n=1 LP =θ(Q_H) (corrected).
* **Two early w1 outputs were invalid and corrected after our report:**
  `q2_milp.json` early draft claimed total 10 but its "independent set" had 3
  exact conflicts in Q_H² (malformed sparse constraint matrix; vertex indices
  as row indices). Corrected file: did not complete; no upper bound beyond
  theta; α(Q_H²) only [20,27]. `q2_delsarte_lp.json` early draft reported n=1
  infeasible (impossible) and reversed allowed/forbidden differences;
  corrected n=1 LP =θ(Q_H), n=2 not completed.
* Standard screens (θ, θ′, Delsarte, fractional clique cover 49/8=6.125,
  complement θ≈9.3928, Haemers best explicit rank ≥30) do not separate below
  θ(Q_H). No theta-tightness proof or refutation.

### Pod A — G_p
* No sub-theta witness. Checked `candidate_integer_rank14_d2.json` exactly:
  valid d=2 representation (14×14 0/1), certified `G_p≤7.00553446` at p=1/200
  (>θ). Clique `N_7` remains best: `G_p(C7)≤3.5·2^p>θ` for all p>0.
  Phase-2 Fourier reduction, block-circulant lower bound
  `L_p(d)=(3d−1+(4d+1)^p)/d`, similarity-orbit theorem, and open status of
  `G_p≥n^p` read; no `G_p<θ`, no `G_p≥H_f` proof, no Θ bound.

### Pod E — TRMI/EOH
* No all-n proof and no certified-global counterexample inside the stated
  windows in phase-2 outputs at snapshot. Earlier exact verified points stand:
  p* (n=3,s=3/5) m=2218112/77998197 with TRMI margin +0.02273, EOH +0.000777;
  S62/S65 exact KKT TRMI holds / EOH fails; n=2 branch EOH holds ≤0.61 (outside
  window) fails ≥0.62; certified-global crystals s≥0.70 fail (outside window).
  Phase-2 K1 SDP rational certificate (m_K1=92765173/10^9 < candidate m2) is a
  lower-bound numerical/rational-PSD step, not a global proof of m2; KKT-MILP
  incomplete. Conditional bounds remain conditional only.

### Pod S — closures / F_2 / corners
* Exact reflexive hom-density multiplicativity verified:
  `t(K2,C5^refl)=3/5`, `t(K2,(C5²)^refl)=9/25=(3/5)²`,
  `t(K2,C7^refl)=3/7`, `t(K2,(C7²)^refl)=9/49=(3/7)²`.
  Complement densities non-multiplicative: `t(K2,C5bar)=2/5`,
  `t(K2,(C5²)bar)=16/25≠(2/5)²` (w5 corrected early draft numbers).
* F_2=Fekete sup of rho_2 exists ≥Θ (analytic supermultiplicativity proof read);
  H3 open (C≥5/4 exact from C5²); finite values θ-tight numerically; no all-n
  strict bound. Corner/inertia/ESH/K̄₂ results: no strict Θ(C7) bound below θ;
  no new exact falsifier beyond reflexive values audited.

## 3. Verdict

**No complete proof of Θ(C7) exists in the audited Phase-2 materials; certified
corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.**
Main progress: exact θ(Q_H)=θ³/7 certificate for all eight quotients + α/ω/
spectrum exact; O7 sparse Q~≥4 exact certificate; repaired O34_allones
F357/F367 exact via independent exact-rational Krawczyk verification; F567
numeric-only; Q_H theta-tightness open. Corrections issued and adopted:
Pod L invalid MILP/Delsarte drafts; Pod T invalid 36-eq Krawczyk and then valid
40-eq repair for 2/3 O34 tensors; Phase-1 G_p counterexample correction
remains. Hashes: `outputs/hashes.json` (mirrored in `submission.json`).
