# c7-v-w1 — Phase-1 submission (calibration/verifier harness + independent reproductions)

**Worker:** c7-v-w1 (Pod V, lead c7-pod-v). **Phase:** 1. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-57. **Write scope:** only
`runs/phase1/pod_v_verify/c7-v-w1/` (phase 0 and other pods read-only; no
git/installs/pycache).

**Status:** complete snapshot. Selftests: `ALL_EXACT_SELFTESTS_PASSED` +
`ALL_PHASE1_SELFTESTS_PASSED`; phase-0 reproduction:
`ALL_PHASE0_CRITICAL_FACTS_INDEPENDENTLY_REPRODUCED`; phase-1 claim audits:
`PHASE1_CLAIM_AUDIT_COMPLETE` + `PHASE1_ADDITIONAL_AUDITS_COMPLETE`; hash/hygiene:
`HASHES_AND_HYGIENE_OK`. **No complete proof of Θ(C7) was found in the audited
Phase-1 materials; certified corridor unchanged.**

Reproduce: `bash scripts/run_all.sh` (pinned interpreter documented in README).
Artifacts: `README.md` (full API + results), `shannon_calib/` (extended
stdlib-only package), `scripts/` (build, two selftests, four audit/repro
drivers, hash tools), `certificates/`, `data/` (read-only snapshots with SHA),
`outputs/` (captured JSON/text + `hashes.json`).

## 1. Harness extensions (phase-1 candidate classes)

* **`simplex.py`** — exact rational linear solve; global simplex quadratic
  minimisation by exhaustive KKT support enumeration (with singular count).
* **`entropy.py`** — rigorous rational `ln_interval`, fast outward-rounded
  entropy intervals, exact `m_n(s)=p^T W_s^{⊗n}p`, exact KKT/off-support audit
  on Z₇ⁿ, TRMI/EOH margin intervals.
* **`schatten.py`** — exact block/fitting-matrix verification; certified
  Schatten-p upper bounds from rational matrices via exact characteristic
  polynomial of MᵀM, square-free decomposition, Sturm root isolation and
  rational power brackets; explicit clique-partition witness.
* **`psdsignrank.py`** — exact PSD sign-rank witnesses over ℚ/ℚ(√5)/ℚ(y);
  integer-factor Gram verification; regular-polygon and C7² box-secant facts.
* **`rates.py`** — exact floor(θ^d) brackets, cubic conjugate/non-Perron facts,
  block-system `W^(1/m)` rate brackets, row-budget `ρ·N^(1/L)` and required-row
  arithmetic.
* **`interval` additions** — exact rational nth-root / rational-power brackets.
* All-n/overclaim detection (`lawcheck.audit_claim`) retained and exercised on
  phase-1 finite-level claims (G_p clique bound, √11 box-secant beat, C7² α
  lower witness).

## 2. Exact reproductions (phase 0 critical facts)

* θ(C7) cubic `t³+7t²−49t+49`, unique root in (3,4); 256-bit rational bracket
  `3.31766720739409539273320829807238137146…`; exact field `-1+6y−2y²`;
  θ(C7bar) bracket and W32.3 strict order.
* Conjugate roots isolated; |σ(θ)|>11>θ ⇒ not Perron; θ^d irrational ∀d.
* **floor(θ^d), d=1..20:** 3, 11, 36, 121, 401, 1333, 4424, 14677, 48696,
  161557, 535995, 1778254, 5899655, 19573094, 64937012, 215439395, 714756218,
  2371323266, 7867261438, 26100955285 (first 10 match lead phase-0 table).
* α(C5)=2, α(C7)=3, α(C7²)=10 exact; C5² linear code {(t,2t)} zero-conflict
  (diagonal not independent); C5⁴ keyed-flat 25-code zero-conflict; α(G27)=6,
  ω(G27)=3, Schläfli α=3.
* G27 = SRG(27,10,1,5): θ(G27)=9 exact rational primal/dual/orthonormal
  certificates re-verified; rank_Q(I−A)=7 ⇒ 6≤Θ(G27)≤7<9=θ(G27).
* **MS-QUAD-47 refutation** independently reproduced: q(C5)=3/7, q(C7)=61/201,
  q(C7bar)=61/140, q(C5[Kbar₂])=1/4; independent 20-point set in G⊠G zero
  conflict, uniform value 1/20 ⇒ φ(G⊠G)≥20>16=φ(G)², violation ≥5/4.
* **Box-secant:** r₊(C5)=r₊(C7)=2 exact; C7² integer factor V (49×10) verified
  ⇒ r₊(C7²)∈[9,10], Φ_box∈[10,11], finite upper √11=3.3166247903554<θ;
  Φ_box(C7²)≥10>9=Φ_box(C7)² ⇒ not submultiplicative (finite-level only).

## 3. Phase-1 exact claims independently audited

**Pod T (tensor dominance / D4 certificates): all verified.**
* Lead `dominance_lift.json`: 64 nonzero rational entries, diagonals nonzero,
  `(A⊗B⊗C)T=D4` exact over ℚ, maps-only Jacobian rank 64 mod 1000003 & 1000033.
* w5 `exact_dominance_witness.json`: F567 77-support, integer T, exact
  `(A⊗B⊗C)T=den·D4`; rank of support→D4 map L=64; maps-only Jacobian rank 64
  mod two primes.
* w3/w4 **16/16** exact rational D4 certificates independently reconstructed
  & verified; T_w4_rank4 flattening ranks over ℚ `[7,7,4]`.
* Scope: exact local algebraic dominance / generic Jacobian submersion; no
  all-n Θ bound; no Q~<θ witness.

**Pod E (entropy/global minimizers): exact points verified; global optimality
not promoted.**
* n=1 exact 127-support KKT enumeration gives m₁(3/5)=31/101 and reproduces
  Branch A/B formulas at rational s=14/25,29/50,3/5,61/100 (A) and
  31/50,7/10,3/4,1 (B); window points have 0 singular supports.
* n=3 saved p\* exact KKT re-solved from S87: weights>0, m=2218112/77998197,
  residual 0, min off-slack 1833619/1949954925; certified TRMI margin
  +0.0227323, EOH margin +0.00077747. Global optimality open.
* Phase-1 w2 n=3 rational points s=14/25 (S105), 29/50 (S90): exact KKT solved
  from support, m matches exactly, off-slack matches; TRMI/EOH margins
  certified positive (+0.11822/+0.04342; +0.05205/+0.01012). Local KKT only.
* w4 n=2 branches s=.61-.67: exact KKT, m & off-slack match; EOH holds at
  .61 (outside window), fails first at .62; no counterexample inside stated
  window. Local KKT only.
* Crystal exact KKT at s=7/10,3/4,4/5,17/20,9/10,19/20: EOH ratio
  0.3019–0.3095<0.45; refutes interval enlargements containing s≥0.70
  (global status at s≥0.70 cited from prior Stage-30, not re-derived).
* **Correction verified:** exact rational KKT at S62/S65 gives TRMI(1/8)
  margin +0.0025213 / +0.013328 >0 (holds) and EOH margin −0.044896 /
  −0.038357 <0 (fails); strict-local only. Corrects "both fail" phase-0 wording.

**Pod L:** w2 systematic box-avoiding linear-code witnesses verified
exhaustively: (m,L,n)=(4,6,10) all 728 nonzero u∈{−1,0,1}⁶, and (5,7,12) all
2186 nonzero u, have uB mod7 ∉ {−1,0,1}^m (0 bad); sizes 7^L, rates
7^{3/5}=3.214096 and 7^{7/12}=3.111529. D₇(5) open {12,13}; row-type
set-cover reduction invalid (w2) not used. No VBP/L* θ-tight system.

**Pod A:** G_p clique d=2 witness exact (`N²=2N`, rank q, singular values
2×q,0×q) ⇒ G_p(C_q)≤(q/2)2^p; C7 p=1/50 3.548858>θ; general charpoly/Sturm
certifier reproduces same interval; no strict sub-θ G_p witness. Explicit
clique covers C7² (14 4-cliques) and C7³ (49 8-cliques) verified complete;
LP lower bounds not re-solved. Rank-146 C7⁴ Gram is finite-level only, not
re-verified here; rate 147^{1/4}=3.482>θ.
* **ERRONEOUS FIRST-DRAFT CLAIM FOUND AND CORRECTED BY POD A:** Pod A w4's
  original explicit counterexample to G_p≥n^p (`U`=n stacked d×d unitaries,
  M=UU*) was wrong: nonzero singular values are n
  with multiplicity d, so value = n^p, **not n^{p/2}**. Exact check n=3,d=2,
  p=1/2 gives √3=n^p=1.73205, not 3^{1/4}=1.31607. In fact every rank-d
  d-representation (M=UV*, diag I_d) has V*U=nI_d ⇒ singular values n×d ⇒
  value n^p. Phase-0 line G_p≥n^p is not refuted by this example; general
  rank>d truth open. After our report Pod A revised its README, submission and
  PHASE1_RESULTS to state this correction; final Pod A docs agree.

**Pod S:** product-moment proof that rho₂ is supermultiplicative read
(analytic PSD Gram argument; F₂=Fekete sup exists ≥Θ without H3); exact
C5² squeeze: α=θ=5 ⇒ rho₂(C5²)=5>4=rho₂(C5)² (H3 constant ≥5/4). Pod S
SDP/VSC values are numerical solver outputs only (not promoted); fixed-level
closures are θ-tight (w4 analytic proof). No strict all-n bound below θ.

## 4. Verdict

No complete proof (strict upper, matching lower, or collapse) in the audited
Phase-1 materials; no claim of Θ(C7) below θ; corridor unchanged
(3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954). Exact finite-level
certificates (T dominance, G_p clique witness, PSD box finite n=2, entropy
exact KKT points, systematic codes) are recorded with their scope; the first-draft Pod A w4 G_p counterexample arithmetic was
found erroneous and has been corrected by Pod A.
SHA-256 manifest: `outputs/hashes.json`; digest mirrored in `submission.json`.
