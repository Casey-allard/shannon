# c7-v-w1 — Phase-1 exact calibration/verifier harness and independent reproductions

Pod V worker `c7-v-w1` (lead `c7-pod-v`), phase 1, tree `tree-6be26c8968d658d3`,
shared task-57. **Write scope:** only
`runs/phase1/pod_v_verify/c7-v-w1/`; all other pod dirs and phase 0 are read-only
sources. No git, no installs, no pycache.

Pinned interpreter/environment for every command:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
```

Reproduce everything (about 1 minute, deterministic):

```bash
cd "<campaign_root>/runs/phase1/pod_v_verify/c7-v-w1"
bash scripts/run_all.sh
```

Expected: both selftests PASS, `ALL_PHASE1_SELFTESTS_PASSED`,
`ALL_PHASE0_CRITICAL_FACTS_INDEPENDENTLY_REPRODUCED`,
`PHASE1_CLAIM_AUDIT_COMPLETE`, `HASHES_AND_HYGIENE_OK`.

---

## 1. What was built

Self-contained stdlib-only package `shannon_calib/` (phase-0 exact harness copied
within my own phase-1 scope and extended; phase-0 baseline docs retained in
`README_phase0_baseline.md`). New phase-1 modules:

| module | contents |
| :--- | :--- |
| `simplex.py` | exact rational linear solve; `min_quadratic_simplex_q(W)` global simplex minimisation by exhaustive KKT support enumeration with singular-support count; `phi_t_matrix(G,t)` |
| `entropy.py` | rigorous rational `ln_interval(x,bits)` (atanh series + range reduction); fast outward-rounded `entropy_interval`; exact `m_n(s)=p^T W_s^{⊗n}p`; exact `Wp`/KKT audit on Z₇ⁿ; rational `q(x,y)`; certified `trmi_eoh_margins` for Pod E |
| `schatten.py` | exact `d`-representation/fitting-matrix verifier; exact characteristic polynomial (Faddeev–LeVerrier), square-free multiplicity decomposition, Sturm/isolation of eigenvalues of `M^T M`, rational power brackets → certified upper bound on `G_p`; explicit clique-partition `d=2` witness `N_q²=2N_q` giving `G_p(C_q)≤(q/2)2^p` |
| `psdsignrank.py` | exact PSD sign-rank witness verifier over ℚ / ℚ(√5) / ℚ(2cos(π/7)); integer-factor `X=VV^T` verifier; regular-polygon witnesses `r_+(C5)=r_+(C7)=2`; box-secant calibration |
| `rates.py` | certified `floor(theta^d)` from brackets; cubic conjugate isolation/non-Perron; `W^(1/m)` rate brackets; row-budget `rho·N^(1/L)`; required-row `ceil((theta/rho)^L)`; block-system illustration |
| `interval` additions | exact integer nth-root / rational power brackets `nth_root_fraction`, `rational_power_fraction`, `Interval.pow_rational` |

Existing phase-0 modules (`graphs`, `exact_search`, `fields`, `polynomial`,
`certificates`, `constants`, `lawcheck`, `interval`) remain available with the
same API.

### Quick API examples

```python
import sys
CALIB = "<campaign_root>/runs/phase1/pod_v_verify/c7-v-w1"
sys.path.insert(0, CALIB)
from fractions import Fraction as F
from shannon_calib.simplex import min_quadratic_simplex_q, phi_t_matrix
from shannon_calib.graphs import library
from shannon_calib.entropy import trmi_eoh_margins, kkt_audit, ln_interval
from shannon_calib.schatten import verify_block_representation, certify_schatten_p_upper, clique_block_representation
from shannon_calib.psdsignrank import verify_signrank_integer_factor, box_secant_calibration
from shannon_calib.rates import theta_power_floors, required_rows

# exact global simplex minimum q_t(C7): support enumeration over all 127 supports
r = min_quadratic_simplex_q(phi_t_matrix(library()["C7"], F(3, 5)))
assert r["value"] == F(31, 101)

# certified G_p upper bound from a rational d-representation
N = clique_block_representation(7)          # 14x14 integer, d=2
cert = certify_schatten_p_upper(N, 2, F(1, 50), bits=50)   # ~3.548858...

# exact entropy margins at a rational distribution p: dict {(x0,..,xn-1): Fraction}
marg = trmi_eoh_margins(p, 3, F(3, 5), bits=40)
marg["TRMI_margin"]["certified_positive"], marg["EOH_margin"]["certified_positive"]

# exact floor(theta^d) for d=1..20
floors = theta_power_floors(dmax=20, bits=320)["floors"]
```

`audit_claim(claim)` (phase-0 `lawcheck`) remains the all-n/overclaim detector;
its schema and verdicts are documented in `README_phase0_baseline.md` and
exercised for phase-1 candidates in `selftest_phase1.py`.

---

## 2. Independent reproductions of phase-0 critical facts

`scripts/reproduce_phase0_critical.py` → `outputs/reproduce_phase0_critical.json`
(status `ALL_PHASE0_CRITICAL_FACTS_INDEPENDENTLY_REPRODUCED`):

* **θ(C7)** cubic/bracket re-derived: `t³+7t²−49t+49`, unique root in (3,4),
  bracket `3.31766720739409539273320829807238137146…`; exact field value
  `-1+6y-2y²`, y=2cos(π/7); θ(C7bar) and W32.3 strict order.
* **Conjugates / non-Perron**: roots isolated in (-12,-11), (1,2), (3,4);
  `|σ(θ)|>11>θ`, θ^d irrational for all d.
* **floor(θ^d)** d=1..20 exact:
  `3, 11, 36, 121, 401, 1333, 4424, 14677, 48696, 161557, 535995, 1778254,
  5899655, 19573094, 64937012, 215439395, 714756218, 2371323266, 7867261438,
  26100955285` (first 10 match lead phase-0 table; all 320-bit brackets agree).
* **α/ω**: α(C5)=2, α(C7)=3, α(C7bar)=2, α(C5²)=5, α(C7²)=10, α(C7³) not
  re-run here, α(G27)=6, ω(G27)=3, α(Schlafli)=3=θ; C5² linear code
  `{(t,2t)}` zero-conflict, diagonal **not** independent; C5⁴ keyed-flat code
  size 25 zero-conflict.
* **G27 theta=9 exact** via rational SDP certificates (reloaded from disk and
  re-verified); rank_Q(I−A)=7 (Haemers ⇒ Θ(G27)≤7), spectrum multiplicities
  `{10:1,1:20,−5:6}` from exact matrix identity; `6≤Θ(G27)≤7<9=θ(G27)`.
* **MS-QUAD-47 refutation exact** (own support enumeration + independent set):
  q_{4/7}(C5)=3/7 ⇒ φ=7/3; q(C7)=61/201 ⇒ φ=201/61; q(C7bar)=61/140 ⇒
  φ=140/61; G=C5[Kbar₂] q=1/4 ⇒ φ(G)=4; 20-point independent set in G⊠G
  verified zero-conflict and uniform quadratic value 1/20 ⇒ φ(G⊠G)≥20>16=φ(G)²,
  violation factor ≥5/4. All 1023 supports for G nonsingular.
* **PSD sign-rank/box secant**: r₊(C5)=r₊(C7)=2 via regular-polygon Gram;
  C7² integer factor V (49×10, from phase-0 S-w4 certificate) independently
  verified: Gram exact, rank_Q=10, all non-edges negative integer
  (max −16348207668), min diagonal positive ⇒ r₊(C7²)∈[9,10],
  Φ_box∈[10,11], finite rate upper √11=3.3166247903554<θ; and
  Φ_box(C7²)≥10>9=Φ_box(C7)² (NOT submultiplicative; finite level only).

---

## 3. Phase-1 exact claims audited (read-only sources, own code)

### Pod T — tensor dominance / exact `D4 ≤ T` certificates
(`scripts/audit_phase1_claims.py`, `scripts/audit_pod_t_certificates.py`)

* **Lead `dominance_lift.json`** verified: 64 nonzero rational entries, all 7
  diagonals nonzero, `(A⊗B⊗C)T = D4` exactly over ℚ, maps-only Jacobian rank
  64 mod 1000003 and 1000033 (so rank 64 over ℚ). Support lies in the 77
  families; `verified=True`.
* **w5 `exact_dominance_witness.json`** verified: F567 77-support, 64 nonzero
  integer entries, `(A⊗B⊗C)T = den·D4` exact (`den=529247470752`), rank of
  support→D4 linear map L =64, maps-only Jacobian rank 64 mod both primes.
* **w3/w4 16/16 exact rational `D4` certificates** independently reconstructed
  from definitions and verified: `(A⊗B⊗C)T=D4` exact over ℚ, sound support
  (P3 or a 77 family), diagonals nonzero. Includes `T_w4_rank4_P3` (flattening
  ranks over ℚ exactly `[7,7,4]`), `T_lead_minO_allones`, `T_sparse_edge01`,
  `T_sparse_cycle7`, `T_sparse_p3_extra14`, `T_sparse_random_P3_{8,12,16,20}`,
  `T_sparse_random_77_{S357,S367,S567}_20`, `T_cover`,
  `T_O20_extraheavy_allones_{357,367,567}`.
* Scope: these are exact local/algebraic dominance certificates (Q(T)≥4,
  hence Q~ and every admissible H ≥4>θ) at explicit tensors; the generic
  Zariski-open dominance theorem is a consequence of the Jacobian rank
  (submersion) and is not an all-n Θ bound. `T_w4_rank4` has Q=Q~=4 exactly;
  no `Q~<θ` witness was found by Pod T.

### Pod E — entropy/global-minimizer candidates
(`audit_phase1_claims.py`, `audit_phase1_more.py`)

* **n=1 exact**: independent 127-support KKT enumeration reproduces
  `m_1(3/5)=31/101` and Branch A/B formulas at rational s = 14/25, 29/50, 3/5,
  61/100 (A), 31/50, 7/10, 3/4, 1 (B) (at s=3/4,1 some degenerate supports are
  singular; both formulas still attained; the key window points have 0 singular
  supports).
* **n=3 saved p\*** (`data/n3_pstar_exact_phase0.json`): exact KKT re-solved
  from support S87: all weights >0, `m=2218112/77998197`, on-support residual
  0, exact min off-support slack `1833619/1949954925`, m matches. Certified
  margins at p\*: TRMI `Δ−(1/8)I_q/3 = +0.0227323 >0`; EOH
  `Δ−(9/20)√Λ = +0.00077747 >0`. **Global optimality of p\* is not proved.**
* **Phase-1 w2 n=3 rational points** s=14/25 (support 105) and 29/50 (support
  90): independently solved exact KKT system from support; weights positive,
  m matches reported exactly (`10275643074811834863/373167914485278416875` and
  `7675844290248643371927217033146467643426250/273733537442205704624544818776146809499314843`),
  on-support residual 0, off-support slack equals reported; certified TRMI/EOH
  margins positive (TRMI +0.11822 / +0.04342; EOH +0.05205 / +0.01012).
  Local KKT only; global optimality open.
* **Phase-1 w4 n=2 branches** s=0.61..0.67: exact KKT re-solved; m and
  off-support slack match reported exactly; EOH holds at 0.61 (+0.00152 margin,
  outside claimed window), fails first at 0.62 (−0.00621) and all higher s;
  no counterexample inside the stated EOH window [14/25, 3/5]. Local KKT only.
* **Certified-global crystal (outside window)** at s=7/10,3/4,4/5,17/20,9/10,19/20:
  exact formula weights `m=1/(9+4/(1+s)^2)`, K4 block weight `m/(1+s)^2`,
  nine isolates weight `m` verified exact KKT
  with positive off-support slack; all have EOH ratio ≈0.3019–0.3095<0.45,
  so they refute interval enlargements containing s≥0.70. Global status at
  s≥0.70 is a prior Stage-30 certified claim (cited, not re-derived here).
* **S62/S65 correction verified**: exact rational KKT from supports (62/65)
  confirms TRMI(1/8) HOLDS at S62/S65 (margins +0.0025213 / +0.013328) while
  EOH(9/20,1/2) FAILS (margins −0.044896 / −0.038357); these are strict-local
  KKT points, not global. Corrects phase-0 "both fail" wording.
* Conditional Theta values (3.309366 TRMI etc.) are conditional only; no
  all-n proof of TRMI/EOH was supplied.

### Pod L — systematic linear codes / finite arithmetic
(`audit_phase1_more.py`)

* **w2 systematic box-avoiding witnesses exact**: `(m,L,n)=(4,6,10)` with
  B 6×4 and `(5,7,12)` with B 7×5; exhaustively checked every nonzero
  u∈{−1,0,1}^L (728 and 2186 vectors): `uB mod 7 ∉ {−1,0,1}^m`, 0 bad;
  hence |H|=7^L (117649 / 823543) box-avoiding linear codes; rates
  7^{3/5}=3.214096 (known) and 7^{7/12}=3.111529. `D_7(5)` remains open
  {12,13}; row-type set-cover reduction flagged invalid by w2 — not used here.
* VBP/L* remain conditional; no θ-tight block system was supplied.
* No all-n lower-bound improvement above the corridor was verified.

### Pod A — G_p / box-secant finite certificates
(`audit_phase1_claims.py`, `audit_phase1_more.py`, `selftest_phase1.py`)

* **G_p clique witness exact**: N_q is valid d=2 representation, N_q²=2N_q,
  trace 2q, rank q, singular values 2 (q times)/0 (q times) ⇒
  `G_p(C_q) ≤ (q/2)2^p` for all p>0. C7 p=1/50 bound 3.548858>θ; C5 p=1/50
  2.533959. General charpoly+Sturm certifier reproduces the same certified
  interval from the 14×14 matrix (eigenvalues of N^T N: 4 mult 7, 0 mult 7).
  **No strict sub-θ G_p witness**: best certified upper remains 3.5·2^p>3.5>θ.
* **Pod A w4 first-draft correction counterexample was arithmetically wrong**
  (found by our independent exact check; **Pod A corrected all its docs after
  our report** — final Pod A README/submission/PHASE1_RESULTS now state
  `G_p≥n^p` is open/unrefuted, matching this audit): the proposed example `U`=n stacked d×d unitaries, `M=UU^*`
  has nonzero singular values `n` with multiplicity `d`, giving
  `‖M‖_p^p/d = n^p`, **not** `n^{p/2}`. For n=3,d=2,p=1/2 our certifier gives
  √3=1.73205=n^p, not 3^{1/4}=1.31607. More generally any rank-d
  d-representation (M=UV^*, diagonal blocks I_d) gives V^*U=nI_d, so all
  nonzero singular values are n and the value is n^p. Thus the phase-0 line
  `G_p≥n^p` is **not** refuted by this example; its truth for rank>d remains
  open (no counterexample verified). Recommend the ledger not cite w4's
  claimed counterexample.
* **Box secant / sign-rank** (as above): r₊(C5)=r₊(C7)=2; r₊(C7²)∈[9,10] from
  exact integer Gram factor + α=10; Φ_box(C7²)∈[10,11]; √11<θ finite-level
  only; Φ_box not submultiplicative. Pod A w1 finite claims: explicit clique
  covers of C7² (14 boxes of 4-cliques) and C7³ (49 boxes of 8-cliques)
  independently verified to cover all vertices and every box is a clique;
  LP lower bounds (14,49) not re-solved; new rank-146 integer strict Gram for
  C7⁴ is finite-level only and not independently re-verified here (rate
  147^{1/4}=3.482>θ; no Θ improvement).

### Pod S — closure theory / F_2 / rho₂
(`audit_phase1_more.py`)

* Pod S lead's product-moment proof that level-2 Lasserre `rho_2` is
  **supermultiplicative** (`rho_2(G⊠H)≥rho_2(G)rho_2(H)`) was read; it is an
  analytic PSD-Gram proof (zero-row extension + product Gram vectors), yielding
  Fekete existence `F_2=sup_n rho_2(C7^n)^{1/n}≥Θ` without H3. H3
  (submultiplicativity up to C) is the opposite inequality; C5² forces
  C≥5/4.
* Exact squeeze: α(C5²)=5=θ(C5²) ⇒ rho_2(C5²)=5 for any α≤rho≤θ;
  exact supermultiplicativity strict: 5>4=2².
* Pod S phase-1 SDP values (rho₂(C5²)=5.000000027 by SCS, CLARABEL basics,
  VSC roots, etc.) are **numeric solver outputs only**, not exact
  certificates; Pod S w4 itself labels VSC as finite-level/numeric and proves
  fixed-level closures are θ-tight. No strict all-n bound below θ.
* rho_2(C7)=3 etc. are numerical/alpha-matching; no exact rational primal/dual
  certificate supplied, so not promoted.

---

## 4. Files created (phase 1)

```
c7-v-w1/
├── README.md                          this file
├── README_phase0_baseline.md          phase-0 API baseline (copied)
├── submission.json / submission.md    phase-1 report + hashes
├── certificates/                      theta certificates (rebuilt here)
├── data/
│   ├── n3_pstar_exact_phase0.json     read-only snapshot (provenance in PROVENANCE.json)
│   ├── signrank_r10_integer_certificate_phase0.json   read-only snapshot
│   └── PROVENANCE.json
├── shannon_calib/                     phase-0 modules + new modules listed in §1
├── scripts/
│   ├── build_certificates.py          rebuild theta certificates
│   ├── selftest.py                    phase-0 baseline selftest (re-run in phase 1)
│   ├── selftest_phase1.py             new-module selftest (G_p, signrank, entropy, rates)
│   ├── reproduce_phase0_critical.py   independent phase-0 critical reproductions
│   ├── audit_phase1_claims.py         Pod T/E/S audits
│   ├── audit_pod_t_certificates.py    all 16 D4 certs + lead dominance
│   ├── audit_phase1_more.py           Pod L codes, E crystal/S62/S65/n1, A G_p correction & clique covers, S squeeze
│   ├── hash_manifest.py / check_hashes.py
│   └── run_all.sh                     one-command repro
└── outputs/                           captured JSON/text + hashes.json + check_hashes.txt
```

**Honest overall verdict:** no complete proof of Θ(C7) (strict branch, equality
branch, or collapse) exists in the materials audited; certified corridor
unchanged. Finite SDP/MILP/numerical values were never promoted; exact
finite-level certificates and local KKT/dominance statements are recorded with
their scope. The only erroneous claim found was the first-draft Pod A w4
`G_p` counterexample arithmetic (see §3), which Pod A corrected after our
audit; all other exact claims audited reproduced (or, for large finite
rank/clique-cover lower-bound LP receipts, were explicitly marked not
re-solved).
