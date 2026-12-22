# Program Plan — Chunked Dual-Frontier First-Principles Roadmap

## Dual-Frontier Objective
Break the pincer trapping $\Theta(C_7) \in [3.25884075,\; 3.31766721)$ by building genuinely new axioms and mechanisms on **both** unclosed frontiers in small, fully verified chunks:
- **Program Alpha (Species 1):** Certify a global-in-$d$ obstruction on $P_d(\vartheta - \varepsilon)$ past the $d=5$ spectral sign-flip ($4^{d-1}\cdot 0.1981 > 2^d$), beating the $(3/7)^d$ local-conditioning decay while preserving exact $C_5$ / nonlinear $C_5^{\boxtimes 4}$ null-separation.
- **Program Beta (Species 2):** Construct a $\otimes$-closed, PSD-incomparable dual corner $C(G) \subseteq \operatorname{STAB}(G)^\circ$ in Vrana's cone hitting `W32.3` (`3.25884 < φ(C_7) < 3.31767`, `φ(C̄_7) ∈ (7/φ(C_7), 2.23607]`), clearing `H_8 = 3.301694` and all Gate v9+ co-homomorphisms.

---

## Program Alpha — Chunked Roadmap (Species 1)

| Chunk | Micro-Problem | Concrete Deliverable | Exit Criterion |
|---|---|---|---|
| **A-1 (Active)** | Re-audit Bucket 41 (`w3+w5` float64 base caveat) & Bucket 44 (coupled $\vartheta_3^{S_3}$ vs. $F_{\text{del}}$ gap); extract exact $P_4(3.30)$ saturating pseudo-moment $M^*$ (`cl=True`, Ruiz-certified) and diff against `d=4 M=108` and `C_5^4` nonlinear keyed-flat. | `chunk1/alpha_audit/{script.py,results.json,REPORT.md}`, `chunk1/alpha_anatomy/{script.py,results.json,REPORT.md}` | Exact verdict on `w3+w5` feasibility + coupled $\vartheta_3^{S_3}$ liftability; explicit list of $\{0,1\}$ global Boolean inequalities violated by $M^*$ and satisfied by real codes. |
| **A-2** | Run exact symmetry-reduced $d=5$ `cl=True` 3-point Terwilliger across the $w(\chi)>2^d$ sign-flip; formalize 2–3 brand-new global-in-$d$ axioms extracted directly from $M^*$'s defects (coupling $x\ge 0$, $y=\mathbf{1}_{\{0,1\}^d}*x\le 1$, and $B_0=0$ globally across $d$ coordinates). | `chunk2/alpha_d5_terwilliger/`, `chunk2/alpha_new_axioms/` | Verified $d=5$ numbers; exact axioms pass `C_5^2, C_5^4` (lin & nonlin) $=0$ and strictly cut $M^*$ below `(1, 0)`. |
| **A-3** | Stress-test surviving axioms on $d=2..8$ records (`10, 33, 108, 367, 1119, 3686, 12143`) and anti-Bohr / linear-subspace counterexamples (`R1, R2`). | `chunk3/alpha_scaling/` | Non-decaying margin beating $(3/7)^d$ through $d=8$ with zero counterexample violations. |
| **A-4** | Uniform-in-$d$ proof & pure-kernel Lean 4 formalization (`Init`-only staging first, then `ShannonC7/` only with explicit authorization). | `chunk4/alpha_proof/`, `chunk4/lean/` | Zero-`sorry` all-$d$ proof certifying $\Theta(C_7) \le \vartheta(C_7) - \varepsilon$. |

---

## Program Beta — Chunked Roadmap (Species 2)

| Chunk | Micro-Problem | Concrete Deliverable | Exit Criterion |
|---|---|---|---|
| **B-1 (Active)** | Solve the bare-axiom multi-graph polytope on $\mathcal{P}_{\min} = \{K_2, P_3, C_4, P_6, C_5, C_7, \overline{C_7}, C_9, \overline{C_9}, C_{13}, \mathrm{Pet}, \overline{\mathrm{Pet}}, H_8, \overline{H_8}, G_{27}\}$; solve the inverse PSD-incomparable generator problem $W \in \mathbb{S}^7 \setminus \mathcal{PSD}_7$; re-audit numerical/non-self-polar closures in Buckets 30, 32, 38, 43. | `chunk1/beta_inverse_cone/{script.py,results.json,REPORT.md}`, `chunk1/beta_audit_nonmatrix/{script.py,results.json,REPORT.md}` | Exact surviving radius polytope; explicit generator test of $\mathcal{K}(W)$ or exact obstruction theorem; verdict on every re-audited numerical bucket. |
| **B-2** | Invent & axiomatize 2–3 brand-new $\otimes$-closed mechanisms satisfying B-1's exact generator/non-self-polar constraints (e.g., multi-generator semigroup cones, asymmetric dual pairs $C(\overline{G}) \subsetneq C(G)^\circ$, or non-matrix hypergraph/algebraic corners escaping diagonal-slice locks). | `chunk2/beta_new_cones/`, `chunk2/beta_nonmatrix/` | Exact mathematical definition + proof of Validity ($\subseteq \operatorname{STAB}^\circ$) and candidate $\otimes$-closure proof. |
| **B-3** | Full Gate v9+ adversarial gauntlet: `C_5`, `C_5^2`, `C_7`, `Cbar_7`, `C_7^2`, `C_7 ⊠ Cbar_7`, `C_7^3`, `P_6=3`, `K_2 ⊠ C_7`, `Cbar_7 ⊔ K_1`, `C_7 <= C_9`, `H_8=3.301694`, `C_{13}^2 >= 39`, `C_{25}..C_{81}`, `G_{27}`. | `chunk3/beta_gauntlet/` | All checks pass with dual-certified `CLARABEL` + Ruiz receipts (no blind spots). |
| **B-4** | All-graph $\otimes$-closure & co-homomorphism proof + pure-kernel Lean 4 formalization. | `chunk4/beta_proof/`, `chunk4/lean/` | Zero-`sorry` all-graph theorem giving $\phi(C_7) < 3.317667$. |

---

## Historical Re-Audit Matrix (Not Assuming Prior History Is Error-Free)

| Bucket(s) | Prior Status | Trust Level | Re-Audit Action |
|---|---|---|---|
| **1–2, 4, 7, 11, 16, 24** | Fractional clique / Haemers / $\mathcal{H}_f^{\mathbb{F}}=7/2$ / polymatroids / CLP | **Proved Algebraic** | Accepted as structural laws unless breaking core hypotheses (e.g., non-submodular, non-fitting). |
| **3, 29, 39** | Lovász $\vartheta$ / CB & $\gamma_2$ / Universal Positive-Map Factorization | **Proved Algebraic** | Accepted; note **Cycle-29 computed $\|M\|_{\mathrm{op}}$ not $\gamma_2(M)$** (corrected in Bucket 29). Check only non-positive-map, $k\ge 3$ non-$\ell_2$ mechanisms. |
| **27, 44** | Fixed-$k$ Terwilliger $\to \vartheta$ | **PROOF GAP (`F_del` fails on 2/11 circulants!)** | **Chunk 1 (`Alpha-Audit` Task A2):** test explicit coupled $S_3$ pseudo-moment lift on $C_7^{2,3,4}$ vs. non-trivial $H_d$-isotypic block growth! |
| **41** | `w3+w5` all-$d\ge 4$ collapse to $M=\vartheta^d$ | **FLOAT64 CAVEAT** | **Chunk 1 (`Alpha-Audit` Task A1):** high-precision / exact residual & $\mathbb{Q}(\rho)$ feasibility audit of `s_4` (and `s_5`). |
| **30 (cyclic 4-tensors)** | `31/31` cyclic 4-tensors semistable at $F=n$ | **NUMERICAL-ONLY** | **Chunk 1 (`Beta-Audit-NonMatrix` Task B3.1):** test non-cyclic / asymmetric 4-tensors & verify diagonal-slice floor rigorously. |
| **32 (`SAGE-3` / AGE)** | `SAGE-3` `C7=3.80` fails Gate 1 | **PARTIAL / NUMERICAL** | **Chunk 1 (`Beta-Audit-NonMatrix` Task B3.2):** test asymmetric/conditional AGE/SONC variants. |
| **38 (`S_{+,k}` incomparable)** | $S_{+,3}\cap N_n\cap M_7(3)$ killed (`C_5=19/9`) | **TESTED AT $k=3$ ONLY** | **Chunk 1 (`Beta-Audit-NonMatrix` Task B3.3):** test $k=4, 5$ and factor-width / hyperbolic-cut incomparable intersections. |
| **43 (non-self-polar duals)** | `R(C_7) >= (1+delta)^{-2}`, `H_8=3.301694` | **OPEN DESIGN SPACE** | **Chunk 1 (`Beta-Audit-NonMatrix` Task B3.4 & `Beta-InverseCone` B1–B2):** map exact non-self-polar corner polytope + inverse PSD-incomparable generator! |
