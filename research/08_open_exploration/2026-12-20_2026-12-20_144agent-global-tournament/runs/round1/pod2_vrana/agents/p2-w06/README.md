# p2-w06 — Homomorphism-count / flag-density / quantum-homomorphism invariants (subteam `hom_invariants`)

**Assignment.** Search homomorphism-count, flag-density and quantum/looped-homomorphism
multiplicative graph invariants as asymmetric upper bounds for $\Theta(C_7)$.

**Bottom line.** No valid survivor was found. Every quantitative candidate was either
killed by the shared gate v6 or — in one important case — **passes the full v6 gate but is
refuted by a direct validity witness $C_6$** ($\alpha(C_6)=3$). A single real-exponent
linear program proves that $C_6$ alone kills the entire monomial family
$\varphi(G)=n\prod_{T}\bigl(\hom(T,G^\circ)/n\bigr)^{b_T}$ over connected $T$ with
$|T|\le5$ (even with arbitrary real exponents and the full v6 gate inequalities).
Adding complement looped densities $\hom(T,\overline G^\circ)$ extends the LP feasible
region through all graphs $\le6$ vertices, but the resulting monomial fails validity on
an explicit 9-vertex graph.

All files here were produced read-only outside this directory; only this directory was
written. No agent spawning, no commit/push.

---

## 1. Key structural fact: which hom counts are multiplicative?

With $N_G=I+A_G$ (loop at every vertex), the strong product satisfies
$N_{G\boxtimes H}=N_G\otimes N_H$, hence for every graph $T$
$$\hom(T,(G\boxtimes H)^\circ)=\hom(T,G^\circ)\,\hom(T,H^\circ),$$
so the looped homomorphism density $q_T(G)=\hom(T,G^\circ)/n(G)$ and every monomial
$\varphi(G)=n(G)^a\prod_T q_T(G)^{b_T}$ are **exactly** strong-product multiplicative.
Exact integer checks on all 15 (T, product) pairs in `output.json`
(`looped_hom_multiplicativity_checks`) confirm equality on $C_5^{\boxtimes2}$,
$C_7^{\boxtimes2}$, $C_7\boxtimes\overline{C_7}$.

Ordinary hom counts are **not** multiplicative (`ordinary_hom_nonmultiplicativity`):
e.g. $\hom(K_2,C_5^{\boxtimes2})=200\neq100=\hom(K_2,C_5)^2$;
$\hom(K_2,C_7^{\boxtimes2})=392\neq196$;
$\hom(P_3,C_5^{\boxtimes2})=600\neq0$; $\hom(K_3,C_5^{\boxtimes2})=600\neq0$.
Complement looped densities $q_T(\overline G)=\hom(T,\overline G^\circ)/n$ are computed
exactly from ordinary hom counts via
$\hom(T,\overline G^\circ)=\sum_{S\subseteq E(T)}(-1)^{|S|}\hom(S,G)$; they are not
multiplicative in $G$.

Odd-cycle vs clique counts **do** distinguish $E=C_7$ from $\overline E=\overline{C_7}$:
$\hom(K_3,C_7)=0$ vs $\hom(K_3,\overline{C_7})=42$; $\hom(C_5,C_7)=0$ vs
$\hom(C_5,\overline{C_7})=910$. This asymmetry is real but the counts are not
submultiplicative (killed below).

---

## 2. Candidates and final gate v6 results

All verifier runs use `checks/verify_candidate.py` at `GATE_VERSION = 2026-12-20-v6`
(evaluators emit all 14 keys `Kbar_2,Kbar_3,Kbar_4,P3,C4,P6,C9,Pet,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7`).

| Candidate | Formula | v6 gate | Key numbers | Kill witness |
|---|---|---|---|---|
| `P2-W06-LOOPED-HOM-MONOMIAL-01` | $n\prod_T q_T(G)^{b_T}$ (LP with old 9-key gate + validity $\le5$) | **FAIL** | $C_5=2.433625$, $C_7=3.278506$, $\overline C_7=4.668051$ | gate: `Pet` $2.871969<4$, `Cbar7_le_C5`; validity: $C_6$ $\varphi=2.810148<3$ |
| `P2-W06-LOOPED-HOM-MONOMIAL-V5-02` | same family, LP under v5 | **FAIL** | $C_5=2.279600$, $C_7=3.316594$, $\overline C_7=3.137860$ | `gate0.monotonicity.Cbar7_le_C5` fails; also $\varphi(C_6)=2.842795<3$ |
| `P2-W06-LOOPED-HOM-MONOMIAL-V6-03` | same family, first LP under v6 (monotonicity row mis-signed during search) | **FAIL** | $C_5=2.256522$, $C_7=3.283018$, $\overline C_7=2.955157$ | `gate0.monotonicity.Cbar7_le_C5` fails |
| **`P2-W06-LOOPED-HOM-MONOMIAL-V6-04`** | same family, v6 LP with correct monotonicity rows | **PASS (exit 0)** | see below | **validity kill: $\varphi(C_6)=2.8349749891<3=\alpha(C_6)$** |
| `P2-W06-TURAN-CLIQUE-BOUND-02` | $\varphi(G)=\min(n,x_G)$, $C(x_G,4)=i_4(G)=\hom(K_4,\overline G)/24$ | **FAIL** | $C_5=C_7=\overline C_7=3$; $C_7^2$ bound $=36.660623$ | `gate0.known_lower_bound.C7` ($3<3.25884$); submultiplicativity excesses $C_5^2:+3.396222$, $C_7^2:+27.660623$, $C_7\boxtimes\overline C_7:+18.597512$ |

### v6-passing candidate `P2-W06-LOOPED-HOM-MONOMIAL-V6-04` (killed)

Exact values (`output.json`; all rational, rendered as float):

| key | value | key | value |
|---|---:|---|---:|
| Kbar_2 | 2 | P3 | 6.551984749375764 |
| Kbar_3 | 3 | C4 | 2.0815401022567985 |
| Kbar_4 | 4 | P6 | 5.958862592491297 |
| C5 | 2.6514599177436935 | C7 | **3.3074708206644825** |
| Cbar7 | 2.5766168112309153 | C9 | 4.2524624837114775 |
| Pet | 6.038461293756115 | C5_sq | 7.030239695401394 |
| C7_sq | 10.939363229546984 | C7_x_Cbar7 | 8.522084919179816 |

Margins: $\vartheta(C_7)-\varphi(C_7)=0.0101963867$ (safe, far above $10^{-6}$);
$\varphi(C_5)-\sqrt5=0.4153919402$; $\varphi(\overline C_7)-\vartheta(\overline C_7)=0.4667005471$;
monotonicity $\overline C_7\le C_5\le C_7$ holds; all submultiplicativity checks hold
with equality. **But** for the 6-cycle:
$$\alpha(C_6)=3,\qquad \varphi(C_6)=\frac{37837139753802046252294586250}{13346551521171244873049750417}=2.834974989140985,$$
a validity deficit of $-0.165025$. The candidate is retained as a kill record; it must
not enter the candidate pool. It shows that the v6 gate (even with all 14 keys and both
monotonicity checks) is not a validity certificate for multiplicative hom-count
functionals.

### Universal C6 obstruction for the looped-monomial family

`script.py` solves the LP over real exponents $b_T$ ($T$ connected, $|T|\le5$) for
$\varphi(G)=n\prod_T q_T(G)^{b_T}$ subject to all v6 gate inequalities, validity on all
52 unlabeled graphs with $\le5$ vertices, and validity on $C_6$:
**infeasible** (HiGHS status 2). Thus no real-exponent looped-hom monomial over
connected $T\le5$ can be both v6-gate-passing and valid on $C_6$. Previously, imposing
validity on all 208 unlabeled graphs $\le6$ vertices also gave an infeasible LP whose
minimal infeasible subset of validity rows was the single graph $C_6$ (deletion filter).

---

## 3. Broader families and other kills

* **Ordinary hom / flag densities.** Ordinary $\hom(H,G)/n^{|H|}$ for connected
  $H\le5$ are not multiplicative (witnesses in §1), so monomials built from them have no
  exact multiplicativity; the valid clique/independent-set flag bound (Turán candidate)
  fails submultiplicativity already on $C_5^2,C_7^2,C_7\boxtimes\overline C_7$.
* **Motzkin–Straus normalization** $\Psi_T(G)=(\min_\mu t(T,G^\circ;\mu))^{-1/(|T|-1)}$
  for $T=P_3$ (prior art in `CYCLE14_FRONTIER_REPORT.md`) is valid ($\ge\alpha$) but
  supermultiplicative: $\Psi_{P_3}(C_5)=2$, $\Psi_{P_3}(C_5^2)=5>4=2^2$; also
  $C_5=2<\sqrt5$, $\overline C_7=2<2.109916$. Retained as a kill.
* **Complement looped densities.** Allowing both $q_T(G)$ and $q_T(\overline G)$ in a
  real-exponent monomial LP under v6 gates plus validity on every graph $\le6$ vertices
  is feasible (exponents saved in `broad_lp_solution_n6.json`), but the solution is
  **invalid** on an explicit 9-vertex graph (masks
  `(414,189,371,451,231,278,412,347,237)`, $\alpha=3$):
  $\varphi=2.9119232132<3$ (deficit $-0.088077$). Hence this broader family is also
  killed as a source of valid upper bounds (on the tested witness).
* **Quantum homomorphisms.** The quantum independence number $\alpha_q$ / projective
  packing is a lower-bound-type quantity and is not known to be strong-product
  multiplicative; prior-art audit in `2026-12-20_alpha-star-c7-sq/notes/npa_audit.md`
  records that $\alpha_q(C_7^2)=10$ does not upper-bound the unrestricted integer
  $\alpha^*$. No valid multiplicative quantum-hom functional meeting the gates was
  constructed; the looped-hom character above is the commutative shadow of this line.

---

## 4. Reproduction

```
cd <this directory>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

`script.py` verifies $\alpha$ on all 14 gate graphs, the multiplicative and
non-multiplicative hom-count checks, the v6 candidate values and $C_6$ kill, the narrow
LP infeasibility with $C_6$, the Turán values, the distinguishability table, and the
9-vertex witness for the complement-density LP lead. Helper modules/caches in this
directory: `search_monomials.py`, `search_broad.py`, `cutting_plane.py`, `q_cache.pkl`,
`features_cache.pkl`, `features_n6.pkl`, `broad_lp_solution_n6.json`.

Gate results were refreshed with the shared v6 verifier for all five candidate
directories; see each `candidates/<ID>/gate_result.json`.

**Status:** all claims are exact arithmetic or numerical as labelled; no candidate
survives; the corridor $3.258840066218353\le\Theta(C_7)\le\vartheta(C_7)$ is unchanged.
