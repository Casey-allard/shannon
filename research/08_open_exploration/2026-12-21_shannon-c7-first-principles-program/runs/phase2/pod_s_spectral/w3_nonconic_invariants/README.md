# Pod S / W3 Phase 2 — nonconic locally defined bounds and closure evidence

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-61, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase2/pod_s_spectral/w3_nonconic_invariants/` only |
| status | phase-2 complete; **no surviving nonconic locally defined bound with an exponential absolute deficit on C7^n**, no corridor movement |

## 0. One-screen answer

Searched for a locally defined upper bound \(\rho\ge\alpha\) whose closure rate \(\liminf_n\rho(C_7^{\boxtimes n})^{1/n}\) could dip below \(\vartheta(C_7)=3.3176672074\) via an exponential absolute deficit \(\rho(C_7^n)\le(c\vartheta)^n\) infinitely often.

1. **Exact subgraph hierarchy (ESH, level \(k=3,4,5\))** on the Lovász theta SDP was implemented exactly (full squared-stable-set-polytope exact-subgraph constraints for every \(k\)-vertex induced subgraph, using Aut-invariance):
   - \(C_5\): ESH\(_k=2=\alpha(C_5)\) for \(k=3,4,5\) (vs \(\vartheta=\sqrt5\)).
   - \(C_7\): ESH\(_k=3=\alpha(C_7)\) for \(k=3,4,5\) (vs \(\vartheta=3.317667\)).
   - \(C_7^2\): **ESH\(_3=\text{ESH}_4=\vartheta(C_7)^2=11.0069157\)** (no improvement over theta at \(n=2\); compare exact \(\alpha=10\), \(\rho_2\in[10.0063,10.0148]\)). Level \(k=3\) already adds \(X_{ij}\ge0\) and all triple second-moment constraints; it still equals theta² on C7². ESH level \(k=5\) on C7² (5061 Aut-orbit reps) was started but its facet/PSD solve was not completed in the phase-2 timebox; status recorded as `not_completed_in_phase2_timebox`.
   - **Conclusion:** ESH is an exact non-constant-degree strengthening at \(n=1\) (already exact \(\alpha\) at \(k=3\) on C5,C7), but collapses to theta at \(C_7^2\) for \(k=3,4\). No exponential absolute deficit appears; the fixed-level ESH closure is theta-tight in all computed cases. Not a surviving strict-branch candidate.
2. **Cvetković inertia / shifted scalar spectral bound** on \(C_7^n\) computed **exactly** using \(A_{C_7^n}+I=(A_{C_7}+I)^{\otimes n}\) and exact cubic-field arithmetic for zero eigenvalues:
   \[
   B_n=n_0+\min(n_+,n_-):
   \quad B_1=3,\ B_2=21,\ B_3=117,\ B_4=825,\ B_5=5853,\ B_6=45765,\ldots,\ B_{30}=1.0148569\times10^{25}.
   \]
   \(B_n^{1/n}\): \(3,4.5826,4.8910,5.3594,5.6686,5.9807,\ldots,6.8163\) at \(n=30\), approaching the trivial rate \(7>\vartheta\). Already \(B_2=21>\vartheta^2=11.0069\); \(B_n/\vartheta^n\to\infty\). **Killed.** Exact zero moments occur at \(n=6,12,30,\ldots\) (e.g. \(n_0(6)=5760\)); handled exactly via \(v_1v_2v_3=-1\). The shifted scalar bound \(\min_{c\ne0} n_+(I+cA_n)\) equals \(B_n\) exactly; the record's variable-matrix \(\pi_+\) is already closed/nonmultiplicative (sign-flip: \(\pi_+(C_5^2)\ge5>4=\pi_+(C_5)^2\)). Calibration: Cvetković \(=2=\alpha\) on C5, \(=3=\alpha\) on C7, \(=6=\alpha\le7\) on \(G_{27}\); loose on \(\overline{C_7}\) (\(3>\alpha=2\)).
3. **Dual/complementary spectral bounds:** Schrijver \(\theta'\) (theta SDP plus \(X\ge0\)) equals \(\theta\) on C5 (2.23606798), C7 (3.31766720), \(\overline{C_7}\) (2.10991631) and C7² (11.006927 vs theta 11.006931, numerical equality); no gain. Fractional clique cover of C7^n is \((7/2)^n\), rate \(3.5>\vartheta\), useless. Prior closures (fractional Haemers/anisotropic orthogonal rank \(7/2\); PSD box \(\Phi_{\rm box}(C7^4)\le147\), root 3.482; Schatten \(G_p\ge3.512\); fractional clique cover 3.5) all stay \(\ge\vartheta\) or have no sub-theta all-n bound. No surviving object.
4. **Verdict / blocker:** no nonconic locally defined bound tested here gives an exponential absolute deficit. The fixed-level ESH collapses to theta by \(C_7^2\); inertia is worse than theta at \(n\ge2\) and rates to 7; the double-solver spectral closures are theta-tight. The missing object remains a genuinely different all-\(n\) multiplicative/closure inequality whose finite-level values are below \(\vartheta\) by a *constant factor* (not \(e^{-o(n)}\)); equivalently a proof that some locally defined \(\rho\) satisfies \(\rho(C_7^n)\le(c\vartheta)^n\) for some \(c<1\) and all large \(n\).

---

## 1. Exact subgraph hierarchy (ESH)

### 1.1 Definition implemented

For \(G=(V,E)\) let \(X\in\mathcal S^{V}\) be the theta-SDP matrix variable and \(x=\operatorname{diag}(X)\). The theta SDP is
\[
\vartheta(G)=\max\{\mathbf 1^Tx:\ \operatorname{diag}X=x,\ X_{ij}=0\ (ij\in E),\ \begin{pmatrix}1&x^T\\x&X\end{pmatrix}\succeq0\}.
\]
For \(W\subseteq V\) with \(|W|=k\), the exact subgraph constraint is
\[
X[W]\in \operatorname{STAB}^2(G[W])=\operatorname{conv}\{ss^T:\ s\in\{0,1\}^W,\ s_is_j=0\ \forall ij\in E(G[W])\}.
\]
ESH at level \(k\) adds this for every \(k\)-vertex induced subgraph. This is the Gaar exact-subgraph hierarchy definition (ESC ensures the submatrix lies in the squared stable-set polytope).

Since \(C_p^{\boxtimes d}\) is vertex-transitive, averaging \((x,X)\) over Aut gives an invariant optimum. We parameterize by \(x_0\) (common diagonal) and one variable per Aut-orbit of ordered pairs (difference classes), i.e. \(1+7\) variables on C7². For each Aut-orbit representative of \(k\)-subsets we computed the exact affine hull and facets of \(\operatorname{STAB}^2(G[W])\) (SVD lower-dimensional hull handling + Qhull; facets mapped to the global orbit variables), and imposed them on the PSD theta SDP. Implementation: `scripts/eshlib.py`.

### 1.2 Results (CLARABEL; values are upper bounds; exact \(\alpha\) from prior HiGHS runs)

| graph | \(\alpha\) | \(\vartheta\) | ESH k=3 | ESH k=4 | ESH k=5 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| \(C_5\) | 2 | 2.23606798 | **2.000000003** | **2.000000020** | **2.000000043** |
| \(C_7\) | 3 | 3.31766721 | **3.000000009** | **3.000000005** | **2.999999999** |
| \(C_5^2\) (reference alpha=5=theta) | 5 | 5 | — | — | — |
| \(C_7^2\) | 10 | 11.0069157 | **11.006915728** | **11.006915716** | not completed in timebox (5061 orbits; cached) |
| \(C_7^2\) comparison: \(\rho_2\) plain/signed | 10 | — | [10.006281876,10.014761949] | | |

Orbit/inequality counts: C5 k3/4/5: 2/1/1 orbits, 6/4/3 deduped inequalities; C7: 4/4/3 orbits, 14/17/21 inequalities; C7²: k3 63 orbits → 164 inequalities, value 11.006915728 (status optimal); k4 627 orbits → 2377 inequalities, value 11.006915716 (status optimal_inaccurate); theta on C7² computed by same invariant SDP 11.00693076 (optimal_inaccurate; exact \(\vartheta^2=11.006915699\)).

Observations: (i) all values satisfy exact \(\alpha\le\rho\le\vartheta\); (ii) levels monotone nonincreasing on each graph; (iii) on C5,C7 the hierarchy is already exact at \(k=3\); (iv) on C7², \(k=3\) and \(k=4\) give *exactly* theta²; no improvement over theta at the second power. The \(k=5\) run was stopped during facet processing at wrap-up; no value is claimed.

**Closure assessment.** ESH is a non-constant-degree/local strengthening, not a multiplicative spectral point. At \(n=2\) level 3/4 equals theta exactly (relative gap 1), so no exponential absolute deficit appears at \(C_7^2\). Given the local constraints are already satisfied by the theta optimizer at \(n=2\), the fixed-level closure is expected to be theta-tight (analogous to the phase-1 odd-cycle closure on C7^n, n≥2). No strict-branch survivor.

---

## 2. Cvetković inertia and shifted spectral bounds

### 2.1 Exact computation for \(C_7^n\)

\(A_{C_7^n}+I=(A_{C_7}+I)^{\otimes n}\). Eigenvalues of \(A_{C_7}+I\):
\[
v_0=3\ (\text{mult }1),\quad
v_1=1+2\cos(2\pi/7)\ (\text{mult }2),\quad
v_2=1+2\cos(4\pi/7)\ (\text{mult }2),\quad
v_3=1+2\cos(6\pi/7)\ (\text{mult }2),
\]
where \(v_1,v_2,v_3\) are roots of \(x^3-2x^2-x+1=0\); exact field arithmetic \(v_2=v_1^2-2v_1,\ v_3=2+v_1-v_1^2,\ v_1v_2v_3=-1\) was used to identify zero eigenvalues exactly. Eigenvalues of \(A_{C_7^n}\) are \(P-1\), \(P=\prod_j v_j^{m_j}\); \(n_+=\#\{P>1\}\), \(n_-=\#\{P<1\}\), \(n_0=\#\{P=1\}\). The Cvetković bound is \(B_n=n_0+\min(n_+,n_-)\).

Exact counts (ways include multinomial and multiplicity \(2^{m_1+m_2+m_3}\)):

| n | n+ | n- | n0 | B_n | B_n^{1/n} | B_n/theta^n |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 3 | 4 | 0 | 3 | 3.000000 | 0.9042 |
| 2 | 21 | 28 | 0 | 21 | 4.582576 | 1.9079 |
| 3 | 117 | 226 | 0 | 117 | 4.890973 | 3.204 |
| 4 | 825 | 1576 | 0 | 825 | 5.359367 | 6.8096 |
| 5 | 5853 | 10954 | 0 | 5853 | 5.668599 | 14.5618 |
| 6 | 40005 | 71884 | 5760 | 45765 | 5.980749 | 34.3192 |
| 12 | 5372959497 | 8326401304 | 141926400 | 5514885897 | 6.483279 | 3101.2922 |
| 30 | 10142609445741690019216965 | 12390770507530816509642124 | 5960337419751559004160 | 10148569783161441578221125 | 6.816271 | 2406690470.57 |

(B_n^{30} exact integer above; all counts satisfy n++n-+n0=7^n exactly.) At n=6,12,30 zeros arise from \(P=(v_1v_2v_3)^{2m}=1\); handled exactly.

**Verdict:** \(B_2=21>\vartheta^2=11.0069\); \(B_n^{1/n}\) increases from 3 to 6.82 (n=30) and tends to 7; \(B_n/\vartheta^n\) grows by factors ~2-4 per level. Killed. The shifted scalar bound \(\min_{c\ne0}n_+(I+cA_n)\) equals \(B_n\): as \(c>0\), eigenvalues positive iff \(P>1-1/c\) (threshold below 1), giving \(n_++n_0\) as \(c\to+\infty\); for \(c<0\), threshold above1 gives \(n_-+n_0\). The record's variable-matrix \(\pi_+(G)=\min\{n_+(M):M=M^T,M_{ii}=1,M|_{\bar E}=0\}\) is a different, already-closed object: \(\pi_+(C_5)=2<\sqrt5\), \(\pi_+(C_7)=3\), and \(\pi_+(C_5^2)\ge5>4=\pi_+(C_5)^2\) (sign-flip failure; Phase 0/cycle29).

**Small/graph calibrations:** C5 Cvetković \(=2=\alpha\) (\(\vartheta=\sqrt5\)); C7 \(=3=\alpha<\vartheta\); \(\overline{C_7}\): adjacency spectrum \(4^1,(-2.24698)^{2},(-0.554958)^{2},(0.801938)^{2}\) gives \(n_+=3,n_-=4,n_0=0\), bound \(3>\alpha=2\) (loose); \(G_{27}=SRG(27,10,1,5)\) spectrum \(10^1,1^{20},(-5)^6\): \(n_+=21,n_-=6,n_0=0\), bound \(6=\alpha(G_{27})\le7\) (strong positive control). Non-submultiplicativity and growth toward 7 rule it out as a closure.

---

## 3. Schrijver \(\theta'\), cuts, fractional clique cover, rank closures

* **Schrijver \(\theta'\)** = theta SDP with \(X_{ij}\ge0\) for all nonedge pairs (the \(k=3\) ESH adds this plus more). Computed here (CLARABEL): \(\theta'(C_5)=2.236067978\), \(\theta'(C_7)=3.317667201\), \(\theta'(\overline{C_7})=2.109916312\), \(\theta'(C_7^2)=11.0069274\) versus \(\vartheta(C_7^2)=11.0069308\) (same within solver tolerance). Thus \(\theta'\) is theta-tight on all tested graphs; no strict gain. No triangle/cut strengthening was found to move it: ESH \(k=3\) (which includes all triple exact constraints) is already theta² on C7².
* **Fractional clique cover:** \(\bar\chi_f(C_7^n)=7^n/\omega(C_7^n)=7^n/2^n=(7/2)^n\) (vertex-transitive, exact), root \(3.5>\vartheta=3.317667\). Useless as a sub-theta closure.
* **Prior-closed rank/sign-rank/orthogonal-rank:** fractional Haemers \(H_f^F(C_7)=7/2\); anisotropic orthogonal rank closure \(\xi_f(C_7)\ge H_f(C_7)=7/2\); noncommutative rank \(\ge\) generic rank; PSD sign-rank \(\Phi_{\rm box}=1+r_+\): \(\Phi_{\rm box}(C_7^2)\le\sqrt{11}\) finite only, \(C_7^4\le147\) (root 3.482>theta), submultiplicativity/open; Schatten \(G_p(C_7)\ge3.512\) all p>0; tracial/quantum Rényi all \(\ge\vartheta\). These are not new and none gives a sub-theta all-n bound (see Phase 0 Pod A / Phase 1).
* **Candidate 4 (other pods' nonconic closures):** PSD box and \(G_p\) are Pod A; their closure evidence (above) is theta-tight or open with no exponential absolute deficit. No new locally defined monotone nonconic invariant with sub-theta closure was found in the record.

---

## 4. Files and reproducibility

Under `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w3_nonconic_invariants/`:

* `scripts/eshlib.py` — ESH automorphism invariant implementation, squared-stable-set polytope facets, invariant theta.
* `scripts/01_esh_results.py` → `outputs/01_esh_results.json` (C5,C7 all k=3,4,5; C7² k=3,k=4 cached results, k=5 marked not completed; plus `outputs/esh_orbits_p7_d2_k*.json` Aut-orbit caches, `outputs/probe_esh_c7sq_k3.json`, `outputs/probe_esh_c7sq_k4.json`).
* `scripts/02_inertia_bounds.py` → `outputs/02_inertia_bounds.json` (exact cubic-field inertia counts n=1..30, small-graph calibrations).
* `scripts/03_other_bounds.py` → `outputs/03_other_bounds.json` (\(\theta'\), fractional clique cover, prior-closed summaries).

Commands (pinned Python; all run with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`):
`python scripts/01_esh_results.py`, `python scripts/02_inertia_bounds.py`, `python scripts/03_other_bounds.py`.
No writes outside this directory; no `__pycache__`, no git, no packages installed.

## 5. Verdict and missing lemma

No nonconic locally defined monotone bound tested provides an exponential absolute deficit on C7^n. ESH stays theta-tight at \(C_7^2\) already at \(k=3,4\) (and is exact α at \(n=1\)); inertia rates to7; \(\theta'\), fractional clique cover, and known rank closures are \(\ge\vartheta\) or open with no deficit. Missing lemma/falsifier: a locally defined \(\rho\ge\alpha\) with \(\rho(C_7^n)\le(c\vartheta)^n\) for some \(c<1\), all large \(n\) (equivalently an all-n hierarchy whose fixed-level gap does not vanish as \(n\to\infty\)). Every candidate here either has zero gap at finite n while its closure is theta-tight (ESH), or its rate diverges above theta (inertia), or fails the closure normalization (PSD box / \(\pi_+\)). The phase-1 corridor remains unchanged: \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
