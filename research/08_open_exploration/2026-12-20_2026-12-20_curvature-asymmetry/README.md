# 2026-12-20 — The 7th-vertex curvature asymmetry: an open-theorem probe

| Field | Value |
| :--- | :--- |
| Status | **closed** — no candidate passed all three gates *and* beat $\vartheta(C_7)$; corridor unchanged |
| Started | 2026-12-20 |
| Question | Can a globally non-self-dual submultiplicative spectral point realize the 7th-vertex curvature asymmetry on $C_7$ and its complement? |
| Short answer | Not in this campaign. Five genuinely new candidate mechanisms (plus one repair attempt) were defined and killed by exact product / structural axioms / validity counterexamples; the only new valid submultiplicative functional found is far above $\vartheta(C_7)$ and is not a spectral point. |
| Builds on | Vrana (2019, arXiv:1903.01857); [`MASTER_OBSTRUCTION_MAP_2026-12-20.md`](../../01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md); Stage 14 [`pos1_ub_corner.md`](../../02_discovery_stages/stage14/seminar/pos1_ub_corner.md); Cycle 8 [`cycle8_banach.md`](../../01_spectral_and_upper_atlas/c7_new_math/cycle8/banach/cycle8_banach.md) (`Thm B8.1`); Step 21 [`spectral_synth/README.md`](../../06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md) §S4; [`2026-12-20_classical-spectral-point-vs-entanglement`](../2026-12-20_classical-spectral-point-vs-entanglement/README.md) |
| Assumption it breaks | It leaves all eight closed engines (PSD, rank, entropy, conic, tensor, etc.) and tests new objects: a rank-inequality convex-corner homotopy starting from the fractional-clique-cover point, a pure odd-hole + clique LP, and a full-support fractional biclique-cover LP. It does **not** retry known finite-$d$ codes or fixed-order matrix relaxations. |

> **Protected paths were not modified.** All new scripts, checks, notes and results live in this folder. Bootstrapping used `scripts/research_index.py --new`, so the registry indexes and the generated READMEs changed as bookkeeping; the pre-existing untracked obstruction map was left untouched. The `--new` slug included its own date, hence the folder name has a doubled date; per repository rules it was not renamed.

---

## 0. Executive verdict

**No strict upper bound below $\vartheta(C_7)$ was obtained.** The certified corridor is unchanged:
$$3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7)=\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}=3.3176672073940954\ldots,$$
and the audited $d=700$ lower checkpoint remains $3.2588407547461085$. Both $\Theta(C_7)<\vartheta(C_7)$ and $\Theta(C_7)=\vartheta(C_7)$ remain open.

What this campaign adds is:

1. **An exact re-derivation and audit of the curvature-asymmetry constraint**, including a correction: the number $0.102996\ldots$ at $x=3.25884$ is a **forced minimum** of the complement jump, not an upper endpoint. The allowed range is $[\log_2(7/(2x)),\log_2(7/6)]$.
2. **A missing proof step for the universal $P_6$ anchor.** Perfection alone gives graph values; probabilistic values need strong splitting or a balanced $k$-fold constant-composition code. Both are supplied independently in [`notes/theory_audit.md`](notes/theory_audit.md) §2.3.
3. **Five new candidate mechanisms (plus one repair attempt), all honestly killed**:
   - a **rank-inequality convex-corner homotopy** $C_a$ (lead), which passes the C5 calibration and the C7/complement targets at $a=2/5$ but violates Gate 1 on every nontrivial member;
   - an **odd-hole + clique LP** $\phi_{\mathrm{OH}}$ (combinatorial-inventor), which realizes the exact maximal asymmetry at $n=1$ but is unsound/non-multiplicative and whose all-$n$ closure collapses to the symmetric fractional-clique-cover point;
   - a **full-support fractional biclique-cover functional** $\phi_{\mathrm{rect}}$ (combinatorial-inventor), which is a new valid submultiplicative upper bound but equals $7$ on $C_7$ and is not a spectral point (co-homomorphism monotonicity fails);
   - a **complement-reflection (Marton-symmetrised) theta refinement** $F_t=(1-t)F_\vartheta(G)+tF_\vartheta(\overline G)$ (convex-inventor), which passes the $C_5$ calibration, the $C_7$/complement scalar window and the exact jump asymmetry for every $t\in(0,t_{\max}]$ but fails Vrana P3 on $\overline K_2$ and destroys the universal perfect $P_6$ value;
   - an **induced-perfect-subgraph saturation corner** $C_{\rm loc}$ (convex-inventor), built only from C4/perfect values; it gives $f(C_5)=2$ (Gate 2 fails) and violates the lower tensor inclusion C2 on $C_5^2$.
4. **A verified literature boundary**: the 2026 continuum upper bounds are in the **entanglement-assisted** spectrum, and no verified classical spectral point below $\vartheta(C_7)$ is known. Several stronger statements in the local obstruction map are local/unverified and are corrected in §5 below.

**Bottom line for the open problem.** The campaign did not find a win. The only route left by the axioms is exactly the crossed convex-corner behavior
$$C_f(C_7)\supsetneq \operatorname{TH}(\overline{C_7}),\qquad
C_f(\overline{C_7})\subsetneq \operatorname{TH}(C_7),$$
with tensor compatibility (Vrana C2) at **all** strong products, not just at $n=1,2$. No new such corner family was constructed. The asymmetry is a necessary target, not an independent obstruction.

---

## 1. Ground truth and the exact gate used here

At a minimum a candidate needs, for every finite graph $G$,
$$\alpha(G)\le\phi(G),\qquad
\phi(G\boxtimes H)\le\phi(G)\phi(H),\qquad
\phi(\overline{K}_m)\ge m.$$
We treat the first inequality as part of **“Valid”** in Gate 1, because a formula that drops below a certified independence number is not an upper bound even if it happens to satisfy the literal product inequality. In particular we test the certified values
$$\alpha(C_5)=2,\quad \alpha(C_5^{\boxtimes2})=5,\quad
\alpha(C_7)=3,\quad \alpha(C_7^{\boxtimes2})=10,\quad
\alpha(C_7^{\boxtimes3})=33,\quad
\alpha(C_7^{\boxtimes4})\ge108,$$
and $\alpha(C_7\boxtimes\overline{C_7})=7$ (the last follows from the Lean theorem $\Theta(C_7\boxtimes\overline{C_7})=7$ and $\alpha\le\Theta$).

The three gates are exactly the assignment's:
- **Gate 1:** validity and $\boxtimes$-submultiplicativity, stress-tested on $C_5^{\boxtimes2}$, $C_7^{\boxtimes2}$, $C_7\boxtimes\overline{C_7}$, the pure powers, and small random graphs;
- **Gate 2:** $\phi(C_5)\ge\sqrt5=2.236067977\ldots$;
- **Gate 3:** $\phi(C_7)\phi(\overline{C_7})\ge7$; with the strict target $\phi(C_7)<3.317667207\ldots$ this forces $\phi(\overline{C_7})>2.109916264\ldots$.

A valid spectral point must also satisfy Vrana's (P1)–(P4)/the corner axioms (C1)–(C4). Failing a gate is enough for rejection; passing these finite gates is **not** a proof of spectrality.

---

## 2. What the Vrana affine cone really says

Let $F(G,P)=\log_2 f(G,P)$. Vrana's exact properties (Theorem 1.1; quoted from the arXiv v1 source in [`notes/literature.md`](notes/literature.md) §1.1) are:

- **(P1)** $P\mapsto F(G,P)$ is concave;
- **(P2)** for $P\in\mathcal P(V(G)\times V(H))$,
  $$F(G\boxtimes H,P)\le F(G,P_G)+F(H,P_H)\le F(G\boxtimes H,P)+I(G:H)_P;$$
- **(P3)** $F(G\sqcup H,pP_G\oplus(1-p)P_H)=pF(G,P_G)+(1-p)F(H,P_H)+h(p)$;
- **(P4)** if $\varphi:\overline H\to\overline G$ is a homomorphism, then $F(H,P)\le F(G,\varphi_*P)$;
- $f(G)=\max_P 2^{F(G,P)}$, and conversely every $F$ with (P1)–(P4) gives a spectral point.

Consequences used throughout:
- every spectral point has $f(G)\ge\alpha(G)$;
- on a vertex-transitive graph the uniform distribution maximizes $F(G,\cdot)$, so $F(G,u_G)=\log_2 f(G)$;
- (P4) is **co-homomorphism** monotonicity. Using ordinary homomorphisms in that direction is a known trap;
- (P2) gives the complement inequality at uniform:
  $$f(C_7)f(\overline{C_7})\ge7.$$

### 2.1 Universal $P_6$ boundary values

For any 6-subset $S\subset V(C_7)$,
$$F(C_7,u_S)=\log_2 3,\qquad F(\overline{C_7},u_S)=\log_2 2$$
for every spectral point. The graph values $f(P_6)=3$ and $f(\overline{P_6})=2$ follow from perfection. The probabilistic values require one further step, because the raw products of maximum independent sets are not uniform-type:

- In $P_6^2$, $I_1\times I_2$ with $I_1=\{1,3,5\}, I_2=\{2,4,6\}$ has $9$ independent words, but individual words have two-point type. In the $k$-fold power ($3\mid k$), the words balanced across the six symbols number
  $$\left(\frac{k!}{((k/3)!)^3}\right)^2=9^k e^{-O(\log k)},$$
  giving rate $3$. For $\overline{P_6}$, use the three-edge matching product in the $3k$-fold power; the balanced count is $\binom{k}{k/2}^3=8^k e^{-O(\log k)}$, giving rate $2$.
- Alternatively, perfect graphs strongly split $F$ and Vrana Prop. 5.11 says every spectral point agrees.

This closes a gap in the original local map's one-line explanation; see [`notes/theory_audit.md`](notes/theory_audit.md) §2.3 and the patched [`notes/literature.md`](notes/literature.md) §2.1.

### 2.2 The exact jump identity and the direction correction

Write $x=f(C_7)$, $y=f(\overline{C_7})$ and
$$j=\log_2(x/3),\qquad \bar j=\log_2(y/2).$$
Then
$$j+\bar j=\log_2\frac{xy}{6}
=\log_2\frac76+\log_2\frac{xy}{7}
=\log_2\frac76+D_f(u_7)\ge\log_2\frac76,$$
where $D_f(u_7)=F(C_7,u_7)+F(\overline{C_7},u_7)-H(u_7)\ge0$ is Vrana's complement-splitting defect (Prop. 4.2). For $\vartheta$ the defect is zero, $\vartheta(C_7)\vartheta(\overline{C_7})=7$, and
$$j(\vartheta)=0.14520667721773123\ldots,\qquad
\bar j(\vartheta)=0.07718574411871669\ldots,$$
summing to $\log_2(7/6)=0.22239242133644793\ldots$.

If $x<\vartheta(C_7)$, then
$$j<j(\vartheta),\qquad \bar j\ge\log_2\frac{7}{2x}>\bar j(\vartheta).$$
At $x=3.25884$ the lower envelope is $0.1029964006\ldots$, not an upper bound. The true allowed range is
$$\bar j\in[\log_2(7/(2x)),\ \log_2(7/6)]$$
(or upper end $\log_2(\sqrt5/2)=0.160964\ldots$ if $f(C_5)=\sqrt5$). The master map's phrase “up to $+0.10300$” is therefore a directional error, recorded here for merger; the map itself was left unchanged.

The scalar data $(C_7,\overline{C_7},P_6,C_5)$ do **not** exclude the window. For example
$(X,Y,Z)=(\log_2 3.29,\log_2(7/3.29),\log_2 2.3)$ satisfies all scalar consequences. The finite scalar Vrana cone was checked independently in [`notes/theory_audit.md`](notes/theory_audit.md) §3.4. No contradiction is known; an “exp90” derivation file was not found in the workspace, so the numerical ranges were re-derived rather than script-verified.

### 2.3 Why known points and convex mixtures miss the window

- $\vartheta$ is the self-dual boundary point: $(x,y)=(3.3176672,2.1099163)$ with $xy=7$.
- $\overline{\chi}_f$ and $\mathcal H_f^{\mathbb F}$ (local exact values over all fields) are $(7/2,7/3)$; both jumps equal $\log_2(7/6)$. They are **above** $\vartheta$ on both graphs.
- A convex combination of log refinements, $F_t=(1-t)F_g+tF_h$, is again a spectral point. If every endpoint has $g(C_7)\ge\vartheta(C_7)$, then $F_t(C_7,u_7)$ is at least $\log_2\vartheta(C_7)$. Thus interpolation of known points cannot enter the window.
- A beating point must be a **new extreme point** of the spectrum. Equivalently, in corner language (Vrana Thm 5.10, Prop. 5.4), one needs the crossed enlargement/shrinkage displayed in §0.

This explains why the problem is not a finite numerical optimization over known values.

---

## 3. Candidate ledger

| Candidate | Mechanism | Gate 1 | Gate 2 | Gate 3 | $\phi(C_7)<\vartheta$? | Verdict |
|---|---|---:|---:|---:|---:|---|
| $\vartheta$ | known | pass | pass | equality $7$ | no (equal) | baseline boundary point |
| $\overline{\chi}_f$ | known | pass | pass ($5/2$) | $49/6\ge7$ | no ($7/2$) | symmetric larger jumps |
| **$f_a$: rank-inequality corner homotopy** | new | **fail** on $C_5^2$, $C_7^2$, $C_7\boxtimes\overline{C_7}$ for every $a>0$ | pass at $a=2/5$ | pass at $a=2/5$ | yes numerically ($3.28125$ at $a=2/5$) | dead |
| **$f_a$ with $a(G)=\lambda u+\mu u^2$** | new repair attempt | **fails submultiplicativity** on $C_7^3\boxtimes C_7^3$ | pass at sample | pass at sample | yes at sample | dead |
| **$\phi_{\mathrm{OH}}$: clique + odd-hole LP** | new | **fail** on $C_5^2,C_7^2,C_7\boxtimes\overline{C_7}$ | **fail** ($2<\sqrt5$) | pass at $C_7$ ($=7$); fails at $C_5$ ($4<5$) | yes ($3$) but unsound | dead; all-$n$ collapse |
| **$\phi_{\mathrm{rect}}$: fractional biclique cover** | new | pass (valid + submultiplicative) | pass ($5$) | pass ($98/3$) | **no** ($7$) | valid bound, not spectral |
| **Reflection mixture $F_t$** | new | **fail** normalization on $\overline K_2$ and validity on $P_6$ | pass ($=\sqrt5$) | pass ($=7$) | yes for $0<t\le0.03953$ | dead; fails P3 for every $t>0$ |
| **Local saturation $C_{\rm loc}$** | new | **fail** C2 on $C_5^2$; fails $f(C_7)\ge\Theta_{\rm lo}$ | **fail** ($2<\sqrt5$) | irrelevant | no ($3$) | dead; local C4 is far too large |

### 3.1 Rank-inequality corner homotopy $f_a$ (lead)

For a graph $H$, define
$$\mathcal C_a(H)=\{x\ge0:\ \sum_{v\in S}x_v\le\alpha_H(S)+a(\tau_f(H[S])-\alpha_H(S))\ \ \forall S\subseteq V(H)\},$$
where $\tau_f(H[S])$ is the fractional clique-cover number, i.e. the maximum of $\sum_v x_v$ over $\mathrm{QSTAB}(H[S])$. This is a convex corner: at $a=0$ it is the stable-set polytope $\mathrm{STAB}(H)$; at $a=1$ it equals $\mathrm{QSTAB}(H)$, and in fact $\mathcal C_a(H)=\mathrm{QSTAB}(H)$ for every $a\ge1$. Set $H=\overline G$ and
$$f_a(G)=2^{\max_P H_{\mathcal C_a(\overline G)}(P)}.$$

**Exact vertex-transitive values.** If $G$ is vertex-transitive with $n$ vertices, $H=\overline G$, then $\mathcal C_1(H)=\mathrm{QSTAB}(H)$. For $0\le a\le1$, both ratios $\alpha_H(S)/|S|$ and $\tau_f(H[S])/|S|$ are minimized at $S=V(H)$: the first because $\chi_f(H)=n/\alpha(H)=n/\omega(G)$ lower-bounds every induced ratio; the second because $\tau_f(H[S])=\chi_f(G[S])\ge |S|/\alpha(G)=\tau_f(H)\cdot |S|/n$. Hence for $0\le a\le1$,
$$f_a(G)=\frac{n}{\omega(G)+a\left(\frac{n}{\alpha(G)}-\omega(G)\right)}.$$
For $a\ge1$, $\mathcal C_a(H)\supseteq\mathrm{QSTAB}(H)$ and a maximum clique $K$ of $H$ has size $\omega(H)=\alpha(G)$, so the uniform radius is $1/\alpha(G)$ and $f_a(G)=\alpha(G)$ on every vertex-transitive $G$. The following table is exact for $0\le a\le1$; the formula must **not** be extrapolated past $a=1$:
$$f_a(C_5)=\frac{10}{4+a},\quad
f_a(C_5^{\boxtimes2})=\frac{25}{4+a},\quad
f_a(C_7)=\frac{21}{6+a},\quad
f_a(\overline{C_7})=\frac{14}{6+a},$$
$$f_a(C_7^{\boxtimes2})=\frac{490}{40+9a},\quad
f_a(C_7\boxtimes\overline{C_7})=\frac{49}{6+a}.$$

**Gate-1 refutation (exact, all $a>0$).** For $0<a\le1$,
$$f_a(C_5^{\boxtimes2})=\frac{25}{4+a}
>\frac{100}{(4+a)^2}=f_a(C_5)^2
\iff a>0.$$
For $a\ge1$ the values are $f_a(C_5)=\alpha(C_5)=2$ and $f_a(C_5^{\boxtimes2})=\alpha(C_5^{\boxtimes2})=5>4$, so the same failure holds. For $0<a\le1$ also
$$f_a(C_7^{\boxtimes2})-f_a(C_7)^2>0
\iff 490(6+a)^2-441(40+9a)=1911a+490a^2>0,$$
and
$$f_a(C_7\boxtimes\overline{C_7})-f_a(C_7)f_a(\overline{C_7})>0
\iff 49(6+a)-294=49a>0.$$
For $a\ge1$ these read $10>3^2$ and $7>3\cdot2=6$. At $a=2/5$: $f_a(C_5)=25/11>\sqrt5$, $f_a(C_7)=3.28125<\vartheta(C_7)$, $f_a(\overline C_7)=35/16>\vartheta(\overline C_7)$; yet all three product inequalities fail. The target window is nonempty ($a>21/\vartheta_7-6\approx0.32975$ and $a\le10/\sqrt5-4\approx0.47214$) but lies entirely in the failed region. At $a=0$ the candidate is the known fractional-clique-cover point, which is multiplicative; any positive deformation breaks the exact product identity.

**Non-literal novelty caveat.** Cycle 8 `Thm B8.1` already closed TH–VP radial/geometric/gap single-copy interpolations and Stage 14 `pos1_ub_corner.md` identified the C5² calibration trap; the present family is different (all-subset rank-inequality homotopy, not radial or log-convex interpolation) and its thresholds are exact, but it meets the same C5² wall.

**Graph-dependent repair also dies.** Let $u(G)=\log_2\vartheta(G)$ (additive under strong product since $u(G^n)=nu(G)$) and $a(G)=\lambda u(G)+\mu u(G)^2$. For the sample $(\lambda,\mu)=(0.18,0.01)$ the candidate passes the selected $C_5,C_5^2,C_7,C_7^2,C_7\boxtimes\overline C_7$ numerical screen ($f(C_7)=3.31159$, $f(\overline C_7)=2.25606$). At $n=3$ one has $a(C_7^3)=1.2037>1$, so the correct piecewise value is $f(C_7^3)=\alpha(C_7^3)=33$, not the extrapolated $31.52$. At $n=6$, $a(C_7^6)=2.946>1$, so $f(C_7^6)=\alpha(C_7^6)\ge1109$ (certified record), while $f(C_7^3)^2=1089$. Hence submultiplicativity fails on $C_7^3\boxtimes C_7^3$: $1109>1089$. With $\mu=0$ the C5² obstruction already applies. An earlier extrapolation of the $0\le a\le1$ formula past $a=1$ was caught by the independent audit; the corrected failure is a large-margin numerical threshold, not an interval-arithmetic proof.

Files: [`notes/rank_homotopy_lead.md`](notes/rank_homotopy_lead.md); [`checks/verify_rank_homotopy.py`](checks/verify_rank_homotopy.py); [`results/rank_homotopy_results.json`](results/rank_homotopy_results.json).

### 3.2 Odd-hole + clique LP $\phi_{\mathrm{OH}}$ (combinatorial-inventor)

For a graph $G$ let $\mathcal K(G)$ be its cliques and $\mathcal O(G)$ its induced odd cycles (odd holes) of length at least $5$. The executable script uses this induced-hole convention; allowing all odd-cycle subgraphs gives the same values here because the displayed uniform points satisfy the stronger constraints too. Define
$$\phi_{\mathrm{OH}}(G)=\max\Big\{\sum_vx_v:\ x\ge0,\
\sum_{v\in K}x_v\le1\ (\forall K\in\mathcal K(G)),\
\sum_{v\in C}x_v\le\frac{|C|-1}{2}\ (\forall C\in\mathcal O(G))\Big\}.$$
It is a pure LP, pointwise valid. Exact values:
$$\phi_{\mathrm{OH}}(C_5)=2,\quad \phi_{\mathrm{OH}}(C_7)=3,\quad
\phi_{\mathrm{OH}}(\overline{C_7})=\frac73.$$
Thus at $n=1$ it realizes the *maximal* curvature asymmetry $(j,\bar j)=(0,\log_2(7/6))$: $x=3<\vartheta(C_7)$, $y=7/3>\vartheta(\overline{C_7})$, and $xy=7$. But:
- $C_5$ calibration fails: $2<\sqrt5$.
- Gate 1 fails: $\phi_{\mathrm{OH}}(C_5^{\boxtimes2})=25/4>4$; $\phi_{\mathrm{OH}}(C_7^{\boxtimes2})=49/4>9$; $\phi_{\mathrm{OH}}(C_7\boxtimes\overline{C_7})=49/6>7$.
- Co-homomorphism monotonicity fails: $\overline{C_7}\le C_5$ but $7/3>2$.
- **All-$n$ collapse theorem (new):** for $n\ge2$,
  $$\phi_{\mathrm{OH}}(C_7^{\boxtimes n})=(7/2)^n,\quad
  \phi_{\mathrm{OH}}(C_5^{\boxtimes n})=(5/2)^n,\quad
  \phi_{\mathrm{OH}}(\overline{C_7}^{\boxtimes n})=(7/3)^n.$$
  The proof uses the uniformly feasible point $x_v=2^{-n}$ for $n\ge2$ (the odd-cycle inequalities hold because $2L\le2^n(L-1)$) and the maximum-clique fractional cover upper bound. Hence the sound asymptotic closure is the symmetric fractional-clique-cover point; the asymmetry is an $n=1$ artefact. Adding odd-antihole inequalities changes $\overline C_7$ to $2$ and breaks Gate 3 at $n=1$ ($3\cdot2=6<7$).
- Convex combinations with known above-$\vartheta$ functionals cannot repair the C5² product inequality (the excess has a positive derivative at every mixture endpoint).

Files: [`notes/theory_combinatorial.md`](notes/theory_combinatorial.md) §§3–4; gate output in [`results/combinatorial_candidates_results.json`](results/combinatorial_candidates_results.json).

### 3.3 Full-support fractional biclique-cover $\phi_{\mathrm{rect}}$ (combinatorial-inventor)

Let $M_G=I+A_G$. Cover all 1-entries of $M_G$ fractionally by all-1 rectangles:
$$\phi_{\mathrm{rect}}(G)=\min\Big\{\sum_Rw_R:\ w_R\ge0,\
\sum_{R\ni(u,v)}w_R\ge1\ \ \forall (u,v)\in\operatorname{supp}M_G\Big\}.$$
This is not the diagonal-only fractional cover (which collapses to $\overline\chi_f$); it is the full-support fractional biclique cover.

It is a **new valid submultiplicative upper bound**:
- $\alpha(G)\le\phi_{\mathrm{rect}}(G)$: for an independent set $S$, every rectangle meets its diagonal in at most one point;
- $\phi_{\mathrm{rect}}(G\boxtimes H)\le\phi_{\mathrm{rect}}(G)\phi_{\mathrm{rect}}(H)$: follows from the exact identity $M_{G\boxtimes H}=M_G\otimes M_H$;
- additive on disjoint unions and $\phi_{\mathrm{rect}}(\overline K_m)=m$.

Exact rational LP values:
$$\phi_{\mathrm{rect}}(C_5)=5,\quad
\phi_{\mathrm{rect}}(C_7)=7,\quad
\phi_{\mathrm{rect}}(\overline C_7)=\frac{14}{3},$$
$$\phi_{\mathrm{rect}}(C_5^2)=25,\quad
\phi_{\mathrm{rect}}(C_7^2)=49,\quad
\phi_{\mathrm{rect}}(C_7\boxtimes\overline C_7)=\frac{98}{3},\quad
\phi_{\mathrm{rect}}(\overline C_7^2)=\frac{196}{9}.$$
It passes Gate 2 and Gate 3 at the scale of the gate definitions, but $\phi_{\mathrm{rect}}(C_7)=7$ is far above $\vartheta(C_7)$; it is useless for beating the Lovász bound. It is **not a Vrana spectral point**: it violates (P4). In co-homomorphism order $P_4\le\overline{K_2}$ (the complement map $P_4\to K_2$ is a homomorphism), but $\phi_{\mathrm{rect}}(P_4)=3>2=\phi_{\mathrm{rect}}(\overline{K_2})$. This is a clean new finite monotonicity counterexample; the full-support fractional object and these exact values were not located in the prior archive.

Files: [`notes/theory_combinatorial.md`](notes/theory_combinatorial.md) §5; [`checks/verify_combinatorial_candidates.py`](checks/verify_combinatorial_candidates.py); [`results/combinatorial_candidates_results.json`](results/combinatorial_candidates_results.json).

### 3.4 Complement-reflection (Marton-symmetrised) theta mixture (convex-inventor)

Define, for $0<t\le1$,
$$F_t(G,P)=(1-t)F_\vartheta(G,P)+tF_\vartheta(\overline G,P)
=(1-2t)F_\vartheta(G,P)+tH(P),$$
using Marton's splitting $F_\vartheta(\overline G,P)=H(P)-F_\vartheta(G,P)$. It is concave with $H-F_t$ concave (so it is the entropy of a genuine convex corner by Vrana Prop. 5.4). It is not a convex combination of known **refinements of $G$** because the second term is a refinement on $\overline G$.

**Scalar success.** $f_t(C_5)=\sqrt5$ exactly. For vertex-transitive $C_7$ and $\overline C_7$,
$$f_t(C_7)=2^{(1-t)\log_2\vartheta(C_7)+t\log_2\vartheta(\overline C_7)}
< \vartheta(C_7)\quad(t>0),\qquad
f_t(\overline C_7)=\frac7{f_t(C_7)}>\vartheta(\overline C_7).$$
Thus it passes Gate 2 and Gate 3 and enters the target window for
$$0<t\le t_{\max}=
\frac{\log_2\vartheta(C_7)-\log_2(3.2588407547461085)}
{\log_2\vartheta(C_7)-\log_2\vartheta(\overline C_7)}
=0.0395267644\ldots.$$
The jumps move exactly in the desired direction:
$$j_t=0.1452066772-0.0680209331\,t,\qquad
\bar j_t=0.0771857441+0.0680209331\,t.$$
At $t=0.01$: $f_t(C_7)=3.3026849250$, $f_t(\overline C_7)=2.1194876771$, jumps $0.1386768429$ and $0.0837155785$.

**Exact fatal obstructions (Gate 1).**
- On $\overline K_2=K_1\sqcup K_1$, $F_t(\overline K_2,P)=(1-t)H(P)$. Hence $f_t(\overline K_2)=2^{1-t}<2$: the required normalization $f(\overline K_m)=m$ fails, and P3 at $p=1/2$ fails because the required value is $h(1/2)=1$ bit while the formula gives $1-t$ bits.
- On the perfect graph $P_6$, $F_t(P_6,u_6)=(1-t)\log_2 3+t\log_2 2$, so $f_t(P_6)\le3^{1-t}2^t<3=\alpha(P_6)$. Thus validity fails and $F_t$ cannot satisfy P1–P4. A direct P4 inequality violation was not located and is not needed. The $t=1$ limit is the complementary entropy $H-F_\vartheta$, whose corner is $\mathrm{TH}(G)$ and which fails C3 already on $\overline K_2$.

This candidate is the cleanest guard against scalar gate-fitting: it meets the target window and curvature asymmetry but is not a spectral point.

Files: [`notes/theory_convex_corner.md`](notes/theory_convex_corner.md) §2; [`checks/verify_convex_corner_candidates.py`](checks/verify_convex_corner_candidates.py); [`results/convex_corner_candidates_results.json`](results/convex_corner_candidates_results.json).

### 3.5 Induced-perfect-subgraph saturation corner $C_{\rm loc}$ (convex-inventor)

For a graph $G$ define
$$C_{\rm loc}(G)=\bigcap_{\substack{\varnothing\ne S\subseteq V(G)\\G[S]\text{ perfect}}}
\{x\ge0:\ x|_S\in\mathrm{VP}(\overline{G[S]})\}.$$
This is a convex corner built only from the values forced by C4 on perfect induced subgraphs (not a mixture and not rank-based). Exhaustive rational LP over all perfect subsets for $n=5,7$ gives symmetric radii
$$c_{\rm loc}(C_5)=\tfrac12,\quad c_{\rm loc}(C_7)=\tfrac13,\quad c_{\rm loc}(\overline C_7)=\tfrac12,$$
hence $f_{\rm loc}(C_5)=2$, $f_{\rm loc}(C_7)=3$, $f_{\rm loc}(\overline C_7)=2$. Gate 2 fails immediately at $C_5$, and $f_{\rm loc}(C_7)=3<3.25884\le\Theta(C_7)$.

It also fails the lower tensor inclusion C2: $\frac12\mathbf1_5\in C_{\rm loc}(C_5)$ so $\frac14\mathbf1_{25}\in C_{\rm loc}(C_5)\otimes C_{\rm loc}(C_5)$; but an independent 5-set of $C_5^2$ (solved explicitly by the script) induces $\overline K_5$, and membership in $C_{\rm loc}(C_5^2)$ would force mass $5\cdot\frac14=\frac54\le1$, a contradiction. This pinpoints the product axioms, not the local perfect-subgraph values, as the binding constraints.

Files: [`notes/theory_convex_corner.md`](notes/theory_convex_corner.md) §3; the same convex-corner gate script and results JSON as §3.4.

### 3.6 Mechanisms already excluded before coding

No time was spent re-treading the eight closed engines. In particular, rank/subrank rates are at least $7/2$ on $C_7$; a second weak lower bound on $C_7$ (already from validity + multiplicativity) is $\sqrt{10}=3.1623$, and a certified lower bound is $3.25884$. The audit independently checked the raw non-backtracking/topological/normalization failures and the complementary-entropy $(H-F)$ trap; see [`notes/theory_audit.md`](notes/theory_audit.md) §4. They are not new routes to the window.

---

## 4. Executable gate results and reproduction

Run from the repository root:

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/checks
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 bash run_all.sh
```

The runner executes three scripts, each exiting $0$ only after asserting its decisive failures and writing:

- [`results/rank_homotopy_results.json`](results/rank_homotopy_results.json): exact rational inequalities, small-subset enumeration for $C_5,C_7,\overline C_7$, representative gate table, theta-controlled counterexample.
- [`results/combinatorial_candidates_results.json`](results/combinatorial_candidates_results.json): exact LP values for $\phi_{\mathrm{OH}}$ at $n=1$, all-$n$ value checks, $\phi_{\mathrm{rect}}$ values on all required products, monotonicity counterexample, three fixed-seed random validity/submultiplicativity checks.
- [`results/convex_corner_candidates_results.json`](results/convex_corner_candidates_results.json): reflection-mixture scalar gates and the $\overline K_2$/$P_6$ Gate-1 failures, exact local-saturation radii and the $C_5^2$ C2 falsifier.

No GPU, no external solver beyond local HiGHS for the LPs, no shared solver output is trusted. The numerical values in the critical rational arguments are exact; LP values are cross-checked by primal/dual status and rounded identities. The theta-controlled follow-up is floating-point only and is explicitly labelled.

The independent theory audit is in [`notes/theory_audit.md`](notes/theory_audit.md), with its own independent LP/SDP/sixty-digit checks; the independent code audit is in [`notes/independent_audit.md`](notes/independent_audit.md).

---

## 5. Literature verification and corrections to the local map

Primary sources were fetched and checked independently; the full source ledger is [`notes/literature_sources.json`](notes/literature_sources.json) and the narrative is [`notes/literature.md`](notes/literature.md).

- **Vrana (2019, arXiv:1903.01857):** exact (P1)–(P4), Theorem 1.2 (converse), Prop. 4.2 (complement inequality), support localization, and Prop. 5.11/perfect-graph facts were verified. The paper lists no $C_7$ value and constructs no point below $\vartheta$.
- **de Boer–Buys–Zuiddam (arXiv:2404.16763v2, 13 Jun 2026):** asymptotic spectrum distance; new quantitative lower bound only for $C_{15}$ ($\Theta(C_{15})\ge2842^{1/4}$); no new $C_7$ bound or classical spectral point.
- **Mghirbi–Douglas (arXiv:2610.20775, 14 Oct 2026):** a continuum $\vartheta_\alpha$, $0\le\alpha\le2$, in the **entanglement-assisted** spectrum; it is nondecreasing from $\vartheta$ and dominates $\vartheta$ pointwise. Their text says explicitly that it does not improve $\Theta_*\le\vartheta$; there are zero occurrences of $C_7$/$C7$/odd cycles. It is not a classical $\Delta(\mathcal G)$ point below $\vartheta$.
- **Yinan Li (arXiv:2612.15316, 9 Dec 2026):** constructs $O$ and $O_p$ ($1\le p<\infty$) in the entanglement-assisted spectrum; strict separation is on the McLaughlin graph and $Q^-(5,q)$ point graphs, not on $C_7$. The local map's sentence that “$O_p$ starts at $\vartheta_2=\Sigma(C_7)$” conflates Li's $O_p$ with Mghirbi–Douglas's $\vartheta_2$; no such statement is in Li. The value $O_p(C_7)=3.5$ is a local numerical/conjectural lock (Conjecture 37-C1 open), not a theorem of Li.
- **Mergen, “Tighter Bounds on the Smallest Superadditive Pair…” (author-site preprint, draft Dec 15 2026, updated Dec 19; not on arXiv, marked “Pending Lean validation”, public preview 4/19 pages):** the verified abstract gives $12\le s^*\le28$, $n_0\le14$, $n_\vartheta\le13$, and the implication $s^*\ge15\Rightarrow\Theta(C_7)=\vartheta(C_7)$ (contrapositive: a gap implies $s^*\le14$). The stronger wording in the local map — an equivalence and the specific pair $(C_7,\overline{C_7})$ — was **not located** in the verified abstract/preview and should not be quoted as a theorem. The map's date “Dec 16” is also unconfirmed (the page says updated Dec 19; citation draft Dec 15).
- **$\alpha^*(C_7^{\boxtimes2})$:** remains open between $10$ and $11$ in visible sources. Beigi's $\alpha^*(G)\le\vartheta(G)$ gives the upper bound $11$; no external source found decides it. This campaign did not run that finite POVM search.
- **No `exp90` script/data was found** in the workspace; only its summary in the local map. The §2 scalar consequences were independently re-derived and agree. Any further LP inequalities attributed to exp90 remain unverified.

Corrections to carry back to `MASTER_OBSTRUCTION_MAP_2026-12-20.md` (left untouched here):
1. At $x=3.25884$, $0.102996\ldots$ is a **lower** forced jump, not an “up to” upper value; upper end is $\log_2(7/6)$ (or $\log_2(\sqrt5/2)$ under $f(C_5)=\sqrt5$).
2. The $P_6$ anchor needs the strong-splitting/balanced-code step, not just “proper induced subgraphs are perfect.”
3. The attribution to Yinan Li of “$O_p$ starts at $\vartheta_2=\Sigma$” is a conflation; the $O_p(C_7)=3.5$ lock is local/numerical.
4. The Mergen equivalence and the concrete pair claim are unverified; date and publication status should be updated.
5. The exp90 derivation file is absent; label its extra claims as derived-summary, not code-verified.

---

## 6. Claims ledger

| Claim | Status | Evidence | Independent check | Calibration |
| :--- | :--- | :--- | :--- | :--- |
| No candidate found here gives $\Theta(C_7)<\vartheta(C_7)$; corridor unchanged | proved (negative campaign result) | all candidate gates below; no surviving point | theory audit and code audit notes | $C_5$ retained where required; no over-kill claimed |
| $\vartheta$ values, product $7$, jumps $j(\vartheta)=0.1452066772$, $\bar j(\vartheta)=0.0771857441$ | computer-assisted / exact arithmetic | sixty-digit derivation in theory_audit §2.1; local Lean | theory-auditor independent | matches certified $\vartheta$ formula |
| Universal $P_6$ values $F(C_7,u_S)=\log_2 3$, $F(\overline C_7,u_S)=\log_2 2$ | proved (written proof) | balanced $k$-fold code + Vrana Prop. 5.11; theory_audit §2.3 | theory-auditor and lit-scout re-derivation | six-vertex perfect anchors |
| Jump identity $j+\bar j=\log_2(7/6)+\log_2(xy/7)$ and window; $0.103$ is a lower bound | proved (written proof) | Vrana Prop. 4.2 + anchor | theory-auditor | agrees with map except direction |
| Scalar Vrana cone admits a beating tuple | derived (scalar feasibility only) | theory_audit §3.4 | independent arithmetic | not a realized spectral point |
| Rank homotopy $C_a$ fails Gate 1 for all $a>0$ | proved / exact arithmetic | identities in §3.1; script exits 0 | independent auditor rerun | at $a=2/5$, C5/C7/complement pass but all three products fail |
| Theta-controlled homotopy fails submultiplicativity on $C_7^3\boxtimes C_7^3$ (sample) | numerical + certified $lpha$ bounds | script section 4b; $f(C_7^6)\ge1109>1089=f(C_7^3)^2$ | code-auditor rerun | floating-point threshold, large margin |
| $\phi_{\mathrm{OH}}$ n=1 values and all-n collapse theorem | proved (written) + exact LP at n=1 | theory_combinatorial Thm A1, script checks | code-auditor independently | C5 gate fails; products fail |
| $\phi_{\mathrm{rect}}$ values and monotonicity counterexample | computer-assisted exact LP + written proof of validity/submultiplicativity | script outputs; $P_4$ vs $2K_1$ | code-auditor independent | passes scale gates but $7>\vartheta$; not spectral |
| Reflection mixture $F_t$: scalar window passes for $0<t\le0.03953$ | exact closed-form arithmetic | §3.4; `verify_convex_corner_candidates.py` at $t=.01$ | code-auditor rerun | Gate 2/3 pass; Gate 1 normalization and $P_6$ validity fail |
| Local saturation $C_{\rm loc}$: radii $1/2,1/3,1/2$; C2 fails on $C_5^2$ | exact rational LP + rational falsifier | §3.5; convex-corner script | code-auditor rerun | Gate 2 already fails ($2<\sqrt5$) |
| Literature status: no verified classical spectral point below $\vartheta(C_7)$ | verified literature search | literature.md/source JSON | lit-scout; primary URLs | 2026 continuum is entanglement-assisted |
| `exp90` script absent; local-map extensions unverified/corrected | repository search + primary-source check | grep hits only map; literature notes | lit-scout + theory-auditor | no claim of theorem |

---

## 7. Log

- **12:32–12:43 bootstrap:** read `RESULTS.md`, master map, live state, generated research index; `research_index.py --check` passed; the only pre-existing tree change was the untracked map. Created campaign through the registry; used a path-patched archive-search wrapper because the script hard-codes `/home/callard/shannon`.
- **12:43–12:48 literature and theory audit:** lit-scout verified primary sources, corrected the $O_p$ attribution and Mergen status; theory-auditor reproduced every §2/§4 number, found the $0.103$ direction error, supplied the balanced-code $P_6$ proof, and confirmed no scalar contradiction.
- **12:43–12:50 lead rank homotopy:** defined $C_a$, derived exact vertex-transitive formulas, found the universal $a>0$ Gate-1 failure, wrote and ran `verify_rank_homotopy.py`; added the theta-controlled repair refutation.
- **12:47–12:52 combinatorial invention:** defined and analyzed $\phi_{\mathrm{OH}}$ and $\phi_{\mathrm{rect}}$; proved all-n collapse and rectangle validity/submultiplicativity; recorded values and monotonicity counterexample.
- **12:48–12:52 convex-corner invention:** defined the complement-reflection theta mixture $F_t$ and the local perfect-subgraph saturation corner $C_{\rm loc}$; derived their scalar window, exact failures and C2 falsifier.
- **12:52–12:53 executable gate reruns:** wrote `verify_combinatorial_candidates.py` and `verify_convex_corner_candidates.py`; all three scripts exit 0 under `python3 -B -W error` with `CUDA_VISIBLE_DEVICES=""`; results JSON written.
- **12:53 onward independent audit:** code-auditor independently reran the gate scripts and checked the critical arithmetic/literature claims; see [`notes/independent_audit.md`](notes/independent_audit.md).
- **End:** no corridor movement, no new spectral point; campaign closed.

---

## 8. Closing summary and next work

**What changed.** No bound moved. The diagnostic map gains five concrete negative candidate results and several corrections: the $P_6$ anchor needs the balanced-code/splitting step; the $0.103$ number is a forced lower jump at $x=3.25884$; the $O_p$/Mergen map wording needs qualification. The key structural fact is now explicit from two independent derivations: a beating point must be a new extreme point with crossed corners
$C_f(C_7)\supsetneq\mathrm{TH}(\overline{C_7})$ and $C_f(\overline{C_7})\subsetneq\mathrm{TH}(C_7)$, compatible with all strong products. Every naive enlargement (rank homotopy, theta-controlled repair), every odd-hole-only LP, the reflection mixture despite passing the scalar window, the local saturation corner, and every known convex mixture either fails a required product (at C5², C7², C7×bar or C7^6) or collapses back to a known point.

**What a next campaign should try (only if it has a genuinely new object).**
1. Construct a tensor-compatible corner family with the crossed behavior above. Test (Vrana C2) on $C_7^n\boxtimes\overline{C_7}^m$ for several $(n,m)$ before any large computation; the $n=1$ shadow $xy\ge7$ is necessary but very weak.
2. Any graph-dependent parameter used to repair C5² must also stay sound at $C_7^3$ ($\alpha=33$) and $C_7^4$ ($\alpha\ge108$); the theta-controlled attempt shows that fitting C5² alone is not enough.
3. Do not quote finite-$n$ odd-hole values or rectangle covers as spectral points. The exact all-$n$ closures in §3.2–3.3 already show why.
4. The open finite question $\alpha^*(C_7^{\boxtimes2})=10$ or $11$ remains untouched; a size-11 entanglement-assisted witness would put $\Theta^*(C_7)\ge\sqrt{11}=3.31662479$, useful only for the quantum comparison, not for a classical spectral point.

**Honest status:** no theorem proving or refuting $\Theta(C_7)<\vartheta(C_7)$; no unverified claim of a new spectral point.
