# p1d-w3 — Statistical mechanics / cluster expansions: Vrana asymmetry on $C_7$ vs $\overline{C_7}$

**Agent:** `p1d-w3` · **Pod:** `pod1_transplant` · **Subteam:** `statistical_mechanics`
**Date:** 2026-12-20 · **Directory:** `runs/round1/pod1_transplant/subteams/statistical_mechanics/agents/p1d-w3/`

## 0. One-screen verdict

- **Survivor: none.** All five statistical-mechanics-inspired Species-2 candidates are **KILLED** by the shared 60-second gate.
- **Gate schema:** all `gate_result.json` files are fresh under `GATE_VERSION = 2026-12-20-v5`: Species 2 now requires **14 values** (the previous 9 plus `P3, C4, P6, C9, Pet`), gate0 alpha/Theta lower anchors (`P3>=2, C4>=2, P6>=3, C9>=4, Pet>=4, C5_sq>=5, C7>=3.258840066218353, C7_sq>=10, C7_x_Cbar7>=7`) and strict Gate-3 margin $10^{-9}$. Every evaluator now emits all 14 keys; the new exact polynomials are $I_{P_3}=1+3\lambda+\lambda^2$, $I_{C_4}=1+4\lambda+2\lambda^2$, $I_{P_6}=1+6\lambda+10\lambda^2+4\lambda^3$, $I_{C_9}=1+9\lambda+27\lambda^2+30\lambda^3+9\lambda^4$, $I_{\mathrm{Pet}}=1+10\lambda+30\lambda^2+30\lambda^3+5\lambda^4$.
- **Primary candidate:** hard-core free-energy functional $F_\lambda(G)=\log I_G(\lambda)/\log(1+\lambda)$ at $\lambda=500$ (`candidate/`). It passes Gate 1 validity, Gate 2, Gate 3, and complement duality, and lands on the *correct side* of the 7th-vertex curvature-asymmetry test, but **fails Kronecker submultiplicativity on $C_5^{\boxtimes 2}$ and $C_7^{\boxtimes 2}$** (`gate_result.json`: `passed: false`, failed `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq`).
- **No fugacity $\lambda\in(0,\infty)$ works.** Exact high-precision root isolation:
  - Gate 3 ($F_\lambda(C_7)<\vartheta(C_7)$) requires $\lambda>\lambda_{C_7}=453.268090160406\ldots$
  - Gate 2 ($F_\lambda(C_5)\ge\sqrt5$) requires $\lambda\le\lambda_{C_5}=908.622715756840\ldots$
  - $C_5^{\boxtimes 2}$ submultiplicativity requires $\lambda\le 57.911386495784\ldots$ (defect positive above)
  - $C_7^{\boxtimes 2}$ submultiplicativity requires $\lambda\le 169.341684861048\ldots$
  - $C_7\boxtimes\overline{C_7}$ submultiplicativity requires $\lambda\le 1221.738723604132\ldots$
  Hence the Gate-2+Gate-3 window $[453.268\ldots,\,908.623\ldots]$ lies strictly above the submultiplicativity ceilings: **empty feasible set**.
- **Independent exact obstruction for every $\lambda>0$:** $I_{\overline{C_7}}(\lambda)-I_{C_5}(\lambda)=2\lambda+2\lambda^2>0$, so $F_\lambda(\overline{C_7})>F_\lambda(C_5)$ for every $\lambda>0$, violating the exact co-homomorphism $C_5\to\overline{C_7}$ which forces $\phi(\overline{C_7})\le\phi(C_5)$.
- **Secondary kills** (each with own manifest/evaluate/output/gate_result under `candidates/`): geometric $\vartheta$–$F_{\rm HC}$ mixture (fails $C_5^2,C_7^2$ by the **θ-cancellation lemma**); third-order Mayer/Ursell cluster truncation ($C_7=6.4876$); Lee–Yang zero-radius functional ($C_7=11.4058$); first Mayer virial ($C_7=5.0818$, negative on products).

## 1. What was read (mandatory first actions)

- `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/COMMON_BRIEF.md`
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–28, §4 Vrana signature, §5 Target (b))
- campaign `README.md` and `checks/README.md`, `checks/verify_candidate.py`, `checks/exclusion_buckets.json`, submission/species-2 templates.
- Prior art via `ssh wick ... scripts/archive_search.py` (queries listed in `submission.json` and §6): Vrana, asymptotic spectrum, co-homomorphism, Haemers, fractional clique cover, Schrijver theta, curvature asymmetry, W32.3, complement duality, hard-core pressure, independence polynomial, Lee–Yang zeros, cluster expansion, polymer gas, free energy.

**Claimed Nov 2026 VP≠VNP flat-vs-contracting dichotomy:** not used as a premise. Web search returned only secondary/announcement material (a Zenodo note dated 2026-11-28 and an `anthropics/formal-math` "VP ≠ VNP over every field" paper page distinguishing flat and contracting hypotheses), not a verifiable primary proof text for the graph-spectrum analogue. Nothing below depends on it; only the Vrana-side asymmetry (flat boundary point $\vartheta$ vs contracting curvature of a candidate) is tested.

## 2. Exact objects computed

### 2.1 Independence polynomials (exact integer arithmetic)

Independence polynomial $I_G(\lambda)=\sum_{k} i_k\lambda^k$ (low-to-high coefficients):

| graph | $I_G(\lambda)$ |
|---|---|
| $\overline{K_2},\overline{K_3},\overline{K_4}$ | $(1+\lambda)^2,(1+\lambda)^3,(1+\lambda)^4$ |
| $C_5$ | $1+5\lambda+5\lambda^2$ |
| $C_7$ | $1+7\lambda+14\lambda^2+7\lambda^3$ |
| $\overline{C_7}$ | $1+7\lambda+7\lambda^2$ |
| $C_5^{\boxtimes 2}$ | $1+25\lambda+200\lambda^2+600\lambda^3+575\lambda^4+10\lambda^5$ |
| $C_7^{\boxtimes 2}$ | $1+49\lambda+980\lambda^2+10388\lambda^3+63553\lambda^4+229908\lambda^5+486668\lambda^6+576856\lambda^7+346381\lambda^8+81095\lambda^9+980\lambda^{10}$ |
| $C_7\boxtimes\overline{C_7}$ | $1+49\lambda+833\lambda^2+6027\lambda^3+19257\lambda^4+25823\lambda^5+11515\lambda^6+14\lambda^7$ |
| $P_3$ | $1+3\lambda+\lambda^2$ |
| $C_4$ | $1+4\lambda+2\lambda^2$ |
| $P_6$ | $1+6\lambda+10\lambda^2+4\lambda^3$ |
| $C_9$ | $1+9\lambda+27\lambda^2+30\lambda^3+9\lambda^4$ |
| Pet (Petersen) | $1+10\lambda+30\lambda^2+30\lambda^3+5\lambda^4$ |

The three strong-product polynomials are computed by the exact transfer matrix $\operatorname{tr}(A^n)$ over the independent-set state space of the second factor, $A_{S,S'}(\lambda)=\lambda^{|S'|}$ iff $S'\cap N_H[S]=\varnothing$. **Checks:** $C_7^{\boxtimes 2}$ coefficients equal the recorded prior vector exactly (10/10 coefficients); $C_5^{\boxtimes 2}$ equals an independent recursive independent-set counter (`brute_force_c5_sq`, no transfer matrix); the five gate-v5 new polynomials ($P_3,C_4,P_6,C_9$, Petersen) equal direct enumeration over all vertex subsets (`new_polys_direct`, flag `new_polys_P3_C4_P6_C9_Pet_match_direct_enumeration: true`). Graph data: $|E(C_5^2)|=100$, $|E(C_7^2)|=196$, $|E(C_7\boxtimes\overline{C_7})|=343$ via $|E(G\boxtimes H)|=n_Ge_H+n_He_G+2e_Ge_H$. $\alpha(C_5^2)=5$, $\alpha(C_7^2)=10$, $\alpha(C_7\boxtimes\overline{C_7})=7$.

### 2.2 Exact Vrana constraints on $C_7$ vs $\overline{C_7}$ (map §4, re-derived)

Let $\phi$ be any point of Vrana's asymptotic spectrum $\Delta(\mathcal{G},\le)$ (monotone under graph homomorphisms: $\hom(G,H)\Rightarrow\phi(H)\le\phi(G)$; multiplicative under $\boxtimes$; $\phi(K_1)=1$).

1. **Co-homomorphism chain.** Explicit homomorphisms exist: $C_7\to C_5$ (closed walk $0,1,2,3,4,0,1,0$ of length 7), $C_5\to\overline{C_7}$ (closed walk $0,2,4,0,2,0$ using the triangle $0$-$2$-$4$), hence
   $$\phi(\overline{C_7})\le\phi(C_5)\le\phi(C_7).$$
2. **Complement duality.** $\phi(C_7)\phi(\overline{C_7})\ge 7$ (since $\alpha(C_7\boxtimes\overline{C_7})=7$ and $\boxtimes$-submultiplicativity).
3. **Squeeze.** If $\phi(C_7)<\vartheta(C_7)=3.3176672073940954$ then
   $$\frac{7}{\phi(C_7)}\le\phi(\overline{C_7})\le\phi(C_5)\le 2.5,\qquad \phi(C_7)\ge\Theta(C_7)\ge 3.258840066218353\ \text{(Lean)}\ (3.2588407547461085\ \text{audited }d=700).$$
   At $\phi(C_7)=3.2588407547461085$: $\phi(\overline{C_7})\ge 2.148003\ldots$; tight $C_5$ calibration caps it at $\sqrt5=2.236067977499790$. (Map §4 also records a sharper upper cap $2.33333$ at the Lean endpoint; our own co-homomorphism derivation gives only $\le\phi(C_5)\le2.5$. No kill below uses the $2.33333$ cap.)
4. **7th-vertex curvature asymmetry.** Every proper induced subgraph of $C_7$ and $\overline{C_7}$ is perfect, so every spectral point agrees on the uniform distribution on $V\setminus\{v\}$: $F(C_7,P_6)=\log_2 3=1.5849625\ldots$, $F(\overline{C_7},P_6)=\log_2 2=1$. With $u$ uniform on 7 vertices define $\Delta_f(G)=F_f(G,u)-F_f(G,P_6)=\log_2(\phi(G)/\alpha(G-v))$:
   - Lovász $\vartheta$: $\Delta_\vartheta(C_7)=0.145206677\ldots$, $\Delta_\vartheta(\overline{C_7})=0.077185744\ldots$, sum $=\log_2(7/6)=0.222392421\ldots$ exactly.
   - Any point with $\phi(C_7)<\vartheta(C_7)$ must be **more concave on $C_7$**: $\Delta_\phi(C_7)<0.145206677$ (down to $\ge0.119396$ at $3.25884$), and **less concave on $\overline{C_7}$**: $\Delta_\phi(\overline{C_7})>0.077185744$ (at $3.25884$ complement duality forces $\ge0.102996$, capped at $\le0.160964$ if $\phi(C_5)=\sqrt5$).
5. **W32.3 window.** $(\phi(C_7),\phi(\overline{C_7}))\in[3.258840\ldots,\vartheta_7)\times(2.109916264\ldots,\sqrt5]$ for a $\sqrt5$-tight point; only the diagonal of $C_7\boxtimes\overline{C_7}$ pins the corner at $\vartheta_7$ if $C(\overline{C_7})=\operatorname{TH}(C_7)$ (map §5 Target (b)).

## 3. Statistical-mechanics candidates and gate verdicts

The shared gate was run exactly as prescribed (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error .../checks/verify_candidate.py --manifest <manifest> --json-out <gate_result.json>`). All gate runs exit 2 with `passed: false`; per-candidate evaluators run in 0.05–0.59 s.

### 3.1 Primary: hard-core free-energy / Mayer-cluster functional (`candidate/`)

$$\phi_\lambda(G)=F_\lambda(G)=\frac{\log I_G(\lambda)}{\log(1+\lambda)},\qquad \lambda>0 .$$

It is the hard-core pressure normalised by the empty-graph value: $I_{\overline{K_m}}(\lambda)=(1+\lambda)^m\Rightarrow \phi_\lambda(\overline{K_m})=m$ **exactly**. $\log I_G(\lambda)=\sum_{k\ge1}\kappa_k(G)\lambda^k$ is the Mayer/Ursell cluster expansion.

**Values at $\lambda=500$** (`candidate/output.json`, `candidate/gate_result.json`):

| key | value | gate | margin |
|---|---|---|---|
| Kbar_2, Kbar_3, Kbar_4 | 2, 3, 4 | Gate 1 validity | exact |
| C5 | 2.258572070039 | Gate 2 ($\ge\sqrt5=2.236067977500$) | $+0.022504$ |
| C7 | 3.312696689467 | Gate 3 ($<\vartheta_7=3.317667207394$) | $+0.004971$ |
| Cbar7 | 2.312696781020 | Gate 3 ($>\vartheta(\overline{C_7})=2.109916264175$) | $+0.202781$ |
| C5_sq | 5.386330549582 | submult. ($\le\phi(C_5)^2=5.101147795560$) | **excess $+0.285183$ — FAIL** |
| C7_sq | 11.129545439921 | submult. ($\le\phi(C_7)^2=10.973959356407$) | **excess $+0.155586$ — FAIL** |
| C7_x_Cbar7 | 7.579179700282 | submult. ($\le\phi(C_7)\phi(\overline{C_7})=7.661262970227$) | excess $-0.082083$ — pass |
| P3 | 2.000320117192 | gate0 ($\ge2$) | $+0.000320$ — pass |
| C4 | 2.111498971829 | gate0 ($\ge2$) | $+0.111499$ — pass |
| P6 | 3.222837645532 | gate0 ($\ge3$) | $+0.222838$ — pass |
| C9 | 4.353229560005 | gate0 ($\ge4$) | $+0.353230$ — pass |
| Pet | 4.259530389631 | gate0 ($\ge4$) | $+0.259530$ — pass |

Complement product $\phi(C_7)\phi(\overline{C_7})=7.661262970227\ge7$ passes; the Gate-3 margins ($+0.004971$ on $C_7$, $+0.202781$ on $\overline{C_7}$) clear the v5 $10^{-9}$ strict requirement, and all nine gate0 anchors pass. Gate verdict (`2026-12-20-v5`): **failed checks `["gate1.submultiplicative.C5_sq","gate1.submultiplicative.C7_sq"]`, `passed:false`.**

**Curvature asymmetry check at $\lambda=500$:** $\Delta(C_7)=\log_2(3.312696689467/3)=0.143044<0.145207$ and $\Delta(\overline{C_7})=\log_2(2.312696781020/2)=0.209576>0.077186$. So the candidate sits on the **correct side** of the 7th-vertex curvature-asymmetry requirement; that test does **not** kill it. The killers are elsewhere:

- **Exact monotonicity obstruction (all $\lambda>0$):** $I_{\overline{C_7}}(\lambda)-I_{C_5}(\lambda)=(1+7\lambda+7\lambda^2)-(1+5\lambda+5\lambda^2)=2\lambda+2\lambda^2>0$, so $\phi_\lambda(\overline{C_7})>\phi_\lambda(C_5)$ for every $\lambda>0$, violating the co-homomorphism $C_5\to\overline{C_7}$ ($\phi(\overline{C_7})\le\phi(C_5)$). E.g. at $\lambda=500$: $2.3126968>2.2585721$.
- **Kronecker submultiplicativity / Gate-3 squeeze (numeric high precision):** the Gate-2+Gate-3 feasible interval is $[\lambda_{C_7},\lambda_{C_5}]=[453.268090160406,\,908.622715756840]$; on it the $C_5^{\boxtimes2}$ defect is $>0$ because it is already positive for all $\lambda>\lambda_* =57.911386495784$ (and the $C_7^{\boxtimes2}$ defect for all $\lambda>169.341684861048$). Hence **no $\lambda>0$ passes**: the hard-core free-energy family is killed. This reproduces and sharpens prior `cycle4_banach` §2.1 ($\lambda^*=57.9114$, $F(C_7;\lambda^*)=3.4732$).

**Gate-3 window vs thresholds** (float; high-precision strings in `output.json`):

| threshold | $\lambda$ |
|---|---|
| $F_\lambda(C_5)=\sqrt5$ (upper end of Gate 2) | 908.622715756840 |
| $F_\lambda(C_7)=\vartheta_7$ (lower end of Gate 3) | 453.268090160406 |
| $F_\lambda(\overline{C_7})=\vartheta(\overline{C_7})$ | 48,815,997.246127 |
| $C_5^2$ submultiplicativity defect $=0$ | 57.911386495784 |
| $C_7^2$ submultiplicativity defect $=0$ | 169.341684861048 |
| $C_7\boxtimes\overline{C_7}$ submultiplicativity defect $=0$ | 1221.738723604132 |

The interval $[453.268,908.623]$ is non-empty but entirely above $57.9114$ and $169.3417$; submultiplicativity fails throughout. At $\lambda=57.911386495784$, $F(C_7)=3.4732\ldots>\vartheta_7$ (so relaxing Gate 3 to the largest submultiplicative $\lambda$ does not help).

### 3.2 Secondary kills (each retained under `candidates/<name>/`)

All five candidate evaluators emit the full 14-key v5 schema; their `gate_result.json` all report `gate_version: 2026-12-20-v5`, `passed: false`. New-graph values (v5 additions): theta-HC mixture P3=2.000160, C4=2.054993, P6=3.109423, C9=4.356658, Pet=4.127726; cluster truncation P3=2.843348, C4=3.707194, P6=5.623743, C9=8.341187, Pet=9.058144; Lee-Yang P3=5.236068, C4=6.828427, P6=10.242641, C9=15.517541, Pet=22.080588; first Mayer virial P3=2.451933, C4=2.903865, P6=4.629831, C9=6.533697, Pet=5.889494 (its gate0 failures are the negative $C_5^2,C_7^2,C_7\boxtimes\overline{C_7}$ values, not the new graphs).

| candidate dir / id | definition | key values | gate failures (shared verifier) |
|---|---|---|---|
| `theta_hc_mixture` / `P1D-W3-THETA-HC-MIX-S05` | $\phi_s(G)=\vartheta(G)^{1-s}F_{500}(G)^s$, $s=\tfrac12$ | $C_5=2.24729185$, $C_7=3.31518102$, $\overline{C_7}=2.20898089$, $C_5^2=5.18957154$, $C_7^2=11.06806073$, cross $=7.28383538$ | `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq` |
| `cluster_trunc3` / `P1D-W3-CLUSTER-TRUNC3-LAM01` | $\phi=\sum_{k=1}^3\kappa_k\lambda^k/\log(1+\lambda)$, $\lambda=0.1$ | $C_5=4.63399259$, $C_7=6.48758962$, $\overline{C_7}=6.19381198$, $C_5^2=22.90766147$, $C_7^2=44.89901648$, cross $=59.29412099$ | all three `gate1.submultiplicative.*`, `gate3.C7_below_vartheta` |
| `leeyang_radius` / `P1D-W3-LEEYANG-RADIUS` | $\phi(G)=\alpha(G)/r(G)$, $r(G)=\min\{|z|:I_G(z)=0\}$ | radii $r(C_7)=0.26302377$, $r(\overline{C_7})=0.17267316$; $C_5=7.23606798$, $C_7=11.40581321$, $\overline{C_7}=11.58257569$, $C_5^2=63.35009402$, $C_7^2=136.70479289$, cross $=149.39504897$ | all three `gate1.submultiplicative.*`, `gate3.C7_below_vartheta` |
| `mayer_virial1` / `P1D-W3-MAYER-VIRIAL1-LAM05` | $\phi(G)=\lvert V\rvert-\lvert E\rvert(\lambda/(1+\lambda))^2/\log(1+\lambda)$, $\lambda=0.5$ | $C_5=3.62983141$, $C_7=5.08176397$, $\overline{C_7}=3.16352795$, $C_5^2=-2.40337180$, $C_7^2=-4.71060874$, cross $=-44.99356529$ | `gate0.known_lower_bound.C5_sq`, `gate0.known_lower_bound.C7_sq`, `gate0.known_lower_bound.C7_x_Cbar7`, `gate3.C7_below_vartheta` |

**θ-cancellation lemma (proved, written proof).** If $\vartheta$ is multiplicative on the graphs in question (true here: vertex-transitive factors) and $\phi_s(G)=\vartheta(G)^{1-s}F_\lambda(G)^s$, then $\phi_s(G\boxtimes H)\le\phi_s(G)\phi_s(H)\iff F_\lambda(G\boxtimes H)\le F_\lambda(G)F_\lambda(H)$: $\vartheta$ cancels. Thus no $s>0$ repairs the $F_{\rm HC}$ submultiplicativity defect; $s=0$ is $\vartheta$ itself, which passes submultiplicativity but fails the strict inequalities at $C_7,\overline{C_7}$ ($\phi=\vartheta$). The mixture at $s=\tfrac12$ does repair the *monotonicity* violation ($\phi(\overline{C_7})=2.20898<\phi(C_5)=2.24729$; crossover at $s^*=0.710326$), but still fails $C_5^2$ and $C_7^2$.

## 4. Proved vs numerical vs killed (status vocabulary)

- **proved (written proof):**
  - $F_\lambda(\overline{K_m})=m$ for all $m,\lambda>0$; $\lambda\mapsto F_\lambda(G)$ strictly decreasing from $|V(G)|$ (as $\lambda\to0^+$) to $\alpha(G)$ (as $\lambda\to\infty$) for each of the nine graphs (checked algebraically via degree/leading coefficient of $I_G$).
  - $F_\lambda(\overline{C_7})>F_\lambda(C_5)$ for all $\lambda>0$ (identity $I_{\overline{C_7}}-I_{C_5}=2\lambda+2\lambda^2>0$), hence failure of Vrana monotonicity for every fugacity.
  - θ-cancellation lemma (equivalence of submultiplicativity defects).
  - Exactness of the strong-product transfer matrix formula $I_{G\boxtimes H}(\lambda)=\operatorname{tr}(A^n)$ for $G=C_n$.
  - Edge count $|E(G\boxtimes H)|=n_Ge_H+n_He_G+2e_Ge_H$.
- **computer-assisted (exact arithmetic):** integer independence polynomials of $C_5^{\boxtimes2},C_7^{\boxtimes2},C_7\boxtimes\overline{C_7}$ and of $P_3,C_4,P_6,C_9,\mathrm{Pet}$; cross-check against recorded $C_7^{\boxtimes2}$ vector, independent recursive $C_5^{\boxtimes2}$ counter, and direct subset enumeration for the five v5 new graphs; exact zero-pattern/monotonicity identities.
- **numerical (high-precision, deterministic):** root isolation of $\lambda_{C_7},\lambda_{C_5},\lambda_{\overline{C_7}}$ and the three submultiplicativity thresholds (60-digit `Decimal`, bisection); gate margins; Lee–Yang radii via Durand–Kerner (residuals $\le 10^{-6}$ absolute on integer polynomials of norm $\sim10^{12}$, radii agree with NumPy `roots` to 1e-13); monotonicity/positivity of defects on the stated intervals checked numerically.
- **killed:** all five candidates above under gate `2026-12-20-v5` (`passed:false`), plus the hard-core family for every $\lambda>0$. v5 verdicts unchanged in substance: primary and theta-mixture fail `gate1.submultiplicative.C5_sq` and `gate1.submultiplicative.C7_sq`; cluster truncation and Lee-Yang fail those plus `gate1.submultiplicative.C7_x_Cbar7` and `gate3.C7_below_vartheta`; first Mayer virial fails the three negative gate0 product anchors and `gate3.C7_below_vartheta`.
- **survivor:** none.

## 5. Candidate definitions in one place

- **Primary / `candidate/`:** $\phi(G)=\log I_G(500)/\log(501)$; `candidate/evaluate.py` (stdlib only, deterministic, 0.104 s under the shared verifier); `candidate/output.json`; `candidate/gate_result.json` (`passed:false`, 2 failed checks); `candidate/manifest.json` (id `P1D-W3-HC-FUGACITY-500`).
- Secondary dirs `candidates/<name>/{manifest.json,evaluate.py,output.json,gate_result.json}` exactly as in §3.2.
- Main evidence: `script.py` → `output.json` (run 1.8 s, pure stdlib, deterministic; contains exact polynomials, verification flags, Vrana signature numbers, thresholds, values, gate reproduction, candidate summaries, kill list).

## 6. Prior art and closed-bucket audit

- **Closest buckets:** 28 (Lee–Yang zeros / independence polynomial), 1 (volume/nonnegative packing → fractional clique cover floor 3.5), 7 (entropic). None of the five candidates is a fixed-level Lasserre/Terwilliger SDP, an $\ell_2$/Hilbert/PSD relaxation, a field/submodular Haemers rank, a degree-2 RLT/Shor LP, or a scalar 3-tensor functor. The specific closed assumption broken: the hardness upper bounds above $\vartheta$ arise from fixed-order moment/PSD or rank relaxations; here the exact nonlinear free energy (all independent sets) is used. It is nevertheless killed by the **Kronecker submultiplicativity axiom**, not by a bucket closure.
- **Direct prior hits:** `research/01_spectral_and_upper_atlas/c7_new_math/cycle4/banach/cycle4_banach.md` §2.1 (hard-core polynomial capacity $F_{\rm HC}$, exact $C_5^2$ crossover $\lambda^*=57.9114$, $F(C_7)=3.4732$; our numbers reproduce it); `research/08_open_exploration/2026-12-18_pan-math-synthesis/wave1/LEDGER.md` F19-C1 (naive per-dimension hard-core pressure diverges $+\infty$ because $\alpha_n\sim\Theta^n$); `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_STAT.md` W1-STAT-01..03 (pinning free energy; Lee–Yang/Newton degree test vacuous, lower bounds only); `research/05_exact_theta_stages/stage37_first_principles_reset/...` exact independence polynomials/Lee–Yang atlas. A prior **in-window** unproved candidate exists (`research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md` §"Galois-twisted Lovász candidate $F_c$": $F_c(C_7)=\vartheta^{1-c}r_2^c$, product 7, $C_5=\sqrt5$); it is neither statistical-mechanics nor proved and is not claimed here.
- **Archive queries used:** "Vrana asymptotic spectrum", "asymptotic spectrum co-homomorphism", "Haemers fractional clique cover", "Schrijver theta", "curvature asymmetry complement duality", "W32.3", "Lee-Yang zeros independence polynomial", "hard-core pressure partition function graph", "cluster expansion polymer gas Shannon capacity", "independence polynomial real-rooted C7", "asymptotic spectrum entropy relative entropy Vrana", "free energy graph capacity strong product", "complement squeeze 2.109916 2.236068 W32.3 window", "Vrana affine cone signature C7 complement", "flat contracting spectral point dichotomy", "2.14800 2.33333 Cbar7 squeeze", "Vrana signature exp90".

## 7. Falsifier / smallest runnable checks

- **Primary kill:** re-run `candidate/evaluate.py` and the shared verifier: any $\lambda>0$ with $F_\lambda(C_7)<\vartheta_7$ and $F_\lambda(C_5^{\boxtimes2})\le F_\lambda(C_5)^2$ would refute the no-$\lambda$ theorem; check `script.py` thresholds show the intervals are disjoint. To refute the monotonicity obstruction one would need $I_{\overline{C_7}}(\lambda)\le I_{C_5}(\lambda)$ at some $\lambda>0$, impossible since the difference is $2\lambda+2\lambda^2$.
- **Exact polynomials:** `python3 script.py` recomputes them and the flags `C7_sq_equals_recorded_prior_vector`, `C5_sq_equals_independent_recursive_counter` are `true`.
- **Any survivor claim:** none is made; a future candidate must pass `checks/verify_candidate.py` (v5) with `passed:true` (all five here exit 2, `gate_version: 2026-12-20-v5`).

## 8. Files written (inside this directory only)

```
submission.json
README.md
script.py
output.json
candidate/manifest.json
candidate/evaluate.py
candidate/output.json
candidate/gate_result.json
candidate/gate_stdout.json          (verbatim stdout of the shared verifier; same JSON as gate_result.json)
candidates/theta_hc_mixture/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/cluster_trunc3/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/leeyang_radius/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/mayer_virial1/{manifest.json,evaluate.py,output.json,gate_result.json}
make_extra_candidates.py            (generator for the four secondary candidate dirs; provenance)
```

No `__pycache__`, no binaries, no writes outside this agent directory.
