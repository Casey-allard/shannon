# Pod S / W3 Phase 35 — finite-state / KKT support-stratification assessment for all-n R2 positivity

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-174, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase35/pod_s_spectral/w3_finite_state_theory/` only |
| status | phase-35 complete; finite-state abstraction formalized; only4 centered support types but probability patterns/crystal moments vary; no uniform finite automaton/all-n certificate; KKT strata grow exponentially; barrier analysis |

## 1. Finite-state abstraction

For a crystal p uniform on K⊥ (hitting K≤F7^n dimk), differences D=D_n∩K⊥ with weights \(w(d)=u_1^{a(d)}\), a(d)=#nonzero coords. For a prefix u (fixed first i−1 difference symbols), conditional next symbol probabilities are
\[
P_i(\sigma\mid u)=\frac{W_{u,\sigma}}{W_u},\qquad
W_{u,\sigma}(u_1)=\sum_{\substack{d∈D:\\ d_{<i}=u,\ d_i=\sigma}}u_1^{a(d)},\quad C_i(u)=\sum_\sigma P_i(\sigma\mid u)^2.
\]
Here d_i∈{0,±1}; actual next symbols are {x_i−1,x_i,x_i+1}. Thus \(S_i(u)\subseteq\{-1,0,1\}\) has size≤3. Up to translation/reflection there are only **4 centered support types**:
1. `size1:{0}`,
2. `size2: adjacent center+end`,
3. `size2: distance2 endpoints`,
4. `size3: {-1,0,1}`.

A Markov/DP state would need both (S_i(u), normalized probability vector over next symbols), equivalently sibling weight ratios/subtree weight polynomials. The support type alone does **not** determine C_i: the same type can carry different probabilities. Baseline n9 (D39) trie:

| level | prefix states | max support | unique C values | support-type counts (states/mass) |
|---:|---:|---:|---:|---|
|1|1|3|1|full triple1/mass1|
|2|3|3|2|full1/.793; distance2 two states/.207|
|3|7|3|3|full1/.7285; size1 four/.1002; adjacent2/.1713|
|4|11|3|3|full1/.536; adjacent4/.2993; distance2 six/.1646|
|5|23|1|1|size1 23/mass1|
|6|23|3|3|full5/.7542; size1 12/.1002; adjacent6/.1456|
|7–9|39|1|1|size1 39/mass1|

Totals over states: full triple9 states, adjacent size2 12, distance2 size2 8, size1 156. Prefix-state counts **[1,3,7,11,23,23,39,39,39]**; unique C values per level **[1,2,3,3,1,3,1,1,1]** (up to exact duplicates).

**Finiteness per n:** u1 fixed algebraic root of u³−2u²−u+1=0; every subtree weight is an integer polynomial in u1 of degree≤remaining suffix m with coefficient sum≤#D≤3^m. Therefore for fixed finite n there are finitely many possible state polynomials/probability ratios. Crude bound: ≤(3^m+1)^{m+1} possible weight polynomials for suffix length m (far larger in practice); prefix nodes≤min(3^i,7^rank). Across all n, m and coefficients grow unbounded, so this is **not a finite automaton uniform in n**.

## 2. Product/rank1 crystal-dependent state growth

* Direct products K_{n+m}=K_n⊕K_m: D_{n+m}=D_n×D_m and prefix states factor; root transition splits into product; number of distinct state pairs multiplies. At block junction the next-symbol conditional law is the product of the two block states, so state set size is multiplicative in number of blocks.
* 15+3/shear extensions: \(D_{n+3}(\phi)=\{(d_n,d_3):d_3·L=0,d_n+\phi^T d_3∈K_n^\perp\}\); states depend on φ and on the coupled set, not captured by a fixed finite list of support types; there are7^{5·2}=7^{10} distinct shears at n18 for a dim5 K15, each possibly giving new subtree weight polynomials.
* Known minimizer supports already span p1:5, p2:21, H:49, p1³:125, p1⊗p2:105, p_outer n6:16807, H×H:2401, n9 crystal:117649, n12:7^8, n18:7^12. The state/probability landscape is crystal-dependent and grows.

## 3. KKT support-stratification route

P_n={p≥0,Wp=θ^{-n}1} (equivalently kerR_n∩Δ). Face strata are indexed by active zero coordinates (support subset); potential strata up to2^{7^n}, and observed supports span5 to7^{12}. Within a stratum KKT gives local stationarity/active-set conditions, but:
* KKT active zeros on p do not fix the conditional probabilities \(P_i(σ|u)\) or C_i. Same support type can be deterministic (C=1,gap0) or uniform over three symbols (C=1/3,gap ln3); the baseline already has up to3 distinct C values per level for the same support type.
* Global positivity requires quantitative bounds on **all** strata; local KKT in one face does not control other faces or barG class masses/moments.
* Finite support types cannot certify a uniform gap because gap magnitudes depend on continuous/rational probability ratios and target/R_J; support-only worst case includes deterministic branches with zero gap. KKT+support-type abstraction is therefore a **barrier**, not a proof, unless supplemented by universal mass/moment lower bounds (currently absent).

## 4. Can a DP certify uniform per-level gap / barG?

* **Fixed n:** in principle one could enumerate all reachable subtree weight-polynomial states across all hitting K and compute worst-case barG/R2 by DP over states; finite but enormous and crystal-set-dependent. No tractable bound at n≥9/12/18 was established; baseline n9 alone has39 trie states but the full set over all hitting K is far larger (w2 n6 had4228 hitting signed multisets; n9 dim3 spaces far more).
* **All n:** state space grows exponentially (coefficients≤3^m; product states multiply); no finite quotient/invariant finite automaton identified. Support-type count is constant (4) only at the level of subsets; probabilities/weight polys are not bounded to a finite set uniformly in n.
* **BarG/G3:** their certificate values at baseline rely on actual class masses and conditional μ_s,v_s (barG=.027110716433; G3=.027085087272). Support types alone cannot reproduce these; a DP would need quantitative moment bounds/universal inequalities across states, none proved. The n9 R2=.00629 tiny value is a crystal-specific near-cancellation (RJ=−.020823+gap .027113), not a universal support-type effect.

## 5. Candidate rigorous route / limits

1. A finite fixed-n state-DP could at best certify one n or a bounded family; would require canonicalizing subtree weight polynomials modulo GL2/coordinate symmetry and proving reachable-state enumeration. Not attempted/all-n.
2. Universal route would need a small set of state inequalities (e.g. per-state lower bound on gap contribution or mass-weighted variance/skew) valid for all reachable subtree weight polynomials; point-mass/deterministic states have zero gap, so bound must tie nonzero states to global target/RJ. No such inequality known.
3. Higher-moment/atomic envelopes (G3/barG) close positivity at tested n9 but are crystal-specific; to all-n need uniform moment/support bounds, absent.
4. Obstruction examples: deterministic size1 states everywhere (gap0); product states with repeated deterministic blocks add0 gap; shears can create new coupled states; KKT active set count exponential. Therefore finite-state/KKT stratification alone does **not** yield all-n R2≥c n or Rphi≥c n.

## 6. Files

* `scripts/01_finite_state.py` → `outputs/01_finite_state.json` — baseline trie state/support-type/C counts, state descriptors, state-count bounds, known supports, KKT/barrier assessment.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Analysis:** 4 centered support types; probability/C patterns have up to3 unique per baseline level; finite state only per n and grows exponentially; product/shear constructions multiply/change states; KKT strata exponential and active sets do not fix probability patterns. **No all-n finite-state/KKT certificate:** support-type abstraction loses mandatory mass/moment information; deterministic branches give zero gap; barG/G3 certificates crystal-specific; no uniform bound. Candidate fixed-n DP exists in principle but no tractable implementation/all-n argument. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
