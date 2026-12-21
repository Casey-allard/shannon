# W3 Phase-5 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-74, tree-6be26c8968d658d3). **Scope:** only `runs/phase5/pod_s_spectral/w3_h3_upper/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Proved general finite H3 upper bound (new theorem)

For all nonempty finite graphs \(G,H\),
\[
\boxed{\rho_2(G\boxtimes H)\ \le\ C(G,H)\,\rho_2(G)\,\rho_2(H),\qquad
C(G,H)=\min\!\Big(\frac{|V(G)|}{\rho_2(G)},\frac{|V(H)|}{\rho_2(H)}\Big)\le\min(|V(G)|,|V(H)|).}
\]
**Proof:** For feasible degree-4 pseudoexpectation \(\mu\) on \(G\boxtimes H\), fix \(v\in V(H)\) and set \(\nu_v(S)=\mu(S\times\{v\})\) for independent \(S\subseteq V(G)\), \(|S|\le2\). \(S\) independent in \(G\) implies \(S\times\{v\}\) independent in \(G\boxtimes H\); edge-containing unions map to edge-containing unions, so the moment matrix of \(\nu_v\) is a principal submatrix of \(\mu\)'s and is feasible on \(G\). Objective \(a_v=\sum_u\mu(\{(u,v)\})\le\rho_2(G)\). Symmetrically, fixing \(u\in V(G)\) gives feasible \(\eta_u\) on \(H\) with objective \(b_u\le\rho_2(H)\). The product objective is \(O=\sum_{u,v}\mu(\{(u,v)\})=\sum_v a_v=\sum_u b_u\), so \(O\le|V(H)|\rho_2(G)\) and \(O\le|V(G)|\rho_2(H)\). Dividing by \(\rho_2(G)\rho_2(H)>0\) gives \(C(G,H)\); \(\rho_2\ge\alpha\ge1\) gives \(C\le\min(|G|,|H|)\). ∎

This is a general finite upper bound linear in vertex counts (stronger than \(\sqrt{|G||H|}\) / exponential variants). It is tight for the single-fiber method (unbounded: \(G=H=K_n\Rightarrow |V|/\rho_2=n\)) and gives no universal constant \(C\), no Fekete/spectral-point closure, and no \(\Theta\) bound.

## 2. Constant-C lower bounds and obstructions

Forced lower bounds for any universal constant \(C\):
* \(C\ge5/4=1.25\) exactly from \(C_5^2\): \(\rho_2(C_5^2)=5\), \(\rho_2(C_5)=2\).
* \(C\ge21/\rho_2(Q)^2\ge21/4.00657^2=\mathbf{1.308199}\) from \(\alpha(Q^2)\ge21\), \(\rho_2(Q)\le4.00657\) (matches lead; kills any conditional \(C\le5/4\)).
* \(C\ge\Theta(Q)/\rho_2(Q)\ge\sqrt{21}/4.00657=1.143765\); \(C\ge\Theta(C_5)/\rho_2(C_5)=\sqrt5/2=1.118034\); quartic \(C_5\) induction \((25/16)^{1/3}=1.160397\).

**Necessary condition:** if constant H3 holds, iterating \(\rho_2(G^n)\le C^{n-1}\rho_2(G)^n\) and using \(\alpha(G^n)\le\rho_2(G^n)\) gives \(\Theta(G)\le C\rho_2(G)\) for every graph \(G\), i.e. \(C\ge\sup_G\Theta(G)/\rho_2(G)\). Hence any explicit family with \(\Theta/\rho_2\to\infty\) refutes finite-constant H3. No such family proved here (Q gives only \(\ge1.143\)).

**Theta comparator:** \(R(G,H)\le d(G)d(H)\), \(d=\vartheta/\rho_2\), requires universal bound on \(d\). Recorded \(d\): C5 1.118, C7 1.106, G27 1.5, Paley17 1.374, Paley29 1.345, Q≈1.302, Mycielski complements \(M_0..M_3:1.118\to1.319\). No universal bound proved; if \(\sup d=\infty\) this route fails.

## 3. Calibration table (bound vs measured R)

Using certified \(\rho_2\ge\alpha\): \((C_5,C_5):C=2.5, R=1.25\); \((C_5,C_7):C=7/3, R=7/6\); \((C_7,C_7):C=7/3, R\in[10/9,1.223]\); \((C_5^2,C_5^2):C=5, R=1\); \((Q,Q):C=49/4, R\ge1.3082\). All \(1\le R\le C\); bound far from tight.

## 4. Files

* `scripts/01_h3_dim_bound.py` → `outputs/01_h3_dim_bound.json` (theorem statement + pair table).
* `scripts/02_obstruction_data.py` → `outputs/02_obstruction_data.json` (forced C lower bounds, theta/rho2 data, obstructions).
* `README.md`, this `submission.md`.

## 5. Verdict / exact missing lemma

H3 is proved with a general **size-dependent** finite constant \(C(G,H)\le\min(|V(G)|,|V(H)|)\). A **universal constant** remains open. Missing lemma: a rounding/conditioning construction from any feasible \(\mu\) on \(G\boxtimes H\) to feasible factor pseudoexpectations with product objective \(\ge O/C\), equivalently \(\rho_2(G\boxtimes H)\le C\rho_2(G)\rho_2(H)\) for one universal \(C\) (necessarily \(C\ge1.308199\); necessarily \(\sup_G\Theta(G)/\rho_2(G)\le C\)). Falsifier: explicit family \(G_k\) with \(\Theta(G_k)/\rho_2(G_k)\to\infty\) (e.g. \(\alpha=2,\rho_2=2\), growing \(\Theta\); Mycielski complements have α=ρ₂=2 but Θ-growth unproved). No finite-level value is a Θ(C7) bound; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
