# Pod S / W3 Phase 5 — H3 upper-bound attempt for `rho_2`

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-74, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase5/pod_s_spectral/w3_h3_upper/` only |
| status | **proved a general finite size-dependent H3 bound** \(\rho_2(G\boxtimes H)\le C(G,H)\rho_2(G)\rho_2(H)\) with \(C(G,H)\le\min(|V(G)|,|V(H)|)\); constant \(C\) remains open, exact obstruction isolated |

## 0. One-screen answer

1. **New theorem (marginalization bound).** For all nonempty finite graphs \(G,H\),
   \[
   \boxed{\ \rho_2(G\boxtimes H)\ \le\ C(G,H)\,\rho_2(G)\,\rho_2(H),\qquad
   C(G,H)=\min\!\Big(\frac{|V(G)|}{\rho_2(G)},\frac{|V(H)|}{\rho_2(H)}\Big)\le\min(|V(G)|,|V(H)|).\ }
   \]
   This is a **general finite upper bound** on H3, linear in the vertex counts. It is stronger than the trivial exponential/\(\sqrt{|G||H|}\) variants and proves H3 pointwise with a size-dependent constant for every graph pair.
2. **Proof (complete, 4 lines).** Let \(\mu\) be any feasible degree-4 pseudoexpectation on \(G\boxtimes H\). For fixed \(v\in V(H)\), define
   \(\nu_v(S)=\mu(S\times\{v\})\) for independent \(S\subseteq V(G)\), \(|S|\le2\) (and up to \(|S|\le4\) for unions). Since \(S\) independent in \(G\) implies \(S\times\{v\}\) independent in \(G\boxtimes H\), and edge-containing unions map to edge-containing unions, the moment matrix of \(\nu_v\) is a principal submatrix of that of \(\mu\); hence \(\nu_v\) is feasible on \(G\). Let
   \(a_v=\sum_u\mu(\{(u,v)\})=\sum_u\nu_v(\{u\})\le\rho_2(G)\).
   Similarly, fixing \(u\in V(G)\) gives feasible \(\eta_u\) on \(H\) with
   \(b_u=\sum_v\mu(\{(u,v)\})\le\rho_2(H)\).
   The objective of \(\mu\) is
   \(O=\sum_{u,v}\mu(\{(u,v)\})=\sum_v a_v=\sum_u b_u\).
   Therefore
   \(O\le |V(H)|\rho_2(G)\) and \(O\le |V(G)|\rho_2(H)\).
   Dividing by \(\rho_2(G)\rho_2(H)>0\) yields the stated \(C(G,H)\); since \(\rho_2\ge\alpha\ge1\), \(C(G,H)\le\min(|V(G)|,|V(H)|)\). ∎
3. **The proof is tight for the method / does not give a constant.** The bound uses only single-fiber marginals; \(C(G,H)\) is unbounded over graph pairs (e.g. \(G=H=K_n\): \(|V|/\rho_2=n/1=n\)). It gives no constant-\(C\) H3 and no Fekete/spectral-point closure.
4. **Constant-C obstruction data.**
   * Forced lower bounds: \(C\ge5/4=1.25\) from \(C_5^2\) (\(\alpha=5\), \(\rho_2(C_5)=2\)); **\(C\ge21/\rho_2(Q)^2\ge1.308199\)** from \(\alpha(Q^2)\ge21\), \(\rho_2(Q)\le4.00657\); \(C\ge\Theta(Q)/\rho_2(Q)\ge\sqrt{21}/4.00657=1.143765\); \(C\ge\sqrt5/2=1.118034\) from \(C_5\); quartic \(C_5\) induction gives only \(1.160397\). The Q² lower bound is the strongest recorded.
   * Necessary condition: if one **constant** \(C\) works for all graphs, iterating on \(G\),
     \(\rho_2(G^n)\le C^{n-1}\rho_2(G)^n\), hence
     \[
     \Theta(G)\le C\,\rho_2(G)\quad\text{for every }G,\qquad C\ge\sup_G\frac{\Theta(G)}{\rho_2(G)}.
     \]
     Thus any explicit family with \(\Theta(G)/\rho_2(G)\to\infty\) refutes finite-constant H3. No such family is proved here.
   * Theta-comparator route \(R\le d(G)d(H)\), \(d=\vartheta/\rho_2\), requires a universal bound on \(d\). Computed \(d\): \(C_5=1.118\), \(C_7=1.106\), \(G_{27}=1.5\), Paley17 \(1.374\), Paley29 \(1.345\), \(Q\approx1.302\), Mycielski complements \(M_0..M_3:1.118\to1.319\) (Phase1 data). No universal bound is proved; if \(\sup d=\infty\) this comparator fails.
   * The marginal-bound constant itself cannot be used to bound \(d\) or \(\Theta\): \(C(G,H)\le\min(|G|,|H|)\) grows with vertex counts (for \(G=H=C_7^n\), \(C\sim7^n/\rho_2(C_7^n)\sim(7/3.27)^n\approx2.14^n\)).
5. **Calibration / checks** (`scripts/01_h3_dim_bound.py`): using proven lower bounds \(\rho_2\ge\alpha\), valid constants from the new theorem: \((C_5,C_5):C=2.5\) with measured \(R=1.25\); \((C_5,C_7):C=7/3\) with \(R=7/6\); \((C_7,C_7):C=7/3\) with \(R\in[10/9,1.223]\); \((C_5^2,C_5^2):C=5\) with \(R=1\); \((Q,Q):C=49/4\) with \(R\ge1.3082\). All satisfy \(R\le C\) and \(R\ge1\). The bound is far from tight on these pairs.
6. **Verdict.** H3 holds with a general **size-dependent** finite constant; a **constant** \(C\) remains open. The exact missing lemma is a rounding/conditioning inequality that produces feasible factor pseudoexpectations with product objective \(\ge O/C\), or a proof that \(\sup_G\Theta(G)/\rho_2(G)<\infty\). An explicit family with \(\Theta/\rho_2\to\infty\) is the falsifier. No Q/C7 upper bound follows from H3 alone; corridor unchanged.

## 1. Relation to known H3 facts

- Phase 1 proved H2 (cohomomorphism monotonicity) and supermultiplicativity \(\rho_2(G\boxtimes H)\ge\rho_2(G)\rho_2(H)\) (product pseudoexpectation). We use that product only as context; the new theorem is the opposite inequality with \(C(G,H)\) as above.
- \(C=1\) is false (`rho_2(C5^2)=5>4`). A constant \(C\) would, by induction,
  \[
  \rho_2(G^n)\le C^{n-1}\rho_2(G)^n,\quad
  \alpha(G^n)^{1/n}\le C^{(n-1)/n}\rho_2(G)\to C\rho_2(G),
  \]
  so \(\Theta(G)\le C\rho_2(G)\) for all G. In particular constant H3 forces \(\sup_G\Theta(G)/\rho_2(G)\le C\), a strong necessary condition.
- A constant H3 would make \(F_2\) Fekete-controlled: \(F_2(G)\le C^{1/n}\rho_2(G^n)^{1/n}\) for every n; since \(C\ge1.308\) (Q²), recorded finite C7 data cannot certify below \(\vartheta(C_7)\): n=1 gives \(C\cdot3\ge3.924>\vartheta\); n=4 gives \(1.308^{1/4}\cdot3.272\approx3.46>\vartheta\). Only asymptotic \(\liminf\rho_2(C_7^n)^{1/n}<\vartheta\) could (Phase1/2 evidence is theta-tight anyway).

## 2. Files and reproduction

Under `runs/phase5/pod_s_spectral/w3_h3_upper/`:

* `scripts/01_h3_dim_bound.py` → `outputs/01_h3_dim_bound.json` — theorem statement and calibration table of \(C(G,H)\) vs measured \(R\).
* `scripts/02_obstruction_data.py` → `outputs/02_obstruction_data.json` — forced lower bounds on \(C\), \(\vartheta/\rho_2\) family data, exact obstructions.

Commands (pinned):
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_h3_dim_bound.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_obstruction_data.py
```
No writes outside scope; no git, no package installs, no `__pycache__`.

## 3. Exact missing lemma / falsifier

**Missing Lemma (H3-const / rounding).** There is a universal constant \(C<\infty\) and a construction that, from any feasible degree-4 pseudoexpectation \(\mu\) on \(G\boxtimes H\), produces feasible \(\nu\) on \(G\), \(\eta\) on \(H\) with
\[
\big(\sum_u\nu(\{u\})\big)\big(\sum_v\eta(\{v\})\big)\ \ge\ \frac{1}{C}\sum_{u,v}\mu(\{(u,v)\}).
\]
Equivalently prove \(\rho_2(G\boxtimes H)\le C\rho_2(G)\rho_2(H)\) for one universal \(C\); necessarily \(C\ge\max(5/4,\ 21/\rho_2(Q)^2)\ge1.308199\), and necessarily \(\sup_G\Theta(G)/\rho_2(G)\le C\).

**Falsifier.** An explicit family \(G_k\) with \(\Theta(G_k)/\rho_2(G_k)\to\infty\) (e.g. a family with \(\alpha=2,\rho_2=2\) and growing \(\Theta\), if one exists; Mycielski complements have \(\alpha=\rho_2=2\) but \(\Theta\)-growth is not proved) refutes every finite constant. No such family was constructed here.

No finite-level numerical value is a \(\Theta(C_7)\) bound; the certified corridor remains \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
