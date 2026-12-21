# p1a-w2 — PO-2 partial work and STAND-DOWN note

**Order received:** Round-2 lead cancelled PO-2 (`P2-W22-MS-QUAD-47`) after gate v7 exposed an S3 co-homomorphism monotonicity failure; all counterexample/proof search stopped immediately. This directory contains only partial exploratory notes; the authoritative refutation audit is in `runs/round2/refutation_audit/p1a-w2/`.

## Outcome
- PO-2 object \(\phi(G)=1/q_t(G)\), \(q_t(G)=\min_{x\in\Delta}x^\top(I+tA_G)x\), \(t=4/7\), is **refuted as a Vrana spectral point** by \(P_6\le\bar K_3\) (hom \(\bar P_6\to K_3\), classes \(\{0,1\},\{2,3\},\{4,5\}\)) but \(\phi(P_6)=201/61>3=\phi(\bar K_3)\).
- My independent exact verification: `runs/round2/refutation_audit/p1a-w2/` (script.py, output.json, gate_result_v7_P2-W22-MS-QUAD-47.json, README.md, submission.json).
- No submultiplicativity counterexample was found before cancellation; no claim of proof or counterexample is made. Search stopped on order.

## Partial structural results (worth keeping; some proved in notes only)

### A. KKT / support formula (proved, elementary)
For \(t\in(0,1)\), a global minimiser of \(x^\top Mx\), \(M=I+tA\), on the simplex has support \(S=\{i:x_i>0\}\) satisfying
\[
  M_S x_S=\mu \mathbf 1,\qquad x_S=\frac{M_S^{-1}\mathbf 1}{\mathbf 1^\top M_S^{-1}\mathbf 1}>0,\qquad
  \mu=\frac1{\mathbf 1^\top M_S^{-1}\mathbf 1},\qquad P_SM_SP_S\succeq0\ \text{on }\mathbf 1^\perp .
\]
Hence for rational \(t\), \(q_t(G)\) is rational and equals the minimum of \(\mu_S\) over all nonempty supports \(S\subseteq V(G)\) passing the positivity and tangent-PSD tests. Exact rational support enumeration was used in the refutation audit for \(P_6\) (\(q=61/201\)) and \(\bar K_3\) (\(q=1/3\)).

### B. Disjoint union (proved)
\[
  q_t(G\sqcup H)=\frac{q_t(G)q_t(H)}{q_t(G)+q_t(H)},\qquad
  \phi(G\sqcup H)=\phi(G)+\phi(H).
\]
(Minimise \(p^2q_G+(1-p)^2q_H\) over \(p\in[0,1]\). In particular \(\phi(\bar K_n)=n\) and \(\phi(nG)=n\phi(G)\).)

### C. Complete graphs and blow-ups (proved)
- \(\displaystyle q_t(K_n)=t+\frac{1-t}{n}\), \(\displaystyle \phi(K_n)=\frac{n}{tn+1-t}\).
- \(\displaystyle q_t(G\boxtimes \bar K_n)=\frac{q_t(G)}{n}\), hence \(\phi(G\boxtimes \bar K_n)=n\,\phi(G)=\phi(G)\phi(\bar K_n)\): **exact multiplicativity**.
- Write \(q_s(G)=\min_{x\in\Delta}x^\top(I+sA_G)x\). Using \(N_{G\boxtimes K_n}=N_G\otimes J_n\), \(N=I+A\),
  \[
    q_t(G\boxtimes K_n)=q_t(K_n)\,q_{s_n}(G),\qquad s_n=\frac{nt}{1+t(n-1)}\ge t.
  \]
  Since \(s\mapsto q_s(G)\) is nondecreasing, \(q_t(G\boxtimes K_n)\ge q_t(G)q_t(K_n)\):
  **strong-product submultiplicativity holds for \(G\boxtimes K_n\) for every graph \(G\) and every \(n\ge1\).**

### D. Exact values on small families (exploratory exact support enumeration; not all archived as runnable scripts here)
\(t=4/7\):
\[
\begin{array}{c|cccccccc}
G & K_2 & K_3 & K_4 & C_5 & C_7 & \bar C_7 & P_4 & P_6\\ \hline
\phi_t(G) & 14/11 & 7/5 & 28/19 & 7/3 & 201/61 & 140/61 & 140/61 & 201/61
\end{array}
\]
with \(q_t(P_4)=61/140\), \(q_t(P_4\sqcup K_1)=61/201\), \(q_t(C_7)=61/201\) (support \(P_4\sqcup K_1\)), \(q_t(\bar C_7)=61/140\) (support induced \(P_4\)), \(q_t(C_5)=3/7\) (uniform full support; \(M_t(C_5)\succeq0\)). The \(P_6\) and \(\bar K_3\) exact values are re-verified in `runs/round2/refutation_audit/p1a-w2/script.py`.

### E. Numerical diagnostics (not proofs; stopped)
- Numerical multi-start checks at \(t=4/7\) on pairs of small graphs (products up to 49 vertices) showed \(q_t(G\boxtimes H)/(q_t(G)q_t(H))\ge1\) in every tested case; no counterexample was found.
- Exploratory tilted values suggested the inequality is delicate in \(t\): at \(t=0.7\) the pair \(C_5,C_5\) numerically gave ratio \(q_t(C_5^2)/(q_t(C_5)^2)\approx0.947<1\) (independent 5-set in \(C_5^2\) wins), while at \(t=4/7\) the ratio was \(>1\). This was not pursued after the stop order and is not a proof.
- `notes/n5_pairs.log` is a killed partial run (only enumeration header written).

## Compliance
All Round-2 writes by p1a-w2 are under `runs/round2/po2_msquad/contrib/p1a-w2/` and `runs/round2/refutation_audit/p1a-w2/`; Round-1 files and git were not touched; no background jobs remain running.
