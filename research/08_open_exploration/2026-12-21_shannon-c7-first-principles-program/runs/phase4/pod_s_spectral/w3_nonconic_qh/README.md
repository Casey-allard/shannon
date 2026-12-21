# Pod S / W3 Phase 4 — nonconic invariants on Q = Q_H

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-68, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase4/pod_s_spectral/w3_nonconic_qh/` only |
| status | phase-4 complete; **one finite-level strict separation found: VSC(Q)=5.07864 < theta(Q)=5.21675**, but no multiplicative/all-n closure; no Θ(Q) or Θ(C7) bound proved |

## 0. One-screen answer

Q is the 49-vertex normal Cayley graph \(Q_H=Q_{\langle(1,2,3)\rangle}\). Reconstructed from the definition: \(S_H=\pi(\{-1,0,1\}^3\setminus\{0\})\), \(|S_H|=26\), 26-regular, 637 edges, connected, symmetric; Aut linear parts group size 6, total Aut \(=Z_7^2\rtimes C_6\) order 294. Exact MILP: \(\alpha(Q)=4\) (witness \(\{7,9,22,36\}\)), \(\omega(Q)=8\) (witness \(\{4,5,7,8,14,15,46,47\}\)). Spectrum character sums:
\(26^1,10.3448^2,2.7409^6,1.8019^6,0.4450^6,-0.8291^2,-1.2470^6,-1.5157^2,-2^6,-2.3351^6,-6.4058^6\).
\(\theta(Q)=\theta(C_7)^3/7=5.216754752740535\) verified by SDP (5.216754757); Schrijver \(\vartheta'(Q)=5.216754758=\theta(Q)\). Inertia of \(A_Q\): \(n_+=21,n_-=28,n_0=0\), so Cvetković bound \(21\) and shifted scalar \(\min_cn_+(I+cA_Q)=21\), useless. Fractional clique cover \(49/8=6.125\); complement theta \(49/\theta(Q)=9.3928\); Hoffman \(9.686\).

**Candidates tested:**

1. **PSD box \(\Phi_{\rm box}(Q)=1+r_+(Q)\)**: no rank-4 or rank-5 negative-obtuse Gram witness found (60/30 unrestricted L-BFGS starts; best max nonedge dot +0.009637 at r=4, +0.005559 at r=5). A strict rank-6 witness was found (max nonedge dot \(-0.158035\)), so \(r_+(Q)\le6\) and \(\Phi_{\rm box}(Q)\le7>\theta(Q)\). Since only \(r_+(Q)=4\) would give \(\Phi_{\rm box}=5<\theta(Q)\), **no PSD-box separation** (translation-invariant rank-4 was already ruled out by lead LP; unrestricted rank-4 numerical evidence negative). Calibration: C5/C7 \(r_+=2,\Phi_{\rm box}=3\); C7² \(r_+\in[9,11]\), \(\Phi_{\rm box}\in[10,12]\); G27 \(\Phi_{\rm box}\le9\) (Pod A). \(\Phi_{\rm box}\) is not submultiplicative (\(C_7^2\): \(10>9\)).
2. **Haemers minrank over R**: general non-symmetric low-rank fitting search. No rank-\(\le6\) matrix found (loss 19.03, 12.0, 5.008 for r=4,5,6). An explicit **rank-7 admissible matrix over R** was found: nonedge max \(|M_{ij}|=5.06\times10^{-10}\), \(\max_i|\text{diag}-1|=9.1\times10^{-11}\), numerical rank 7. Thus \(H^{\mathbb R}(Q)\le7\) (prior probes found no rank≤5; our search finds no rank≤6; exact lower bound \(H\ge7\) is not proved here). Since \(7>\theta(Q)\), this does not separate; fractional Haemers not implemented, \(H_f\le H\le7\) gives no sub-theta value. Calibration: \(H_f(C_5)=5/2\), \(H_f(C_7)=7/2\), \(H_f(G_{27})=7\).
3. **Variable-split closure \(VSC(Q)\): finite-level strict separation.** \(VSC(G)=\cap_v\operatorname{conv}(TH(G)\cap\{x_v=0\}\cup TH(G)\cap\{x_v=1\})\); on vertex-transitive Q, symmetry-reduced exact perspective SDP gives
   \[
   VSC(Q)=5.07863647\ (\text{CLARABEL, optimal\_inaccurate}),\qquad
   VSC(Q)=5.07863466\ (\text{SCS, optimal}),\qquad c=0.1036456,\ \lambda=0.8963544.
   \]
   Two-solver agreement \(1.8\times10^{-6}\). This is strictly below \(\theta(Q)=5.21675475\) by \(0.1381183\) (2.65%), and above \(\alpha(Q)=4\). **It is a genuine finite-level strict upper bound on \(\alpha(Q)\), but VSC is not submultiplicative** (already \(VSC(C_5)=2<\sqrt5\) while \(VSC(C_5^2)=5>4\)), and no \(VSC(Q^n)\) value / all-n power law is known. Hence it does **not** prove \(\Theta(Q)<\theta(Q)\) or \(\Theta(C_7)<\theta(C_7)\); by analogy with C7 (relative VSC gaps shrink 46× from n=2 to n=3) the closure may be theta-tight. This is the only strict finite-level separation found.
4. **Inertia/Cvetković**: \(21>\theta(Q)\), rates trivial; dead. \(\theta'\), Delsarte, clique/cut strengthenings equal \(\theta\); fractional clique cover 6.125; complement theta 9.393; Hoffman 9.686 — all ≥\(\theta\). Other nonconic candidates (nonnegative rank, cut-norm, fractional biclique cover, graph entropy/fractional chromatic) give no valid sub-theta upper bound; sign/PSD rank ≥ ordinary rank/Haemers; prior closures stay above \(\theta\).

## 1. Definitions and certificates

Let \(r_+(G)=\min\{\operatorname{rank}X:X\succeq0,X_{ii}=1,X_{uv}<0\ \forall uv\notin E\}\). Then \(\alpha(G)\le1+r_+(G)\) (Perron–Frobenius lemma), so for Q \(r_+\ge\alpha-1=3\); only rank4 would give \(\Phi_{\rm box}=5<\theta(Q)\). Search details: rows \(U_i\in S^{r-1}\), objective \(\max_{uv\notin E}U_u\cdot U_v\), smoothed by \(\beta^{-1}\log\sum\exp(\beta\cdot)\) with L-BFGS-B analytic gradient; r=2..6.

Haemers: \(H^F(G)=\min\{\operatorname{rank}_F M:M_{ii}\ne0,\ M_{uv}=0\ \forall uv\notin E\}\). We fit \(M=PQ^T\), \(P,Q\in\mathbb R^{49\times r}\), minimizing \(\|mask\circ(M-target)\|_F^2\) (mask=nonedges both directions + diagonal; target=1 on diagonal). Zero loss gives a feasible rank≤r matrix. Best r=7 loss \(2.27\times10^{-18}\); witness saved in `outputs/04_haemers_qh.json`.

VSC perspective SDP: \(U,W\succeq0\) on \(N+1=50\) indices, \(U_{00}=\lambda,W_{00}=1-\lambda\), diagonal/submatrix consistency, edge zeros, \(U_{0,1}=0,W_{0,1}=1-\lambda\), \(U_{0,1:}+W_{0,1:}=c\mathbf1\); maximize \(49c\). Aut stabilizer \(|H|=6\) gives 231 orbit variables and two 50×50 PSD blocks. Both CLARABEL and SCS run.

## 2. Files

Under `runs/phase4/pod_s_spectral/w3_nonconic_qh/`:
* `scripts/qh_lib.py` — own Q construction, Aut linear group, character spectrum.
* `scripts/01_qh_basics.py` → `outputs/01_qh_basics.json` (graph, alpha, omega, spectrum, inertia, theta, theta').
* `scripts/02_psd_box_qh.py` → `outputs/02_psd_box_qh.json` (rank search r=2..6 + calibration).
* `scripts/03_vsc_qh.py` → `outputs/03_vsc_qh.json` (VSC two solvers).
* `scripts/04_haemers_qh.py` → `outputs/04_haemers_qh.json` (Haemers fitting search, rank-7 witness).

All commands pinned with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No writes outside scope; no `__pycache__`, no git.

## 3. Verdict and missing lemma

Only **VSC(Q)=5.07864<theta(Q)=5.21675** is a strict finite-level separation among the tested nonconic/theta-strengthening invariants. It is **finite-level only**: VSC is not submultiplicative and no all-n theorem is available. PSD box has no rank-4 witness (rank6 witness gives \(\Phi_{\rm box}\le7>\theta\)); Haemers has an explicit rank-7 fitting matrix over R (not below \(\theta\), exact lower bound not proved); inertia is 21; \(\theta'\)/Delsarte/clique-cover are theta-tight or above.

Missing lemma / falsifier:
* To convert VSC into a \(\Theta(Q)\) bound, prove an exponential absolute deficit \(VSC(Q^{\boxtimes n})\le(c\,\theta(Q))^n\) for some \(c<1\) and infinitely many \(n\), or prove the opposite \(VSC(Q^n)/\theta(Q)^n\to1\) (then VSC is theta-tight).
* Alternatively a multiplicative spectral point below \(\theta(Q)\): a fractional Haemers representation of Q of value \(<\theta(Q)\) (e.g. rank \(\le27\) on \(Q[\overline K_2]\)) or a PSD-box power law \(1+r_+(Q^{\boxtimes n})<(c\theta)^n\). None obtained.
* No finite-level Q value is a \(\Theta(C_7)\) or \(\Theta(Q)\) bound; the corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) is unchanged.
