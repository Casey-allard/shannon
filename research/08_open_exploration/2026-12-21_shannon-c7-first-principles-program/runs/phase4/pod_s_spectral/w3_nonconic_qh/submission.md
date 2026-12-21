# W3 Phase-4 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-68, tree-6be26c8968d658d3). **Scope:** only `runs/phase4/pod_s_spectral/w3_nonconic_qh/`. No git, no package installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## Q basics re-verified
Q reconstructed locally from \(S_H=\pi(\{-1,0,1\}^3\setminus\{0\})\): \(|S_H|=26\), 26-regular, 637 edges, symmetric; Aut linear group size 6 (\(\Rightarrow |\mathrm{Aut}|=294\)).
Exact MILP: \(\alpha(Q)=4\) (witness \(\{7,9,22,36\}\)), \(\omega(Q)=8\). Spectrum (character sums): \(26^1,10.3448^2,2.7409^6,1.8019^6,0.4450^6,-0.8291^2,-1.2470^6,-1.5157^2,-2^6,-2.3351^6,-6.4058^6\). \(\theta(Q)\) SDP \(=5.216754757\) (exact ref 5.216754752740535); \(\vartheta'(Q)=5.216754758=\theta(Q)\). Inertia \(n_+=21,n_-=28,n_0=0\) → Cvetković bound 21; shifted scalar \(\min_c n_+(I+cA_Q)=21\). Fractional clique cover 6.125; complement theta 9.3928; Hoffman 9.686.

## Candidate 1 — PSD box \(\Phi_{\rm box}(Q)=1+r_+(Q)\)
No rank-4 or rank-5 negative-obtuse Gram witness found by unrestricted L-BFGS search (60 starts r=4 best max nonedge dot **+0.009637**; 30 starts r=5 best **+0.005559**). A strict **rank-6 witness** found (max nonedge dot **−0.158035**): \(r_+(Q)\le6\), \(\Phi_{\rm box}(Q)\le7>\theta(Q)=5.2168\). Only \(r_+=4\) would give \(\Phi_{\rm box}=5<\theta\); translation-invariant rank-4 was ruled out by lead LP, and our unrestricted search finds none (numerical negative; not a proof lower bound). Calibration: C5/C7 \(r_+=2,\Phi=3\); C7² \(r_+\in[9,11]\), \(\Phi\in[10,12]\); G27 \(\Phi\le9\). Not submultiplicative (C7² \(10>9\)).

## Candidate 2 — Haemers minrank / fractional Haemers
General non-symmetric rank-r fitting over R (minimize residual on nonedges+diag): no witness for r=4,5,6 (loss 19.03, 12.0, 5.008). **Explicit admissible rank-7 matrix over R found**: true max nonedge entry \(5.06\times10^{-10}\), max diag error \(9.1\times10^{-11}\), rank 7. Thus \(H^{\mathbb R}(Q)\le7\); no rank≤6 found (prior no rank≤5). Exact lower bound 7 not proved in this report, but consistent with H(Q)=7 (lead cross-check). Since \(7>\theta(Q)\), no separation. Fractional Haemers not implemented; \(H_f(Q)\le7\) and no sub-theta value obtained. Calibration: \(H_f(C_5)=5/2\), \(H_f(C_7)=7/2\), \(H_f(G_{27})=7\).

## Candidate 3 — VSC: only strict finite separation
\(VSC(G)=\cap_v\mathrm{conv}(TH(G)\cap\{x_v=0\}\cup TH(G)\cap\{x_v=1\})\). Symmetry-reduced exact perspective SDP on Q (stabilizer |H|=6, 231 orbit vars, two 50×50 PSD blocks):
\[
VSC(Q)=5.0786364725\ (\text{CLARABEL, optimal\_inaccurate}),\qquad
VSC(Q)=5.0786346600\ (\text{SCS, optimal}),
\]
agreement \(1.8\times10^{-6}\), \(c=0.1036456\), \(\lambda=0.8963544\). Strictly below \(\theta(Q)=5.2167547527\) by \(0.1381183\) (2.65%), above \(\alpha(Q)=4\). **Finite-level strict upper bound only:** VSC is not submultiplicative (C5: \(2<\sqrt5\), C5²: \(5>4\)); no VSC(Q^n) / power law computed. Does not prove \(\Theta(Q)<\theta(Q)\) or \(\Theta(C_7)<\theta\); closure may be theta-tight.

## Candidate 4 / other
Inertia 21 dead. \(\vartheta'\), Delsarte, clique/cut strengthenings \(=\theta\); fractional clique cover 6.125; complement theta 9.393; Hoffman 9.686; nonnegative/sign rank, cut-norm, biclique cover, graph entropy/fractional chromatic give no valid sub-theta bound. Prior rank/box closures stay ≥theta or open.

## Files
`scripts/qh_lib.py`, `scripts/01_qh_basics.py`, `scripts/02_psd_box_qh.py`, `scripts/03_vsc_qh.py`, `scripts/04_haemers_qh.py`; outputs `01_qh_basics.json`, `02_psd_box_qh.json`, `03_vsc_qh.json`, `04_haemers_qh.json` under this directory.

## Verdict / blockers
Only **VSC(Q)=5.07864<theta(Q)=5.21675** is a strict finite-level separation, and it is finite-level only/no multiplicative closure. PSD box has no rank-4 witness; Haemers has explicit rank-7 (≥theta); inertia is 21; spectral cuts are theta-tight. Missing lemma: exponential absolute deficit \(VSC(Q^n)\le(c\theta(Q))^n\) infinitely often (or \(VSC(Q^n)/\theta(Q)^n\to1\)); alternatively a fractional-Haemers representation \(<\theta(Q)\) (e.g. rank≤27 on \(Q[\overline K_2]\)) or PSD-box power law. No finite Q value is a Θ bound; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
