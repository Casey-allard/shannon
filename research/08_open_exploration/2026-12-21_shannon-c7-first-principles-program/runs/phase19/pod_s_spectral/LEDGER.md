# Pod S — Phase 19 LEDGER (task-127, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, NEGATIVE, OPEN, NOT RUN. All writes
under `runs/phase19/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AF1 | Correct tangent cubic | VERIFIED (w4,w5; w1,w3) | C_full=m^-2Σp_xp_y²W_xy²; target=(ln(1/u1)/m)Σp_xp_yW_xy a=E_q[a]ln(1/u1); R_full=−lnC_full−target. R_full≥L_C0=1−lnC0−C_full/C0−target=Q_C0/m², Q_C0=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a. Assigned literal formula mis-normalized (w4 flagged,w5 verified correct). C0=C_full equality; C0=1 H Q/m²=−.037884229785; C0=C_H H Q/m²=+.081251211089. |
| AF2 | Known C0 intervals/maximin | VERIFIED (w3,w4,w5) | Intervals: H[.402908845676,.905589637962]; uniform[.010292551840,1.024285287462]; p1³[.140102727240,1.389832633636]; H×H[.205302241132,.648711131479]; p_outer[.003699281898,.405824366305];p1[.397906909942,1.453129932183];p2[.321629934702,1.392957766875];p1⊗p2[.189323613401,1.372520716762]. Five-benchmark intersection[.402908845676,.405824366305]. Maximin C0*=.40488175–.40488177 (w4.4048817487,w3.404881769889); min L=+.0022247375/.0022247611>0 at H and p_outer tie. At C0*: H/p_outer .0022247611,H×H .150591719,uniform3 .856718363,p1 .013350215,p2 .161684483,p1³ .607570691,p1⊗p2 .463269211. Known-only maximin, not global. At C_H n6 uniform/p_outer fail Q≥0 (w1 approx−.33122/−.35716); C0* fixes known set. |
| AF3 | P3 optimization w1 | VERIFIED NEGATIVE | Exact Q3 evaluator+analytic gradient. SLSQP from uniform/H_eps: H_eps returns H Q/m²=.081251211 at C_H; uniform stays uniform .520615; arbitrary midpoint Cstar=.654249 gives H .075723,uniform .421851. 30 random LP vertices at C_H Q/m²∈[.319363,.406396] all positive. p1³ correct .509532 at C_H,.464236 at Cstar (mislabel fixed). No Q<0 at tested C0. |
| AF4 | w2 candidates/SOS status | VERIFIED negative; SOS NOT RUN | 39 P3 candidates all tangent LB positive; random vertices C_full∈[.298205,.356962],target∈[.571807,.654302],R_full∈[.451372,.575664]. C0 grid [.05,1] best minimax≈.588,min LB≈.081251177 at H. SOS/moment not run: cubic→quartic homogenization; degree2 Gram in343 vars ~59,340 monomials; translation343+coord hyperoctahedral48 partial reduction; p≥0 multipliers missing; no primal/dual/gap/PSD/rational cert. |
| AF5 | w3 scan/dual intervals | VERIFIED NEGATIVE; no B&B bound | 15 random P3 vertices min Q/m²=.332495;60 mixtures min .369073; coset lines min .081251211 endpoints, interior barriers .427; no Q<0. n3 interval intersection[.402908846,.905589638]; with n6 known benchmarks[.402908846,.405824366]. No rigorous interval B&B/dual global lower bound; only pointwise intervals/finite scans (02_dual_intervals); no Q<0 candidate tested C0. |
| AF6 | n=6 tensor structure | VERIFIED (w4,w5) | C_full multiplicative,target additive,R_full additive (H×H verified ~1e-13). P3 proof extends to tensor products incl H×H/uniform n6, not nonproduct p_outer; L_C0 not multiplicative; products checked separately (H×H Q/m² .150591719, p_outer .0022247611 at C0*). No n6 SOS. |
| AF7 | w5 audit | PASS | Pass true discrepancies empty: target=Ea ln identity residual<1e-12; Q≤m²R_full grid,equality at C0=C_full<1e-12; values H,p1,p2,p1³,p1⊗p2,uniform,H×H,p_outer match; C_full multiplicative/target additive verified; best known C0 .40488175 min .00222474>0; formula ambiguity noted. |
| AF8 | **No R_full≤0/Q<0 on P3 tested; no global cert** | VERIFIED sampled; OPEN proof | No R_full≤0 counterexample; no Q<0 found at tested C0 on P3; no point below H. Q at C0=C_H negative on n6 uniform/p_outer (C0 choice, not R_full). No global Q_{C0}≥0 proof; no global R_full≥0 proof. |
| AF9 | SOS/moment SDP certificate | NOT RUN | Size/symmetry obstruction only; no SDP objective/gap/PSD/rational cert. Need actual symmetry-reduced block SDP (convolution/Hankel/Fourier) or other certificate. |
| AF10 | Interval B&B/dual global lower bound | NOT DONE | Only pointwise C0 intervals/finite scans; no rigorous global lower bound on min_{P3} Q_C0; C0* known-benchmark margin only .00222476 tiny; needs rigorous B&B/dual separation. |
| AF11 | No Θ claim | VERIFIED | corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only Θ claim. |

## One-line Phase-19 outcome
Correct tangent cubic Q_{C0}=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a
gives R_full≥Q/m². Known-benchmark maximin C0*≈.404882 makes Q/m²>0 on all
five n3/n6 benchmarks with tiny min +.00222476 (H/p_outer tie); C0=1 fails H,
C0=C_H fails some n6 known points. P3 random vertices/mixtures positive at
C_H; no Q<0 at tested C0; no SOS/moment run (Gram size~59k, symmetry
incomplete), no rigorous B&B/dual global bound, no R_full≤0 counterexample;
sample limits only; corridor unchanged.
