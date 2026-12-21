# Pod S — Phase 19 BLOCKER (task-127, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: tangent lower bound −ln C≥tangent to reduce R_full≥0 at
n=3 (and n=6 block) to cubic Q_{C0}(p) on P_n; attempt symmetry-reduced
SOS/moment SDP or interval B&B/dual separation; seek certificate/counterexample.
No finite-only Θ claim.

## VERIFIED in Phase 19

1. Correct tangent cubic (w4,w5; w1,w3 agree): C_full=m^-2Σp_xp_y²W_xy²,
   target=(ln(1/u1)/m)Σp_xp_yW_xy a(x,y)=E_q[a]ln(1/u1),
   R_full=−lnC_full−target. For C0>0, R_full≥L_{C0}=1−lnC0−C_full/C0−target
   =Q_{C0}/m², with
   **Q_{C0}=m²(1−lnC0)−(1/C0)Σp_xp_y²W_xy²−m ln(1/u1)Σp_xp_yW_xy a**.
   Literal assigned formula with m² in second and missing m in third term
   is wrong normalization; w4 caught, w5 verified correct. Q cubic in p.
   At C0=C_full equality Q=m²R_full; at C0=1 H Q/m²=−.037884229785<0 (R1
   fails); at C0=C_H=.587847 H Q/m²=+.081251211089.
2. Known C0 intervals for L≥0: H [.402908845676,.905589637962]; uniform
   [.010292551840,1.024285287462]; p1³ [.140102727240,1.389832633636];
   H×H [.205302241132,.648711131479]; p_outer [.003699281898,.405824366305];
   p1 [.397906909942,1.453129932183]; p2 [.321629934702,1.392957766875];
   p1⊗p2 [.189323613401,1.372520716762]. Five-benchmark intersection
   (H,uniform,p1³,H×H,p_outer)=[.402908845676,.405824366305].
   **Maximin C0*=.40488175–.40488177** (w4 .4048817487, w3 .404881769889);
   **min normalized tangent LB +.0022247375 (w4)/+.0022247611 (w3)>0**,
   attained H and p_outer tie. At C0*: H .0022247611,p_outer .0022247611,
   H×H .150591719, uniform3 .856718363, p1 .013350215, p2 .161684483,
   p1³ .607570691,p1⊗p2 .463269211; all >0. C0* only known-benchmark
   maximin, not global optimum. At C0=C_H n6 uniform/p_outer fail Q≥0
   (w1 uniform6 Q/m²≈−.33122,p_outer≈−.35716); C0* avoids on known set.
3. w1 P3 optimization: Q3 evaluator+analytic gradient; SLSQP from uniform/
   H_eps: H_eps returns H (.081251211 at C_H); uniform stays uniform
   (.520615 at C_H); arbitrary midpoint Cstar=.654249 gives H .075723,
   uniform .421851. 30 random LP vertices at C_H Q/m²∈[.319363,.406396],
   all positive. p1³ correct values .509532 at C_H,.464236 at Cstar
   (mislabel fixed). No Q<0 found at C_H/Cstar.
4. w2: 39 P3 candidates all tangent LB positive; random vertices
   C_full∈[.298205,.356962],target∈[.571807,.654302],R_full∈[.451372,.575664].
   C0 grid [.05,1] best minimax C0≈.588,min LB≈.081251177 at H. **SOS/moment
   SDP NOT run**: cubic→quartic homogenization; degree-2 Gram in343 vars
   ~59,340 monomials before affine elimination; translation343+coordinate
   hyperoctahedral48 only partial reduction; p_x≥0 multipliers missing;
   no primal/dual objective/gap/PSD/rational certificate claimed.
5. w3: 15 random P3 vertices min Q/m²=.332495;60 mixtures min .369073; H-coset
   lines min .081251211 endpoints, interior barriers .427 etc; no negative.
   C0 interval intersection after n3 samples [.402908846,.905589638];
   with n6 known benchmarks [.402908846,.405824366]. **No rigorous interval
   B&B/dual global lower bound**; only pointwise intervals/finite scans
   (02_dual_intervals). No Q<0 candidate for tested C0.
6. w4: tangent derivation/normalization; C0 intervals/maximin; Q not
   convex/SOS-like; tangent exact at C=C0 with gap ln(C/C0)+1−C/C0≥0;
   single C0 certifies five known points with small positive margin only.
   n6 tensor product: C_full multiplicative, target additive,R_full additive;
   P3 proof extends to tensor products incl H×H/uniform n6 but not
   nonproduct p_outer; L_{C0} not multiplicative; products checked
   separately (H×H .15059,p_outer .00222476 at C0*).
7. w5 audit pass true discrepancies empty: independent identity target=Ea ln
   residual<1e-12; Q≤m²R_full grid, equality at C0=C_full<1e-12; all values
   match; C_full multiplicative/target additive verified; best C0 over five
   known .40488175 min .00222474>0; formula ambiguity noted; no global proof.
8. No R_full≤0 counterexample; no Q<0 at tested C0 on P3; no point below H;
   no SOS certificate/rigorous B&B bound.

## REMAINING BLOCKERS

### B1. No SOS/moment SDP certificate
Not built/run. Q cubic; SOS even degree; homogenized quartic Gram degree2 in
343 variables ~59,340 monomials before affine elimination; symmetry
(translations343×hyperoctahedral48) only partial; p_x≥0 requires
Positivstellensatz/Handelman multipliers. No primal/dual SDP objective/gap,
no PSD/rational certificate. Need actual symmetry-reduced block SDP or
alternative certificate (e.g. exploit convolution/Hankel/Fourier structure).

### B2. No rigorous interval B&B/dual global lower bound
Only exact pointwise C0 intervals and finite scans; no global lower bound on
min_{P3} Q_{C0}. C0* positive on known benchmarks with tiny min .00222476;
H and p_outer tie; random vertices/min samples positive at C_H. Need
rigorous B&B/dual separation or global lower bound; sample limits only.

### B3. Cubic inequality global proof/counterexample
No proof Q_{C0}≥0 on P3 dim218 (or P6 nonproduct) for any single C0; no
counterexample Q<0 found at tested C0 on P3. C0=1 fails H (−.037884);
C0=C_H fails n6 uniform/p_outer known points; C0* fixes known benchmarks
only. At C0* H margin only .00222476 (normalized) — tiny, may be delicate.
A Q<0 would only refute tangent route, not R_full; actual R_full positive
all tested and no R_full≤0.

### B4. n=6 nonproduct
Tensor additivity handles products incl H×H/uniform6; p_outer passes at C0*
(.00222476). No SOS/cubic global check on nonproduct P6 dim102024; no
counterexample. n6 block Q at C0=C_H negative for uniform/p_outer as noted.

### B5. No Θ claim
Corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; R_full≥0 only
tested, no global proof; no uniform c n bound. No finite-only Θ claim.

## Single most important blocker to carry forward

> **Correct tangent cubic Q_{C0}=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a
> gives R_full≥Q/m². Known-benchmark maximin C0*≈.404882 makes Q/m²>0 on all
> five n3/n6 benchmarks with tiny min +.00222476 (H/p_outer tie); C0=1 fails
> H, C0=C_H fails some n6 known points. No SOS/moment certificate (Gram size
> ~59k monomials, symmetry incomplete), no rigorous B&B/dual global bound,
> no Q<0 on tested P3 C0 and no R_full≤0 counterexample. Need global
> symmetry-reduced certificate or interval B&B—sample limits only.**
